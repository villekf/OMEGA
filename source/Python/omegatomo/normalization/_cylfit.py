# -*- coding: utf-8 -*-
"""Fit of the normalization cylinder geometry (radius, center offset, edge blur) from the data.

Implements doc/design/normalization-cylinder-fit-2026-12-21.md (the MATLAB counterpart is in
normalization_coefficients.m). The projection of the first segment is compared with a model of the cylinder
(chord times exp(-mu chord), blurred radially) by non-negative least squares for a scale A and a constant B, and the
five parameters (rc, dx, dy, s, mu) are found by a deterministic coordinate descent with golden-section searches.
All in double precision.
"""
from __future__ import annotations

import dataclasses
import time
import warnings
from typing import TYPE_CHECKING

import numpy as np

from ._attscatter import _nnTwoParamFit
from ._setup import _distanceMatrix, _regionIndices

if TYPE_CHECKING:
    from ._setup import _Geometry

_SWEEPS = 8
_GOLDEN_ITERATIONS = 30


def _blurDouble(a: np.ndarray, s: float) -> np.ndarray:
    """Radial Gaussian blur of every column of the (Ndist, Nang) float64 array a: sigma s (bins), window ceil(3 s),
    unit-sum kernel, edge-value padding."""
    sz = int(np.ceil(3 * s))
    xs = np.arange(-sz, sz + 1, dtype=np.float64)
    kernel = np.exp(-xs ** 2 / (2 * s ** 2))
    kernel = kernel / np.sum(kernel)
    Ndist = a.shape[0]
    padded = np.concatenate((np.repeat(a[:1, :], sz, axis=0), a, np.repeat(a[-1:, :], sz, axis=0)), axis=0)
    out = np.zeros(a.shape, dtype=np.float64)
    for m in range(2 * sz + 1):
        out += kernel[m] * padded[m:m + Ndist, :]
    return out


def _fitCylinder(SinDouble: np.ndarray, geom: "_Geometry") -> dict | None:
    """Fits the phantom radius, center offset, edge blur and attenuation of the cylinder to the data.

    The projection P is the sum of the planes of the first segment of SinDouble (before any correction). Returns a dict
    with the fitted r, dx, dy, s, mu, A, B, the relative rms residual over the fit region and the fit time, or None if the
    fit region has too few bins or no counts (a warning is issued and the given geometry is kept).
    """
    t0 = time.time()
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    nPl = int(np.asarray(geom.segmentTable)[0])
    rc0 = float(geom.r)
    mu0 = float(geom.attenuationCoeff) if geom.useAttenuation else 0.1
    xCenter = float(geom.xCenter)
    yCenter = float(geom.yCenter)

    P = np.sum(np.asarray(SinDouble)[:, :, :nPl], axis=2, dtype=np.float64)
    Pvec = P.ravel(order='F')  # Ndist-fastest, as the LOR end points

    P1x = np.asarray(geom.x[:, 0], dtype=np.float64)
    P1y = np.asarray(geom.y[:, 0], dtype=np.float64)
    P2x = np.asarray(geom.x[:, 1], dtype=np.float64)
    P2y = np.asarray(geom.y[:, 1], dtype=np.float64)
    dxl = P2x - P1x
    dyl = P2y - P1y
    with np.errstate(all='ignore'):
        den = np.sqrt(dxl ** 2 + dyl ** 2)

    def lorDistance(xc, yc):
        # Perpendicular distance of (xc, yc) from every LOR (same formula as the chord computation)
        with np.errstate(all='ignore'):
            return np.abs(dxl * (yc - P1y) - dyl * (xc - P1x)) / den

    # Fit region: fixed for the whole fit, evaluated with the starting radius and the ring center
    mask = lorDistance(xCenter, yCenter) <= rc0 + 1.2
    if np.count_nonzero(mask) < 4 or not np.sum(Pvec[mask]) > 0:
        warnings.warn('Cylinder fit skipped: too few bins (or no counts) within the fit region, the given radius is used')
        return None
    Pr = Pvec[mask]

    def solve(prm):
        rc, dx, dy, s, mu = prm
        dc = lorDistance(xCenter + dx, yCenter + dy)
        with np.errstate(all='ignore'):
            L = np.where(dc <= rc, 2.0 * np.sqrt(rc ** 2 - dc ** 2), 0.0)
        fv = L * np.exp(-mu * L)
        g = _blurDouble(fv.reshape((Ndist, Nang), order='F'), s).ravel(order='F')[mask]
        A, B, sse = _nnTwoParamFit(g, Pr)
        return A, B, sse, g

    def sseAt(prm):
        return solve(prm)[2]

    lb = np.array([0.8 * rc0, -0.5 * rc0, -0.5 * rc0, 0.5, 0.0])
    ub = np.array([1.2 * rc0, 0.5 * rc0, 0.5 * rc0, 8.0, 0.3])
    p = np.array([rc0, 0.0, 0.0, 2.0, mu0])
    p = np.minimum(np.maximum(p, lb), ub)  # the start attenuation can be outside its bounds
    cur = sseAt(p)
    gr = (np.sqrt(5.0) - 1) / 2
    for k in range(1, _SWEEPS + 1):
        for i in range(5):
            w = (ub[i] - lb[i]) / 4 / 2 ** (k - 1)
            a = max(lb[i], p[i] - w)
            b = min(ub[i], p[i] + w)
            q = p.copy()
            for _ in range(_GOLDEN_ITERATIONS):
                c = b - gr * (b - a)
                d = a + gr * (b - a)
                q[i] = c
                fc = sseAt(q)
                q[i] = d
                fd = sseAt(q)
                if fc < fd:
                    b = d
                else:
                    a = c
            q[i] = (a + b) / 2
            cand = sseAt(q)
            if cand < cur:
                p = q
                cur = cand

    A, B, sse, g = solve(p)
    with np.errstate(all='ignore'):
        pos = Pr > 0
        rms = float(np.sqrt(np.mean(((A * g + B - Pr)[pos] / Pr[pos]) ** 2)))
    fitTime = time.time() - t0

    width = ub - lb
    names = ['radius', 'x offset', 'y offset', 'blur sigma', 'attenuation']
    for i in range(5):
        if min(p[i] - lb[i], ub[i] - p[i]) < 0.01 * width[i]:
            warnings.warn('Cylinder fit: ' + names[i] + ' = ' + str(p[i]) + ' is at a bound of the fit range')
    if abs(p[0] - rc0) > 0.1 * rc0:
        warnings.warn('Cylinder fit: the fitted radius ' + str(p[0]) + ' cm differs by more than 10 % from the given radius '
                      + str(rc0) + ' cm')

    res = {'r': float(p[0]), 'dx': float(p[1]), 'dy': float(p[2]), 's': float(p[3]), 'mu': float(p[4]),
           'A': float(A), 'B': float(B), 'rms': rms, 'time': fitTime}
    if geom.verbose:
        print('Cylinder fit: r = ' + str(res['r']) + ' cm (given ' + str(rc0) + '), dx = ' + str(res['dx'])
              + ' cm, dy = ' + str(res['dy']) + ' cm, blur sigma = ' + str(res['s']) + ' bins, mu = ' + str(res['mu'])
              + ' 1/cm, A = ' + str(res['A']) + ', B = ' + str(res['B']) + ', relative rms residual = ' + str(rms)
              + ', fit region bins = ' + str(Pr.size) + ' (' + str(fitTime) + 's)')
    return res


def _applyCylinderFit(geom: "_Geometry", fit: dict) -> "_Geometry":
    """Returns a copy of geom with the fitted radius, cylinder center and blur sigma, and with the per-LOR distance matrix
    and the transaxial region recomputed from the fitted center and radius."""
    xc = float(geom.xCenter) + fit['dx']
    yc = float(geom.yCenter) + fit['dy']
    r = float(fit['r'])
    distance = _distanceMatrix(geom.x, geom.y, np.float32(xc), np.float32(yc), geom.Ndist, geom.Nang)
    startInds, endInds = _regionIndices(distance, np.float32(r), geom.normalizationOptions, r)
    s = float(fit['s'])
    return dataclasses.replace(geom, r=r, cylCenterX=xc, cylCenterY=yc, blurSigma=s, blurSz=int(np.ceil(3 * s)),
                               distance=distance, startInds=startInds, endInds=endInds)
