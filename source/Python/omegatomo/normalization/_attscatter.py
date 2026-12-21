# -*- coding: utf-8 -*-
"""Cylinder chords, scatter correction and attenuation matrix of the PET normalization.

Ported from the sinogram branch of the "Attenuation correction & scatter correction" section of
normalization_coefficients.m (use_raw_data == false only). Arrays keep the MATLAB axis order; sinograms are
(Ndist, Nang, T) float32 Fortran-ordered. Variables that hold MATLAB 1-based index values are marked as such.
"""
from __future__ import annotations

import time
import warnings
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # _setup.py is written separately; only needed for annotations
    from ._setup import _Geometry


def _gaussKernel() -> np.ndarray:
    """Gaussian blur kernel of MATLAB (sigm = 2, window size sz = 4), float64, 2*sz+1 taps, NOT normalized."""
    sigm = 2.0
    sz = 4
    xGauss = np.arange(-sz, sz + 1, dtype=np.float64)
    return np.exp(-(xGauss ** 2) / (2 * sigm ** 2)) / np.sqrt(2 * np.pi * sigm ** 2)


def _cylinderChords(geom: "_Geometry") -> tuple[np.ndarray, int | None, int | None]:
    """Length of every LOR inside the phantom cylinder (NaN outside) and the radial cut-off bins.

    Returns (trueRadius (Ndist, Nang) float32 F-order, cutOffStart, cutOffEnd). For an infinite phantom radius
    trueRadius is the plain LOR length and both cut-offs are None. The cut-offs keep MATLAB's 1-based bin values:
    cutOffStart = min over angles of the first bin that is not NaN (searched up to Ndist/2), cutOffEnd = max over
    angles of the last non-NaN bin (searched from Ndist/2 upwards).

    The cylinder is centred at (R, R) with radius r in the shifted detector coordinates. Each LOR is the line
    y = a x + c. MATLAB solves the quadratic with ``roots`` (single-precision coefficients) and accepts the LOR when
    ``imag(root1) < 0.0001 && imag(root2) < 0.0001``. For two real roots both imaginary parts are 0, so the LOR is
    accepted. For a complex-conjugate pair one root has imaginary part +sqrt(-disc)/(2p), so the pair is accepted only
    when that is below 1e-4 (a numerically tangent LOR), which is the same decision made here in closed form. MATLAB then
    stores a complex value (zero real part) in the chord array for such a tangent LOR; here its magnitude (about 0) is
    stored instead. For vertical lines (x_end == x_start) the quadratic in y is solved the same way; MATLAB stores
    r1 - r2, whose sign depends on the eigenvalue order, here the positive length |r1 - r2| = sqrt(disc) is used.
    """
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    x1 = np.asarray(geom.x[:, 0], dtype=np.float32)
    x2 = np.asarray(geom.x[:, 1], dtype=np.float32)
    y1 = np.asarray(geom.y[:, 0], dtype=np.float32)
    y2 = np.asarray(geom.y[:, 1], dtype=np.float32)

    if not np.isfinite(geom.r):
        lorLength = np.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2).astype(np.float32)
        trueRadius = np.asfortranarray(lorLength.reshape((Ndist, Nang), order='F'))
        return trueRadius, None, None

    if Ndist % 2 != 0:
        raise ValueError('The cylinder cut-off search requires an even number of radial bins')

    R = np.float32(geom.R)
    r = float(geom.r)
    r2 = np.float32(r * r)
    n = x1.shape[0]
    with np.errstate(all='ignore'):
        dx = x2 - x1
        vertical = dx == 0
        a = np.where(vertical, np.float32(np.nan), (y2 - y1) / np.where(vertical, np.float32(1), dx)).astype(np.float32)
        c = np.where(x1 < x2, y1 - a * x1, y2 - a * x2).astype(np.float32)
        c = np.where(vertical, np.float32(np.nan), c).astype(np.float32)

        # Quadratic coefficients (single precision as in MATLAB)
        p = np.where(vertical, np.float32(1), a * a + np.float32(1)).astype(np.float32)
        q = np.where(vertical, -np.float32(2) * R,
                     np.float32(2) * a * c - np.float32(2) * R - np.float32(2) * R * a).astype(np.float32)
        s = np.where(vertical, (x1 - R) ** 2 - r2 + R * R,
                     c * c + np.float32(2) * R * R - np.float32(2) * R * c - r2).astype(np.float32)
        disc = q.astype(np.float64) ** 2 - 4.0 * p.astype(np.float64) * s.astype(np.float64)
        p64 = p.astype(np.float64)
        a64 = a.astype(np.float64)

        # Real roots: always accepted. Complex pair: accepted only if its imaginary part is < 1e-4.
        imagPart = np.where(disc < 0, np.sqrt(np.maximum(-disc, 0.0)) / (2.0 * p64), 0.0)
        accepted = imagPart < 0.0001
        rootDiff = np.where(disc >= 0, np.sqrt(np.maximum(disc, 0.0)) / p64, 2.0 * imagPart)  # |r1 - r2|
        chord = np.where(vertical, rootDiff, rootDiff * np.sqrt(1.0 + a64 * a64))
        radiusInCylinder = np.where(accepted, chord, np.nan).astype(np.float32)
    assert radiusInCylinder.shape[0] == n

    trueRadius = np.asfortranarray(radiusInCylinder.reshape((Ndist, Nang), order='F'))

    isNan = np.isnan(trueRadius)
    half = Ndist / 2
    cutOffStartAll = np.zeros(Nang, dtype=np.int64)  # MATLAB 1-based bin values
    cutOffEndAll = np.zeros(Nang, dtype=np.int64)
    for j in range(Nang):
        i = 1
        while i <= half and isNan[i - 1, j]:
            i += 1
        cutOffStartAll[j] = i
    for j in range(Nang):
        i = int(half)
        while i <= Ndist and not isNan[i - 1, j]:
            i += 1
        cutOffEndAll[j] = i - 1
    # Exclude every radial bin that intersects the cylinder at any angle
    return trueRadius, int(cutOffStartAll.min()), int(cutOffEndAll.max())


def _gaussNewton(z: np.ndarray, h: np.ndarray, J: np.ndarray, thetaI: np.ndarray, k: float = 1.0) -> np.ndarray:
    """Gauss_Newton.m: theta = theta_i + k * (J'J) \\ J' * (z - h) (single precision)."""
    J = J.astype(np.float32)
    JtJ = (J.T @ J).astype(np.float32)
    rhs = (J.T @ (z - h)).astype(np.float32)
    try:
        step = np.linalg.solve(JtJ, rhs).astype(np.float32)
    except np.linalg.LinAlgError:  # MATLAB warns and returns Inf
        step = np.full(2, np.inf, dtype=np.float32)
    return (thetaI + np.float32(k) * step).astype(np.float32)


def _scatterCorrection(SinDouble: np.ndarray, geom: "_Geometry", trueRadius: np.ndarray,
                       cutOffStart: int | None, cutOffEnd: int | None) -> np.ndarray:
    """Subtract a fitted radial Gaussian scatter tail from every sinogram (non-negative result).

    Returns a new array; SinDouble is not modified. For an infinite phantom radius a warning is issued and SinDouble
    is returned unchanged (as MATLAB).
    """
    if not np.isfinite(geom.r):
        warnings.warn('Scatter correction is not supported for non-cylinder source')
        return SinDouble

    t0 = time.time()
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    sinoAmount = np.float32(geom.T)
    SinDouble = np.asarray(SinDouble, dtype=np.float32)

    # Transaxial scatter counts
    Scatters = np.zeros(Ndist, dtype=np.float32)
    rowAllNan = np.isnan(trueRadius).sum(axis=1) == Nang
    for j in np.nonzero(rowAllNan)[0]:
        Scatters[j] = np.sum(SinDouble[j, :, :], dtype=np.float32)

    cutPix = int(np.ceil(Ndist / 100)) + 1
    nLow = max(cutOffStart - cutPix, 0)  # MATLAB 1:n, n <= 0 is empty
    iHigh = max(cutOffEnd + cutPix, 1)   # MATLAB 1-based start of the upper tail
    Scatters = np.concatenate((Scatters[:nLow], Scatters[iHigh - 1:])).astype(np.float32) / sinoAmount

    # Fit a gaussian to the scatter tail (closest transaxial sums to the cylinder are cut off)
    nIter = 1000
    sigm = np.zeros(nIter, dtype=np.float32)   # sigm[i - 1] is MATLAB sigm(i)
    const = np.zeros(nIter, dtype=np.float32)
    # Radial index (1-based) of the longest chord over all angles = centre of the radial Gaussian
    with warnings.catch_warnings():
        warnings.simplefilter('ignore')
        rowMax = np.fmax.reduce(trueRadius, axis=1)
    mu = np.float32(int(np.nanargmax(rowMax)) + 1)
    # MATLAB 1-based bin values of the fitted tails
    xx = np.concatenate((np.arange(1, nLow + 1), np.arange(iHigh, Ndist + 1))).astype(np.float32)
    maxInd = int(np.argmax(Scatters))
    const[0] = Scatters[maxInd]
    sigm[0] = np.sqrt((-(xx[maxInd] - mu) ** 2) / (np.float32(2) * np.float32(np.log(np.float32(1) / np.float32(3)))))
    yy = np.arange(1, Ndist + 1, dtype=np.float32)
    i = 1  # MATLAB 1-based loop index
    oldCoeffs = np.zeros(2, dtype=np.float32)
    newCoeffs = oldCoeffs.copy()
    J = np.zeros((xx.shape[0], 2), dtype=np.float32)

    with np.errstate(all='ignore'):
        while (np.linalg.norm(newCoeffs - oldCoeffs) > 0.0001 or i == 1) and i < nIter:
            sg = sigm[i - 1]
            cs = const[i - 1]
            oldCoeffs = np.array([sg, cs], dtype=np.float32)
            dd = (xx - mu) ** 2
            ex = np.exp(-dd / (np.float32(2) * sg ** 2))
            J[:, 0] = cs * dd / (sg ** 3) * ex
            J[:, 1] = ex
            hI = cs * ex
            newCoeffs = _gaussNewton(Scatters, hI, J, oldCoeffs, 1)
            sigm[i] = newCoeffs[0]
            const[i] = newCoeffs[1]
            i += 1

        values = const[i - 1] * np.exp(-(yy - mu) ** 2 / (np.float32(2) * sigm[i - 1] ** 2))
    values = values.astype(np.float32)

    if i == nIter:
        raise ValueError('Gaussian fit for scatter not converging')

    # Scatter tail counts of every sinogram
    T = SinDouble.shape[2]
    SinoCounts = np.zeros(T, dtype=np.float32)
    for u in range(T):
        SinoCounts[u] = (np.sum(SinDouble[:nLow, :, u], dtype=np.float32)
                         + np.sum(SinDouble[iHigh - 1:, :, u], dtype=np.float32))
    ScalingFactors = SinoCounts / np.mean(SinoCounts, dtype=np.float32)

    # Scattered counts: the same radial profile for every angle, scaled per sinogram
    with np.errstate(all='ignore'):
        profile = (ScalingFactors[None, :] * values[:, None]) / np.float32(Nang)  # (Ndist, T)
    ScatterMatrix = np.broadcast_to(profile[:, None, :], SinDouble.shape)
    out = np.asfortranarray(SinDouble - ScatterMatrix)
    out[out < 0] = 0

    if geom.verbose:
        print('Scatter correction done (' + str(time.time() - t0) + 's)')
    return out


def _attenuationMatrix(geom: "_Geometry") -> np.ndarray:
    """Attenuation correction factors exp(-L mu) of the phantom cylinder for every LOR, blurred radially.

    Returns rad_coeff_matrix (Ndist, Nang, T) float32 F-order; the matrix is the same for all sinograms of a segment.
    """
    t0 = time.time()
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    T = int(geom.T)
    r = float(geom.r)
    mu = float(geom.attenuationCoeff)
    shift = float(geom.diameter) / 2 / 10

    sz = 4
    Kernel = _gaussKernel()
    kernel = (Kernel / Kernel.sum()).astype(np.float32)  # centred, unit-sum

    radCoeffMatrix = np.zeros((Ndist, Nang, T), dtype=np.float32, order='F')

    n = geom.x.shape[0]
    zero = np.zeros(n, dtype=np.float32)
    C = np.stack((geom.x[:, 0] - np.float32(shift), geom.y[:, 0] - np.float32(shift), zero)).astype(np.float32)  # (3, n)
    D = np.stack((geom.x[:, 1] - np.float32(shift), geom.y[:, 1] - np.float32(shift), zero)).astype(np.float32)
    CD = C - D
    with np.errstate(all='ignore'):
        dotCDCD = np.sum(CD * CD, axis=0, dtype=np.float32)
        t = np.sum(C * CD, axis=0, dtype=np.float32) / dotCDCD
        d = np.sum(C * C, axis=0, dtype=np.float32) - t ** 2 * dotCDCD
        d[d < 0] = 0
        d = np.sqrt(d)
        d[d > r] = np.nan
        # r^2 - d^2 can be a few ulp negative for d just below r (MATLAB would give a complex value): clip at 0
        k = np.sqrt(np.maximum((np.float32(r * r) - d ** 2) / dotCDCD, np.float32(0)))

    segmentTable = np.asarray(geom.segmentTable, dtype=np.int64)
    segmentAmount = segmentTable.shape[0]
    for u in range(segmentAmount):
        startInd = int(segmentTable[:u].sum())  # 0-based first plane of the segment; also the ring (first plane)
        endInd = int(segmentTable[:u + 1].sum())  # exclusive
        ring = startInd

        C2 = np.stack((C[0], C[1], np.full(n, geom.z[ring, 0], dtype=np.float32)), axis=1).astype(np.float32)  # (n, 3)
        D2 = np.stack((D[0], D[1], np.full(n, geom.z[ring, 1], dtype=np.float32)), axis=1).astype(np.float32)
        with np.errstate(all='ignore'):
            DC = D2 - C2
            P1 = C2 + (t + k)[:, None] * DC
            P2 = C2 + (t - k)[:, None] * DC
            radProfileAxial = np.sqrt(np.sum(np.abs(P1 - P2) ** 2, axis=1, dtype=np.float32))
            radProfileAxial[np.isnan(radProfileAxial)] = 0
            radCoeffs = np.exp(-radProfileAxial * np.float32(mu)).astype(np.float32)

        # Blur each angle column independently with a centred, unit-sum kernel and edge-value padding
        radCoeffs = radCoeffs.reshape((Ndist, Nang), order='F')
        padded = np.concatenate((np.repeat(radCoeffs[:1, :], sz, axis=0), radCoeffs,
                                 np.repeat(radCoeffs[-1:, :], sz, axis=0)), axis=0)
        newCoeffs = np.zeros((Ndist, Nang), dtype=np.float32)
        for m in range(2 * sz + 1):  # symmetric kernel: correlation == convolution
            newCoeffs += kernel[m] * padded[m:m + Ndist, :]

        radCoeffMatrix[:, :, startInd:endInd] = newCoeffs[:, :, None]

    if geom.verbose:
        print('Attenuation correction done (' + str(time.time() - t0) + 's)')
    return radCoeffMatrix
