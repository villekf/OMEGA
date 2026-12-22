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


def _gaussKernel(sigm: float = 2.0, sz: int = 4) -> np.ndarray:
    """Gaussian blur kernel of MATLAB (default sigm = 2, window size sz = 4; the cylinder fit gives sigm and
    sz = ceil(3 sigm)), float64, 2*sz+1 taps, NOT normalized."""
    xGauss = np.arange(-sz, sz + 1, dtype=np.float64)
    return np.exp(-(xGauss ** 2) / (2 * sigm ** 2)) / np.sqrt(2 * np.pi * sigm ** 2)


def _cylinderChords(geom: "_Geometry") -> np.ndarray:
    """Length of every LOR inside the phantom cylinder (NaN outside), (Ndist, Nang) float32 F-order.

    For an infinite phantom radius this is the plain LOR length. Otherwise the exact chord of the cylinder centered at
    (cylCenterX, cylCenterY; the ring center unless the cylinder fit moved it) with radius r is computed in double precision (as MATLAB): d is the perpendicular distance of the
    center from the LOR, chord = 2 sqrt(r^2 - d^2) for d <= r and NaN otherwise, then stored as single.
    """
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    x1 = np.asarray(geom.x[:, 0], dtype=np.float32)
    x2 = np.asarray(geom.x[:, 1], dtype=np.float32)
    y1 = np.asarray(geom.y[:, 0], dtype=np.float32)
    y2 = np.asarray(geom.y[:, 1], dtype=np.float32)

    if not np.isfinite(geom.r):
        lorLength = np.sqrt((x1 - x2) ** 2 + (y1 - y2) ** 2).astype(np.float32)
        return np.asfortranarray(lorLength.reshape((Ndist, Nang), order='F'))

    r = float(geom.r)
    P1x = x1.astype(np.float64)
    P1y = y1.astype(np.float64)
    P2x = x2.astype(np.float64)
    P2y = y2.astype(np.float64)
    with np.errstate(all='ignore'):
        dxl = P2x - P1x
        dyl = P2y - P1y
        # Perpendicular distance of the cylinder center from each LOR
        dLor = np.abs(dxl * (float(geom.cylCenterY) - P1y) - dyl * (float(geom.cylCenterX) - P1x)) / np.sqrt(dxl ** 2 + dyl ** 2)
        chord = 2.0 * np.sqrt(r ** 2 - dLor ** 2)
        chord = np.where(dLor > r, np.nan, chord)
    return np.asfortranarray(chord.astype(np.float32).reshape((Ndist, Nang), order='F'))


def _scatterTailFit(xs: np.ndarray, ys: np.ndarray, sigma: float) -> tuple[float, float, float]:
    """scatterTailFit of MATLAB: non-negative least squares ys ~ c exp(-xs^2 / (2 sigma^2)) + b, c >= 0, b >= 0 (double).

    Returns (c, b, sse).
    """
    g = np.exp(-xs ** 2 / (2 * sigma ** 2))
    return _nnTwoParamFit(g, ys)


def _nnTwoParamFit(g: np.ndarray, ys: np.ndarray) -> tuple[float, float, float]:
    """Non-negative least squares ys ~ c g + b, c >= 0, b >= 0 for a given basis vector g (double), exact.

    Returns (c, b, sse). Shared by the scatter tail fit and the cylinder fit.
    """
    n = g.size
    sg = np.sum(g)
    sgg = np.sum(g ** 2)
    sy = np.sum(ys)
    sgy = np.sum(g * ys)
    detM = n * sgg - sg ** 2
    feasible = False
    c = 0.0
    b = 0.0
    if detM > 0:
        c = (n * sgy - sg * sy) / detM
        b = (sy - c * sg) / n
        feasible = c >= 0 and b >= 0
    if not feasible:
        # One-parameter solutions with the other parameter fixed at zero
        c1 = 0.0
        if sgg > 0:
            c1 = max(sgy / sgg, 0.0)
        sse1 = np.sum((ys - c1 * g) ** 2)
        b2 = max(sy / n, 0.0)
        sse2 = np.sum((ys - b2) ** 2)
        if sse1 <= sse2:
            c = c1
            b = 0.0
        else:
            c = 0.0
            b = b2
    sse = np.sum((ys - c * g - b) ** 2)
    return float(c), float(b), float(sse)


def _scatterCorrection(SinDouble: np.ndarray, geom: "_Geometry") -> np.ndarray:
    """Subtract a fitted radial scatter tail (Gaussian plus constant) from every sinogram (non-negative result).

    The tail bins are the radial bins farther than r + 1 cm (scatterMargin) from the ring center with positive counts;
    the model s(x) = c exp(-x^2 / (2 sigma^2)) + b (c, b >= 0, sigma in [0.5 r, 4 r]) is fitted by a 400-point grid over
    sigma plus 60 golden-section steps, with an exact non-negative inner least-squares solve (double precision).

    Returns a new array; SinDouble is not modified. For an infinite phantom radius a warning is issued and SinDouble is
    returned unchanged (as MATLAB), and the same if there are fewer than 4 tail bins.
    """
    if not np.isfinite(geom.r):
        warnings.warn('Scatter correction is not supported for non-cylinder source')
        return SinDouble

    t0 = time.time()
    Nang = int(geom.Nang)
    sinoAmount = float(geom.T)
    r = float(geom.r)
    SinDouble = np.asarray(SinDouble, dtype=np.float32)
    verbose = geom.verbose

    # Margin (cm) beyond the cylinder edge that is excluded from the scatter tail
    scatterMargin = 1.0

    # Signed radial distance (cm) of every radial bin from the ring center: the angle-mean perpendicular distance,
    # negative before the bin closest to the center (MATLAB mean of a single array is single)
    scatDist = np.mean(geom.distance, axis=1, dtype=np.float64).astype(np.float32).astype(np.float64)
    scatCbin = int(np.argmin(scatDist))  # 0-based
    scatSd = scatDist.copy()
    scatSd[:scatCbin] = -scatSd[:scatCbin]

    # Transaxial counts per radial bin (sum over angles, averaged over sinograms)
    scatAll = np.sum(SinDouble, axis=(1, 2), dtype=np.float64) / sinoAmount

    # Tail bins: outside the cylinder and the margin, with positive counts
    scatTail = (np.abs(scatSd) > r + scatterMargin) & (scatAll > 0)

    if np.count_nonzero(scatTail) < 4:
        warnings.warn('Too few scatter tail bins outside the cylinder, scatter correction skipped')
        return SinDouble

    scatX = scatSd[scatTail]
    scatY = scatAll[scatTail]

    # Model s(x) = c*exp(-x^2/(2*sigma^2)) + b, c >= 0, b >= 0, sigma in [0.5 r, 4 r]
    sigLo = 0.5 * r
    sigHi = 4.0 * r
    sigGrid = np.linspace(sigLo, sigHi, 400)
    sseGrid = np.array([_scatterTailFit(scatX, scatY, s)[2] for s in sigGrid])
    kBest = int(np.argmin(sseGrid))
    sseBest = sseGrid[kBest]
    sigmaFit = float(sigGrid[kBest])

    # Golden-section refinement between the neighboring grid values
    gLo = float(sigGrid[max(kBest - 1, 0)])
    gHi = float(sigGrid[min(kBest + 1, sigGrid.size - 1)])
    gr = (np.sqrt(5.0) - 1) / 2
    gX1 = gHi - gr * (gHi - gLo)
    gX2 = gLo + gr * (gHi - gLo)
    gF1 = _scatterTailFit(scatX, scatY, gX1)[2]
    gF2 = _scatterTailFit(scatX, scatY, gX2)[2]
    for _ in range(60):
        if gF1 <= gF2:
            gHi = gX2
            gX2 = gX1
            gF2 = gF1
            gX1 = gHi - gr * (gHi - gLo)
            gF1 = _scatterTailFit(scatX, scatY, gX1)[2]
        else:
            gLo = gX1
            gX1 = gX2
            gF1 = gF2
            gX2 = gLo + gr * (gHi - gLo)
            gF2 = _scatterTailFit(scatX, scatY, gX2)[2]
    sigmaRef = (gLo + gHi) / 2
    sseRef = _scatterTailFit(scatX, scatY, sigmaRef)[2]
    if sseRef < sseBest:
        sigmaFit = sigmaRef
    scatC, scatB, _ = _scatterTailFit(scatX, scatY, sigmaFit)

    # Scatter plus background of every radial bin
    values = (scatC * np.exp(-scatSd ** 2 / (2 * sigmaFit ** 2)) + scatB).astype(np.float32)

    if verbose:
        scatFitTail = scatC * np.exp(-scatX ** 2 / (2 * sigmaFit ** 2)) + scatB
        print('Scatter fit: c = ' + str(scatC) + ', sigma = ' + str(sigmaFit) + ' cm, b = ' + str(scatB)
              + ', tail bins = ' + str(scatX.size) + ', rms relative residual = '
              + str(np.sqrt(np.mean(((scatFitTail - scatY) / scatY) ** 2))))
        if sigmaFit <= sigLo * (1 + 1e-6) or sigmaFit >= sigHi * (1 - 1e-6):
            print('Scatter fit: sigma is at a bound')
        print('Scatter plus background at the center: ' + str(100 * (scatC + scatB) / scatAll[scatCbin]) + ' % of the counts')

    # Scatter tail counts of every sinogram (same bins as the fit)
    T = SinDouble.shape[2]
    SinoCounts = np.zeros(T, dtype=np.float32)
    for u in range(T):
        SinoCounts[u] = np.sum(SinDouble[scatTail, :, u], dtype=np.float32)
    with np.errstate(all='ignore'):
        ScalingFactors = SinoCounts / np.mean(SinoCounts, dtype=np.float32)

        # Scattered counts: the same radial profile for every angle, scaled per sinogram
        profile = (ScalingFactors[None, :] * values[:, None]) / np.float32(Nang)  # (Ndist, T)
    ScatterMatrix = np.broadcast_to(profile[:, None, :], SinDouble.shape)
    out = np.asfortranarray(SinDouble - ScatterMatrix)
    out[out < 0] = 0

    if verbose:
        print('Scatter correction done (' + str(time.time() - t0) + 's)')
    return out


def _chordParameters(geom: "_Geometry") -> tuple:
    """Per-LOR parameters of the cylinder intersection shared by the attenuation matrix and the transaxial model.

    Returns (C, D, t, k): C and D are the LOR end points relative to the cylinder center (3, n) float32 (z = 0), t the
    parameter of the closest approach of the center and k the half chord in LOR-length units (NaN outside the cylinder).
    """
    r = float(geom.r)
    xCenter = np.float32(geom.cylCenterX)
    yCenter = np.float32(geom.cylCenterY)
    n = geom.x.shape[0]
    zero = np.zeros(n, dtype=np.float32)
    C = np.stack((geom.x[:, 0] - xCenter, geom.y[:, 0] - yCenter, zero)).astype(np.float32)  # (3, n)
    D = np.stack((geom.x[:, 1] - xCenter, geom.y[:, 1] - yCenter, zero)).astype(np.float32)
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
    return C, D, t, k


def _segmentPathLength(geom: "_Geometry", chordParams: tuple, ring: int) -> np.ndarray:
    """3D path length (cm) of every LOR inside the cylinder for the ring pair `ring` (0-based plane), (n,) float32.

    n = Ndist*Nang, Ndist-fastest; LORs that miss the cylinder get 0 (MATLAB rad_profile_axial).
    """
    C, D, t, k = chordParams
    n = C.shape[1]
    C2 = np.stack((C[0], C[1], np.full(n, geom.z[ring, 0], dtype=np.float32)), axis=1).astype(np.float32)  # (n, 3)
    D2 = np.stack((D[0], D[1], np.full(n, geom.z[ring, 1], dtype=np.float32)), axis=1).astype(np.float32)
    with np.errstate(all='ignore'):
        DC = D2 - C2
        P1 = C2 + (t + k)[:, None] * DC
        P2 = C2 + (t - k)[:, None] * DC
        radProfileAxial = np.sqrt(np.sum(np.abs(P1 - P2) ** 2, axis=1, dtype=np.float32))
        radProfileAxial[np.isnan(radProfileAxial)] = 0
    return radProfileAxial


def _blurRadial(a: np.ndarray, kernel: np.ndarray, sz: int) -> np.ndarray:
    """Blur each column of the (Ndist, Nang) float32 array a radially with the centered unit-sum float32 kernel and
    edge-value padding (MATLAB conv2(padded, kernel(:), 'valid'))."""
    Ndist = a.shape[0]
    padded = np.concatenate((np.repeat(a[:1, :], sz, axis=0), a, np.repeat(a[-1:, :], sz, axis=0)), axis=0)
    out = np.zeros(a.shape, dtype=np.float32)
    for m in range(2 * sz + 1):  # symmetric kernel: correlation == convolution
        out += kernel[m] * padded[m:m + Ndist, :]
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

    sz = int(geom.blurSz)
    Kernel = _gaussKernel(geom.blurSigma, sz)
    kernel = (Kernel / Kernel.sum()).astype(np.float32)  # centered, unit-sum

    radCoeffMatrix = np.zeros((Ndist, Nang, T), dtype=np.float32, order='F')

    chordParams = _chordParameters(geom)

    segmentTable = np.asarray(geom.segmentTable, dtype=np.int64)
    segmentAmount = segmentTable.shape[0]
    for u in range(segmentAmount):
        startInd = int(segmentTable[:u].sum())  # 0-based first plane of the segment; also the ring (first plane)
        endInd = int(segmentTable[:u + 1].sum())  # exclusive
        ring = startInd

        radProfileAxial = _segmentPathLength(geom, chordParams, ring)
        with np.errstate(all='ignore'):
            radCoeffs = np.exp(-radProfileAxial * np.float32(mu)).astype(np.float32)

        # Blur each angle column independently with a centered, unit-sum kernel and edge-value padding
        newCoeffs = _blurRadial(radCoeffs.reshape((Ndist, Nang), order='F'), kernel, sz)

        radCoeffMatrix[:, :, startInd:endInd] = newCoeffs[:, :, None]

    if geom.verbose:
        print('Attenuation correction done (' + str(time.time() - t0) + 's)')
    return radCoeffMatrix


def _transaxialModel(geom: "_Geometry"):
    """Expected relative projection of the solid phantom cylinder for the transaxial geometric correction.

    Returns transModel (Ndist, Nang, nseg) float32 F-order, one slice per segment (representative ring pair = first plane
    of the segment), normalized to a maximum of 1 per slice; None for an infinite phantom radius. The model is the path
    length L inside the cylinder, times exp(-L mu) if geom.useAttenuation, blurred radially like the attenuation matrix.
    """
    if not np.isfinite(geom.r):
        return None
    t0 = time.time()
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    mu = float(geom.attenuationCoeff) if geom.useAttenuation else 0.0
    sz = int(geom.blurSz)
    Kernel = _gaussKernel(geom.blurSigma, sz)
    kernel = (Kernel / Kernel.sum()).astype(np.float32)  # centered, unit-sum

    chordParams = _chordParameters(geom)
    segmentTable = np.asarray(geom.segmentTable, dtype=np.int64)
    segmentAmount = segmentTable.shape[0]
    transModel = np.zeros((Ndist, Nang, segmentAmount), dtype=np.float32, order='F')
    for u in range(segmentAmount):
        ring = int(segmentTable[:u].sum())  # first plane of the segment
        L = _segmentPathLength(geom, chordParams, ring)
        with np.errstate(all='ignore'):
            if geom.useAttenuation:
                m = (L * np.exp(-L * np.float32(mu))).astype(np.float32)
            else:
                m = L
        blurred = _blurRadial(m.reshape((Ndist, Nang), order='F'), kernel, sz)
        mx = blurred.max()
        if mx > 0:
            blurred = (blurred / mx).astype(np.float32)
        transModel[:, :, u] = blurred

    if geom.verbose:
        print('Transaxial model done (' + str(time.time() - t0) + 's)')
    return transModel
