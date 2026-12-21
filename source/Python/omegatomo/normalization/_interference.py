# -*- coding: utf-8 -*-
"""Crystal interference correction (section E of normalization_coefficients.m), sinogram path only.

Ported from source/m-files/normalization_coefficients.m ("%% Crystal interference correction").
It computes the detector position within the crystal block (det_position), matches every LOR end point to a
detector, and, for normalization_options (2)==2 and (3)==1, the transaxial block profile correction.
"""
from __future__ import annotations

import time
from dataclasses import dataclass
from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:
    from ._setup import _Geometry


@dataclass
class _LorPositions:
    """Detector/LOR position data produced by section E and read by the efficiency section."""
    detPosition: np.ndarray          # (detectorsRing,) float32, MATLAB 1-based position values (1..ceil(cpb/2))
    detectorIndexStart: np.ndarray   # (Ndist*Nang,) float32, Nang-fastest; holds det_position VALUES (1-based)
    detectorIndexEnd: np.ndarray     # (Ndist*Nang,) float32, Nang-fastest; holds det_position VALUES (1-based)
    x: np.ndarray                    # (Ndist*Nang, 2) float32, Nang-fastest (MATLAB x after section E)
    y: np.ndarray                    # (Ndist*Nang, 2) float32, Nang-fastest


def _toNangFastest(a, Ndist, Nang):
    """MATLAB x = reshape(permute(reshape(x, Ndist, Nang, 2), [2 1 3]), Ndist*Nang, 2).

    Input rows are Ndist-fastest (j = d + Ndist*a), output rows are Nang-fastest (j = a + Nang*d).
    """
    out = np.empty((Ndist * Nang, 2), dtype=np.float32)
    for c in range(2):
        # reshape (Ndist, Nang) in column-major order, transpose to (Nang, Ndist), flatten column-major
        # = flatten the (Ndist, Nang) array in row-major order
        out[:, c] = np.asarray(a[:, c], dtype=np.float32).reshape((Ndist, Nang), order='F').ravel(order='C')
    return out


def _detectorPositions(geom):
    """Block edge detection and det_position (MATLAB 1-based values, float32, length detectorsRing)."""
    dX = np.asarray(geom.detectorsX, dtype=np.float32)
    dY = np.asarray(geom.detectorsY, dtype=np.float32)
    cpb = int(geom.cryst_per_block)
    koko = int(geom.koko)
    nDet = int(geom.detectorsRing)

    # Find the first detector position in the block. MATLAB loop variable i is 1-based (1..koko); the
    # detector subscripts i, i+1, i+2 (1-based) are i-1, i, i+1 (0-based).
    i = 1
    for i in range(1, koko + 1):
        i0 = i - 1  # 0-based index of MATLAB detectors_x(i)
        dx1 = dX[i0 + 1] - dX[i0]
        dx2 = dX[i0 + 2] - dX[i0 + 1]
        if dx1 != 0 and dx2 != 0:
            k1 = (dY[i0 + 1] - dY[i0]) / dx1
            k2 = (dY[i0 + 2] - dY[i0 + 1]) / dx2
        else:
            k1 = dx1
            k2 = dx2
        # MATLAB norm of a scalar is its absolute value; everything stays float32
        if abs(np.float32(k1) - np.float32(k2)) > abs(np.float32(k1)) / np.float32(10):
            break

    # First detector position is i+1 from the block edge (i keeps its MATLAB 1-based value)
    currentBlock = cpb - i
    half = cpb // 2  # floor(cryst_per_block/2)
    detPosition = np.zeros(nDet, dtype=np.float32)
    for n in range(nDet):  # n is 0-based; MATLAB det_position(n+1)
        if half < currentBlock:
            detPosition[n] = np.floor(abs(half - currentBlock))
        else:
            detPosition[n] = np.floor(abs(half - currentBlock)) + 1
        currentBlock += 1
        if currentBlock == cpb + 1:
            currentBlock = 1
    return detPosition


def _matchLors(x, y, geom, detPosition):
    """LOR end point to detector matching. x, y are Nang-fastest. Returns float32 start/end position values."""
    dX = np.asarray(geom.detectorsX, dtype=np.float32)
    dY = np.asarray(geom.detectorsY, dtype=np.float32)
    nLor = x.shape[0]
    start = np.zeros(nLor, dtype=np.float32)
    end = np.zeros(nLor, dtype=np.float32)
    tol = np.float32(1e-5)

    if geom.mashing > 1:
        for j in range(nLor):
            # MATLAB: locx/locy via find (1-based); 0-based index sets keep the same ordering, so
            # min/max of the intersection select the same detector.
            dxa = np.abs(dX - x[j, 0])
            dya = np.abs(dY - y[j, 0])
            locx = np.flatnonzero(dxa - dxa.min() < tol)
            locy = np.flatnonzero(dya - dya.min() < tol)
            common = locx[np.isin(locx, locy)]
            if common.size == 0:
                raise ValueError('No corresponding coordinates found')
            start[j] = detPosition[common.min()]
            dxa = np.abs(dX - x[j, 1])
            dya = np.abs(dY - y[j, 1])
            locx = np.flatnonzero(dxa - dxa.min() < tol)
            locy = np.flatnonzero(dya - dya.min() < tol)
            common = locx[np.isin(locx, locy)]
            if common.size == 0:
                raise ValueError('No corresponding coordinates found')
            end[j] = detPosition[common.max()]
    else:
        # MATLAB while loop: start comes from the first detector p with x(j,1)==detectors_x(p) && y(j,1)==detectors_y(p),
        # end from the first detector p with x(j,2)==detectors_x(p) && y(j,2)==detectors_y(p) (exact float32
        # equality). A dictionary keeping the first detector per coordinate pair gives the same result.
        firstDet = {}
        for p in range(dX.shape[0]):
            key = (float(dX[p]), float(dY[p]))
            if key not in firstDet:
                firstDet[key] = p
        xs = x[:, 0].astype(np.float64)
        ys = y[:, 0].astype(np.float64)
        xe = x[:, 1].astype(np.float64)
        ye = y[:, 1].astype(np.float64)
        for j in range(nLor):
            ps = firstDet.get((xs[j], ys[j]))
            pe = firstDet.get((xe[j], ye[j]))
            if ps is None or pe is None:
                raise ValueError('No corresponding coordinates found')
            start[j] = detPosition[ps]
            end[j] = detPosition[pe]
    return start, end


def _blockProfile(SinDouble, normalization, geom, radCoeffMatrix, index1, index2, countAmount):
    """The (2)==2 && (3)==1 block profile. index1/index2: (Ndist*Nang,) 1-based, Nang-fastest."""
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    T = int(geom.T)
    c = countAmount.shape[0]
    f32 = np.float32

    if geom.useAttenuation:
        if radCoeffMatrix is None:
            raise ValueError('radCoeffMatrix is required when useAttenuation is set')
        with np.errstate(divide='ignore', invalid='ignore'):
            tmp = SinDouble / radCoeffMatrix
    else:
        tmp = SinDouble
    # permute(..., [2 1 3]): (Ndist, Nang, T) -> (Nang, Ndist, T)
    sinP = np.asfortranarray(np.transpose(tmp, (1, 0, 2)).astype(np.float32, copy=False))

    # avg_profile(index(j,1), index(j,2), ceil(j/Nang)) += sum(SinDouble(a, d, :)), j Nang-fastest:
    # 0-based j = a + Nang*d with a = angle (MATLAB j-floor((j-1)/Nang)*Nang - 1) and d = radial bin (ceil(j/Nang) - 1)
    sumT = sinP.sum(axis=2, dtype=np.float32)  # (Nang, Ndist)
    dIdx = np.repeat(np.arange(Ndist, dtype=np.int64), Nang)  # d for each Nang-fastest j
    cell = (index1 - 1) + c * (index2 - 1) + c * c * dIdx  # column-major linear index into (c, c, Ndist)
    avg = np.bincount(cell, weights=sumT.ravel(order='F').astype(np.float64), minlength=c * c * Ndist)
    avg = np.asfortranarray(avg.reshape((c, c, Ndist), order='F').astype(np.float32))

    # Replace zero entries that are hit by a LOR by the smallest nonzero (positive) entry of the slice
    for d in range(Ndist):
        sl = avg[:, :, d]
        mask = (sl == 0) & (countAmount[:, :, d] > 0)
        if mask.any():
            pos = sl[sl > 0]
            if pos.size > 0:
                sl[mask] = pos.min()
        # (the MATLAB sequential fill leaves the slice minimum of the positive entries unchanged,
        # so filling all masked cells at once is identical)

    with np.errstate(divide='ignore', invalid='ignore'):
        avg = avg / (countAmount * f32(T))
    avg = np.asfortranarray(avg.astype(np.float32, copy=False))

    coeffs = np.zeros(avg.shape, dtype=np.float32, order='F')
    for d in range(Ndist):
        sl = avg[:, :, d]
        nanMask = np.isnan(sl)
        s = sl[~nanMask].sum(dtype=np.float32)  # sum(sum(.,'omitnan'),'omitnan')
        if s != 0:
            m = sl[~nanMask].mean(dtype=np.float32)  # mean(temp_mat(:),'omitnan')
            with np.errstate(divide='ignore', invalid='ignore'):
                coeffs[:, :, d] = m / sl

    # index1 = reshape(index(:,1), Nang, Ndist): entry (p, i) is index[p + Nang*i] (0-based p = angle, i = radial bin)
    i1 = index1.reshape((Nang, Ndist), order='F') - 1  # 0-based subscripts
    i2 = index2.reshape((Nang, Ndist), order='F') - 1
    iBin = np.broadcast_to(np.arange(Ndist, dtype=np.int64)[None, :], (Nang, Ndist))

    if not np.all(np.isfinite(coeffs[i1, i2, iBin])):
        # Replace inf, then NaN, by the maximum of the slice, sequentially as in MATLAB (order p outer, i inner)
        for p in range(Nang):
            for i in range(Ndist):
                a = i1[p, i]
                b = i2[p, i]
                if coeffs[a, b, i] == np.inf:
                    vals = coeffs[:, :, i]
                    vals = vals[vals != np.inf]
                    if vals.size == 0:
                        raise ValueError('Block profile coefficients of a radial bin are all infinite')
                    vals = vals[~np.isnan(vals)]
                    coeffs[a, b, i] = vals.max() if vals.size > 0 else np.float32(np.nan)
                if np.isnan(coeffs[a, b, i]):
                    vals = coeffs[:, :, i]
                    vals = vals[~np.isnan(vals)]
                    if vals.size == 0:
                        raise ValueError('Block profile coefficients of a radial bin are all NaN')
                    coeffs[a, b, i] = vals.max()
    bpm2 = coeffs[i1, i2, iBin].astype(np.float32)  # (Nang, Ndist), block_profile_matrix(p,i)

    # repmat over T, apply, permute back
    bpm3 = np.broadcast_to(bpm2[:, :, None], (Nang, Ndist, T))
    outSin = sinP * bpm3  # float32
    outSin = np.asfortranarray(np.transpose(outSin, (1, 0, 2)))  # (Ndist, Nang, T)
    if geom.useAttenuation:
        # Undo the temporary division by rad_coeff_matrix used for the profile estimation
        outSin = np.asfortranarray(outSin * radCoeffMatrix)
    bpm = np.asfortranarray(np.transpose(np.asfortranarray(bpm3), (1, 0, 2)))  # (Ndist, Nang, T)
    outNorm = np.asfortranarray(normalization * bpm)
    return outSin, outNorm, bpm


def _interferenceSection(SinDouble, normalization, geom: '_Geometry', radCoeffMatrix):
    """Section E of normalization_coefficients.m (sinogram path).

    Returns (SinDouble, normalization, blockProfileMatrix or None, _LorPositions).
    """
    t0 = time.perf_counter()
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    cpb = int(geom.cryst_per_block)
    c = -(-cpb // 2)  # ceil(cryst_per_block/2)

    detPosition = _detectorPositions(geom)

    # Nang-fastest LOR end points
    x = _toNangFastest(geom.x, Ndist, Nang)
    y = _toNangFastest(geom.y, Ndist, Nang)

    start, end = _matchLors(x, y, geom, detPosition)

    # index(j,:) = [max(start, end), min(start, end)] (1-based position values)
    index1 = np.maximum(start, end).astype(np.int64)
    index2 = np.minimum(start, end).astype(np.int64)

    # avg_profile_LOR_amount(index(j,1), index(j,2), ceil(j/Nang)) += 1, with j Nang-fastest:
    # 0-based j = a + Nang*d, radial bin d = ceil(j_1based/Nang) - 1 = j_0based // Nang
    dIdx = np.repeat(np.arange(Ndist, dtype=np.int64), Nang)
    cell = (index1 - 1) + c * (index2 - 1) + c * c * dIdx  # column-major linear index into (c, c, Ndist)
    countAmount = np.bincount(cell, minlength=c * c * Ndist).reshape((c, c, Ndist), order='F').astype(np.float32)
    countAmount = np.asfortranarray(countAmount)

    blockProfileMatrix = None
    opt = geom.normalizationOptions
    if opt[2] == 1 and opt[1] == 2:
        SinDouble, normalization, blockProfileMatrix = _blockProfile(
            SinDouble, normalization, geom, radCoeffMatrix, index1, index2, countAmount)
        if geom.verbose:
            print('Transaxial block profile correction done (' + str(time.perf_counter() - t0) + 's)')

    lor = _LorPositions(detPosition=detPosition, detectorIndexStart=start, detectorIndexEnd=end, x=x, y=y)
    return SinDouble, normalization, blockProfileMatrix, lor
