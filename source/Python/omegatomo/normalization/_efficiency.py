# -*- coding: utf-8 -*-
"""Detector efficiency correction (3-D fan-sum), sinogram path.

Ported from the "Detector effiency factors" section of
source/m-files/normalization_coefficients.m (sinogram branch only).
"""

from __future__ import annotations

from typing import TYPE_CHECKING

import numpy as np

if TYPE_CHECKING:  # pragma: no cover
    from ._interference import _LorPositions
    from ._setup import _Geometry

# Number of sinogram planes handled at once (bounds the (Ndist*Nang) x planes temporaries)
_PLANE_CHUNK = 128
# Number of LORs handled at once in the detector lookup
_LOR_CHUNK = 2048


def _lorDetectorNumbers(xy, detX, detY, mashing):
    """Detector number (MATLAB 1-based value, int64) of one LOR end point for every LOR.

    xy is (N, 2) float32 (columns x, y). Mirrors the MATLAB while-loop: the first detector t within the tolerance
    is taken (0.001 cm without mashing, 0.3 cm with mashing; with mashing t + 1 is used if it is also within 0.3).
    """
    N = xy.shape[0]
    D = detX.shape[0]
    out = np.zeros(N, dtype=np.int64)
    tol = np.float32(0.3) if mashing > 1 else np.float32(0.001)
    for a in range(0, N, _LOR_CHUNK):
        b = min(a + _LOR_CHUNK, N)
        dx = xy[a:b, 0:1] - detX[None, :]
        dy = xy[a:b, 1:2] - detY[None, :]
        ok = np.sqrt(dx * dx + dy * dy) < tol
        found = ok.any(axis=1)
        if not found.all():
            raise ValueError('LOR end point does not match any detector coordinate')
        t = np.argmax(ok, axis=1)  # 0-based index of the first detector within tolerance
        if mashing > 1:
            # MATLAB tests detector t+1 (1-based t); an out-of-range t+1 is treated as not within tolerance
            tn = np.minimum(t + 1, D - 1)
            second = ok[np.arange(b - a), tn] & (t + 1 < D)
            t = t + second.astype(np.int64)
        out[a:b] = t + 1  # 0-based -> MATLAB 1-based detector number
    return out


def _efficiencyCorrection(SinDouble, normalization, geom: "_Geometry", radCoeffMatrix, lor: "_LorPositions"):
    """Detector efficiency (3-D fan-sum) correction, MATLAB section "Detector effiency factors".

    Returns (SinDouble, normalization, crystalEfficiencyMatrix, blockMatrix): crystalEfficiencyMatrix is MATLAB
    varargout{6} = coeff_matrix, (Ndist, Nang, T) float32 F-ordered (the per-LOR efficiency factor); blockMatrix is
    MATLAB varargout{5} = block_matrix, (detectorsRing, rings) float32, only for normalization_options (3) == 1 and
    (2) ~= 2, otherwise None.
    """
    Ndist = int(geom.Ndist)
    Nang = int(geom.Nang)
    T = int(geom.T)
    N = Ndist * Nang
    D = int(geom.detectorsRing)  # detectors_ring
    seg1 = int(geom.segmentTable[0])
    mashing = geom.mashing
    opt = geom.normalizationOptions
    doBlock = (int(opt[2]) == 1) and (int(opt[1]) != 2)
    useAtt = bool(geom.useAttenuation)

    z = np.asarray(geom.z, dtype=np.float32)
    zRings = z[:seg1, 0]
    # ring: MATLAB 1-based half-ring index, (T, 2) float32; MATLAB round = half away from zero
    q = (z - z[0, 0]) / (z[1, 0] - z[0, 0])
    ring = (np.sign(q) * np.floor(np.abs(q) + np.float32(0.5))).astype(np.float32) + np.float32(1)
    ring1 = ring.astype(np.int64)  # exact integers
    if ring1.min() < 1 or ring1.max() > seg1:
        raise ValueError('Ring index of a LOR is outside the first-segment plane range')

    # Detector numbers of both LOR end points. lor.x / lor.y are Nang-fastest, so u = i*Nang + j (0-based) with
    # MATLAB det_num(floor((u-1)/Nang)+1, u-floor((u-1)/Nang)*Nang) = det_num(i, j): det_num is the C-order reshape.
    detX = np.asarray(geom.detectorsX, dtype=np.float32)
    detY = np.asarray(geom.detectorsY, dtype=np.float32)
    lx = np.asarray(lor.x, dtype=np.float32)
    ly = np.asarray(lor.y, dtype=np.float32)
    det1u = _lorDetectorNumbers(np.stack((lx[:, 0], ly[:, 0]), axis=1), detX, detY, mashing)
    det2u = _lorDetectorNumbers(np.stack((lx[:, 1], ly[:, 1]), axis=1), detX, detY, mashing)
    detNum1 = det1u.reshape(Ndist, Nang)  # det_num(:,:,1), MATLAB 1-based detector numbers
    detNum2 = det2u.reshape(Ndist, Nang)
    # testi1 = det_num(:,:,1)(:) : column-major (Ndist-fastest), matches SinDouble(:)
    d1 = detNum1.ravel(order='F')
    d2 = detNum2.ravel(order='F')

    Sin2 = SinDouble.reshape(N, T, order='F')
    Rad2 = radCoeffMatrix.reshape(N, T, order='F') if (useAtt and radCoeffMatrix is not None) else None

    def _linIdx(dnum, ringCol, a, b):
        # MATLAB testi = det + (ring-1)*detectors_ring (1-based linear index into (D, seg1)), as 0-based:
        # (det-1) + (ring-1)*D, shape (N, b-a), column-major over planes like MATLAB's testi(:)
        return (dnum[:, None] - 1) + (ring1[a:b, ringCol][None, :] - 1) * D

    # accumarray over (detector, half-ring) cells; hits are double counts, values accumulate in float64
    nCell = D * seg1
    sums1 = np.zeros(nCell, dtype=np.float64)
    sums2 = np.zeros(nCell, dtype=np.float64)
    hits1 = np.zeros(nCell, dtype=np.float64)
    hits2 = np.zeros(nCell, dtype=np.float64)
    for a in range(0, T, _PLANE_CHUNK):
        b = min(a + _PLANE_CHUNK, T)
        vals = Sin2[:, a:b]
        if Rad2 is not None:
            vals = vals / Rad2[:, a:b]  # SinDouble(:) ./ rad_coeff_matrix(:) in single
        w = vals.astype(np.float64).ravel(order='F')
        for (dn, col, sums, hits) in ((d1, 0, sums1, hits1), (d2, 1, sums2, hits2)):
            idx = _linIdx(dn, col, a, b).ravel(order='F')
            sums += np.bincount(idx, weights=w, minlength=nCell)
            hits += np.bincount(idx, minlength=nCell)
    # counts_det(1:max1) = acc1; counts_det(1:max2) = counts_det(1:max2)' + acc2 (single arithmetic)
    countsDet = (sums1.astype(np.float32) + sums2.astype(np.float32)).reshape(D, seg1, order='F')
    hitsDet = (hits1 + hits2).astype(np.float32).reshape(D, seg1, order='F')

    # Calculate coeffs (mean inverse)
    with np.errstate(divide='ignore', invalid='ignore'):
        countsDet = (countsDet / hitsDet).astype(np.float32)
        detPerRing = getattr(geom, 'detPerRing', None)
        if detPerRing is not None:
            hasPseudo = D > int(detPerRing)
        else:
            # det_per_ring is not part of _Geometry: unused pseudo detectors are rows without any hit
            hasPseudo = bool((hitsDet.sum(axis=1) == 0).any())
        if hasPseudo:
            # Unused pseudo detectors give 0/0 = NaN, which any() would count as nonzero
            countsValid = countsDet.copy()
            countsValid[np.isnan(countsValid)] = 0
            rows = (countsValid != 0).any(axis=1)  # any(counts_valid, 2)
            sub = countsDet[rows, :]
            nn = (~np.isnan(sub)).sum(axis=0)
            keskiarvo = (np.where(np.isnan(sub), 0, sub).sum(axis=0, dtype=np.float32) / nn).astype(np.float32)
            coeffsDetectors = (keskiarvo[None, :] / countsDet).astype(np.float32)
            coeffsDetectors[np.isinf(coeffsDetectors)] = 0
        else:
            coeffsDetectors = (countsDet.mean(axis=0, dtype=np.float32)[None, :] / countsDet).astype(np.float32)
    cdFlat = coeffsDetectors.ravel(order='F')  # coeffs_detectors(linear index)

    # Block profile accumulation (testi1/testi2 are used again, so recompute them per chunk)
    bpCounts = None
    if doBlock:
        # lor.detectorIndexStart/End are Nang-fastest: reshape (Nang, Ndist) and transpose to (Ndist, Nang)
        dis = np.asarray(lor.detectorIndexStart).reshape(Nang, Ndist, order='F').T
        die = np.asarray(lor.detectorIndexEnd).reshape(Nang, Ndist, order='F').T
        disF = dis.ravel(order='F').astype(np.int64)  # detector_index_start(:), MATLAB 1-based position values
        dieF = die.ravel(order='F').astype(np.int64)
        m = int(max(disF.max(), dieF.max()))
        bpS = np.zeros(m, dtype=np.float64)
        bpE = np.zeros(m, dtype=np.float64)
        # accumarray(repmat(detector_index_start(:), T, 1), coeffs_detectors(testi1)); index value v -> slot v-1
        for a in range(0, T, _PLANE_CHUNK):
            b = min(a + _PLANE_CHUNK, T)
            nb = b - a
            for (dn, col, key, acc) in ((d1, 0, disF, bpS), (d2, 1, dieF, bpE)):
                idx = _linIdx(dn, col, a, b).ravel(order='F')
                w = cdFlat[idx].astype(np.float64)
                keys = np.broadcast_to((key - 1)[:, None], (N, nb)).ravel(order='F')
                acc += np.bincount(keys, weights=w, minlength=m)
        bpCounts = bpS.astype(np.float32) + bpE.astype(np.float32)
        bpHits = (np.bincount(disF - 1, minlength=m) + np.bincount(dieF - 1, minlength=m)).astype(np.float64) * T

    # coeff_matrix = coeffs_detectors(det_num(:,:,1), ring(:,1)) .* coeffs_detectors(det_num(:,:,2), ring(:,2))
    coeffMatrix = np.empty((Ndist, Nang, T), dtype=np.float32, order='F')
    cm2 = coeffMatrix.reshape(N, T, order='F')  # view (F-contiguous)
    for a in range(0, T, _PLANE_CHUNK):
        b = min(a + _PLANE_CHUNK, T)
        i1 = _linIdx(d1, 0, a, b)
        i2 = _linIdx(d2, 1, a, b)
        cm2[:, a:b] = cdFlat[i1] * cdFlat[i2]

    # det_number_block: sequential scan of the LORs (i outer, j inner = u order), p advances one detector at a time
    detNumberBlock = None
    if doBlock:
        detNumberBlock = np.zeros(D, dtype=np.int64)  # MATLAB 1-based position values
        disU = disF.reshape(Ndist, Nang, order='F').ravel()  # u order (C order of (Ndist, Nang))
        dieU = dieF.reshape(Ndist, Nang, order='F').ravel()
        order = np.argsort(np.concatenate((det1u, det2u)), kind='stable')
        allDet = np.concatenate((det1u, det2u))[order]
        allPos = np.concatenate((np.arange(N), np.arange(N)))[order]
        p = 1
        s = 0  # next u to look at in the current pass
        passes = 1  # MATLAB k loop (1..detectors_ring), one full scan of the LORs per pass
        while p <= D:
            lo = np.searchsorted(allDet, p, side='left')
            hi = np.searchsorted(allDet, p, side='right')
            if hi == lo:
                break  # detector p never appears: MATLAB scans out all passes without finding it
            cand = np.unique(allPos[lo:hi])  # sorted u positions where det1 == p or det2 == p
            c = np.searchsorted(cand, s, side='left')
            if c >= cand.shape[0]:
                passes += 1
                if passes > D:
                    break
                c = 0
            u = int(cand[c])
            # det1 has priority over det2 within one LOR
            detNumberBlock[p - 1] = disU[u] if det1u[u] == p else dieU[u]
            p += 1
            s = u + 1

    # Correct data
    SinOut = SinDouble * coeffMatrix
    NormOut = normalization * coeffMatrix

    blockMatrix = None
    if doBlock:
        with np.errstate(divide='ignore', invalid='ignore'):
            bpCountsN = (bpCounts / bpHits.astype(np.float32)).astype(np.float32)
            bpCoeffs = (bpCountsN.mean(dtype=np.float32) / bpCountsN).astype(np.float32)
            rings = int(geom.rings)
            blockMatrix = np.zeros((D, rings), dtype=np.float32, order='F')
            compared = float(zRings[1]) - float(zRings[0])
            zTrue = np.asarray(geom.zTrue, dtype=np.float64)
            if detNumberBlock.min() < 1:
                raise ValueError('Block position could not be determined for every detector')
            bpPerDet = bpCoeffs[detNumberBlock - 1]  # block_profile_coeffs(det_number_block), 1-based -> 0-based
            zr = zRings.astype(np.float64)
            for t in range(rings):
                hit = np.flatnonzero(np.abs(zTrue[t] - zr) <= compared)
                if hit.shape[0] == 0:
                    raise ValueError('No first-segment plane found for ring ' + str(t + 1))
                k = int(hit[0])  # first plane with abs(z_true(t) - z_rings(k)) <= compared (MATLAB while loop)
                blockMatrix[:, t] = coeffsDetectors[:, k] / bpPerDet

    return SinOut, NormOut, coeffMatrix, blockMatrix
