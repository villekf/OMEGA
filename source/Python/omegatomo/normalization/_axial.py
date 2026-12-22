# -*- coding: utf-8 -*-
"""
Axial and transaxial geometric normalization corrections (sinogram path).

Ported from the "Axial block profiles and geom. factors for each ring" and
"Transaxial geom. factors" sections of normalization_coefficients.m
(sinogram branch, use_raw_data == false).
"""

from __future__ import annotations

import warnings
from typing import TYPE_CHECKING

import numpy as np

from ..util.matlabRound import matlabRound

if TYPE_CHECKING:
    from ._setup import _Geometry


def _planeCounts(SinDouble, radCoeffMatrix, useAttenuation):
    """Per-plane counts, MATLAB sum(sum(.,2,'omitnan'),1,'omitnan'): (T,) float32."""
    if useAttenuation:
        S = SinDouble / radCoeffMatrix
    else:
        S = SinDouble
    return np.nansum(np.nansum(S, axis=1, dtype=np.float32), axis=0, dtype=np.float32).astype(np.float32)


def _nanMeanAxis0(A):
    """MATLAB mean(A, 1, 'omitnan') for float32 A: all-NaN columns give NaN. Keeps the reduced axis."""
    isn = np.isnan(A)
    cnt = (~isn).sum(axis=0, keepdims=True)
    # Accumulate in float64: with a float32 sum a value within one float32 ulp of mean/2 landed on the wrong side of the
    # 'A < mean/2' mask (one LOR of the Inveon cylinder data differed from MATLAB)
    s = np.where(isn, np.float32(0), A).sum(axis=0, keepdims=True, dtype=np.float64)
    with np.errstate(invalid='ignore', divide='ignore'):
        m = s / cnt.astype(np.float64)
    m = np.where(cnt == 0, np.float32(np.nan), m)
    return m.astype(np.float32)


def _nanMeanAll(A):
    """MATLAB mean(A(:), 'omitnan') for float32 A (NaN if no finite-or-inf element is non-NaN)."""
    isn = np.isnan(A)
    cnt = int((~isn).sum())
    if cnt == 0:
        return np.float32(np.nan)
    s = np.where(isn, np.float32(0), A).sum(dtype=np.float64)
    return np.float32(s / cnt)


def _axialCorrection(SinDouble, normalization, geom: "_Geometry", radCoeffMatrix):
    """Axial block profile and axial geometric factors (MATLAB normalization_options(1) == 1).

    Returns (SinDouble, normalization, axialGeomCoeffs (T,) float32,
    axialBlockProfile (segmentTable[0],) float32).
    """
    useAtt = bool(geom.useAttenuation)
    nPl = int(geom.segmentTable[0])
    T = SinDouble.shape[2]

    Sincounts = _planeCounts(SinDouble, radCoeffMatrix, useAtt)  # (T,), MATLAB (1,1,T)
    sc = Sincounts[:nPl]
    with np.errstate(divide='ignore', invalid='ignore'):
        axialBlockProfile = np.sqrt(sc.mean(dtype=np.float32) / sc).astype(np.float32)
    # Planes without counts give Inf/NaN; 1 is the neutral multiplicative factor
    nonFinite = ~np.isfinite(axialBlockProfile)
    if nonFinite.any():
        warnings.warn('Axial block profile: %d of %d planes have no counts, their factor is set to 1'
                      % (int(nonFinite.sum()), axialBlockProfile.size))
        axialBlockProfile[nonFinite] = 1

    z = np.asarray(geom.z, dtype=np.float32)
    dz1 = z[1, 0] - z[0, 0]
    dz2 = z[1, 1] - z[0, 1]
    # 1-based MATLAB plane indices
    index1 = matlabRound((z[:, 0] + dz1) / dz1)
    index2 = matlabRound((z[:, 1] + dz2) / dz2)
    # MATLAB: min(index1(:) > 1) is the min of a logical array, i.e. true if and only if all indices are > 1
    if np.all(index1 > 1):
        index1 = index1 - index1.min() + 1
    if np.all(index2 > 1):
        index2 = index2 - index2.min() + 1
    for idx in (index1, index2):
        if idx.min() < 1 or idx.max() > axialBlockProfile.size:
            raise ValueError('Axial block profile index out of range (%d..%d for %d planes)'
                             % (int(idx.min()), int(idx.max()), axialBlockProfile.size))
    i1 = index1.astype(np.int64) - 1
    i2 = index2.astype(np.int64) - 1
    fac = (axialBlockProfile[i1] * axialBlockProfile[i2]).astype(np.float32).reshape(1, 1, T)
    SinDouble = np.asfortranarray(SinDouble * fac, dtype=np.float32)
    normalization = np.asfortranarray(normalization * fac, dtype=np.float32)

    Sincounts = _planeCounts(SinDouble, radCoeffMatrix, useAtt)
    with np.errstate(divide='ignore', invalid='ignore'):
        axialGeomCoeffs = (Sincounts.mean(dtype=np.float32) / Sincounts).astype(np.float32)
    nonFinite = ~np.isfinite(axialGeomCoeffs)
    if nonFinite.any():
        warnings.warn('Axial geometric coefficients: %d of %d planes have no counts, their factor is set to 1'
                      % (int(nonFinite.sum()), axialGeomCoeffs.size))
        axialGeomCoeffs[nonFinite] = 1

    g = axialGeomCoeffs.reshape(1, 1, T)
    SinDouble = np.asfortranarray(SinDouble * g, dtype=np.float32)
    normalization = np.asfortranarray(normalization * g, dtype=np.float32)

    if geom.verbose:
        print('Axial correction done')
    return SinDouble, normalization, axialGeomCoeffs, axialBlockProfile


def _transaxialGeometric(SinDouble, normalization, geom: "_Geometry", transModel):
    """Transaxial geometric correction (MATLAB normalization_options(4) == 1).

    transModel is the (Ndist, Nang, nseg) cylinder model of _transaxialModel (None for an infinite phantom radius). The
    counts of all planes of a segment are pooled (double precision) after division by the model, so that every plane of a
    segment gets the same factor; model bins below 0.25 of the slice maximum are excluded.

    Returns (SinDouble, normalization, trGeomMatrix (Ndist, cryst_per_block, T) float32, before repmat).
    """
    cpb = int(geom.cryst_per_block)
    Nang = int(geom.Nang)
    if cpb <= 0 or Nang % cpb != 0:
        raise ValueError('Nang (%d) must be divisible by cryst_per_block (%d)' % (Nang, cpb))
    Ns = Nang // cpb
    Ndist = SinDouble.shape[0]
    T = SinDouble.shape[2]
    s0 = int(geom.startInds)
    e1 = int(geom.endInds) + 1  # exclusive end, startInds/endInds are 0-based inclusive
    finiteR = bool(np.isfinite(geom.r))
    if finiteR and transModel is None:
        raise ValueError('transModel is required for a finite phantom radius')
    segmentTable = np.asarray(geom.segmentTable, dtype=np.int64)
    nseg = segmentTable.shape[0]

    trSeg = np.full((Ndist, cpb, nseg), np.nan, dtype=np.float32)
    nValid = 0
    nRegion = 0
    for u in range(nseg):
        p0 = int(segmentTable[:u].sum())
        p1 = int(segmentTable[:u + 1].sum())  # exclusive
        # Sum over the planes of the segment, double precision: (rows, Nang)
        S = SinDouble[s0:e1, :, p0:p1].sum(axis=2, dtype=np.float64)
        if finiteR:
            model = transModel[s0:e1, :, u]
            valid = model >= np.float32(0.25)
            with np.errstate(all='ignore'):
                val = S / model.astype(np.float64)
            nValid += int(valid.sum())
            nRegion += valid.size
        else:
            valid = np.ones(S.shape, dtype=bool)
            val = S
        # angle index = k + phi*cpb  ->  (rows, phi, k)
        val = np.where(valid, val, 0.0).reshape(S.shape[0], Ns, cpb)
        acc = val.sum(axis=1)
        nAcc = valid.reshape(S.shape[0], Ns, cpb).sum(axis=1).astype(np.float64) * (p1 - p0)
        with np.errstate(all='ignore'):
            res = acc / nAcc
        res[nAcc == 0] = np.nan
        trSeg[s0:e1, :, u] = res.astype(np.float32)

    tr = trSeg
    tr[tr == 0] = np.float32(np.nan)
    with np.errstate(invalid='ignore', divide='ignore'):
        if finiteR:
            tr2 = tr.copy()
            # omitnan so that the masking of low values inside the cylinder region takes effect
            tr2[tr2 < _nanMeanAxis0(tr2) / np.float32(2)] = np.float32(np.nan)
            keskiarvo = _nanMeanAxis0(tr2)
        else:
            tr2 = None
            keskiarvo = _nanMeanAxis0(tr)
        tr = (keskiarvo / tr).astype(np.float32)
        tr[np.isinf(tr)] = 1
        m = _nanMeanAll(tr)
        if m > np.float32(1.1):
            tr[tr > m] = m
    if tr2 is not None:
        tr[np.isnan(tr2)] = 1
    else:
        tr[np.isnan(tr)] = 1

    # Every plane of a segment gets the factor of its segment
    trGeomMatrix = np.asfortranarray(np.repeat(tr, segmentTable, axis=2))
    full = np.tile(trGeomMatrix, (1, Ns, 1))
    SinDouble = np.asfortranarray(SinDouble * full, dtype=np.float32)
    normalization = np.asfortranarray(normalization * full, dtype=np.float32)

    if geom.verbose:
        if finiteR:
            print('Transaxial model: %d valid bins summed over the segments, %.2f %% of the bins inside the region excluded'
                  % (nValid, 100.0 * (1.0 - nValid / max(nRegion, 1))))
        print('Transaxial geometric correction done')
    return SinDouble, normalization, trGeomMatrix
