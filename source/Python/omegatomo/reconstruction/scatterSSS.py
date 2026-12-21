# -*- coding: utf-8 -*-
"""
Single scatter simulation (SSS) based PET scatter correction for OMEGA (Python).

This is the Python mirror of the MATLAB implementation (the SSS block of reconstructions_main.m,
computePETScatterEstimate.m, computeRawSSS.m, sampleScatterPoints.m, sssEfficiency.m,
sssMaskAttenuation.m, scaleScatterEstimate.m). The scatter is estimated with an iterative
reconstruct -> simulate -> tail fit procedure and the output is always the scatter sinogram
itself, an additive term in counts, which is then applied by the usual OMEGA correction
machinery: added to the forward model during the reconstruction, or subtracted from the
measurements when the data is precorrected (options.corrections_during_reconstruction = False,
or an algorithm without an additive term such as PDHG).

The simulation itself is NOT reimplemented here: it runs the same C++ code as the MATLAB
path, ProjectorClass::computeSSS, reached through the omegaSSS entry point of the OMEGA
shared library (the same library reconstructions_main calls omegaMain in). So the kernels
(projectorTypeSSS.cl, -DSSS), the chunking, the ray-sum lookup tables and the on-device tail
scaling are shared between the two languages, and only the argument marshaling differs -
ctypes here, a MEX gateway (SSS_matrixfree.cpp) there.

What stays in Python is exactly what stays in MATLAB: the scatter point sampling, the sampled
LOR grid, the deduplicated detector lists and each plane's ring pairs. Those routines are
line-for-line counterparts of sampleScatterPoints.m, computeRawSSS.m and sinogramRingPairs.m.

How the estimation is driven (reconstructions_main with options.computePETScatter = True calls
_reconstructWithSSS, computePETScatterEstimate returns only the estimate)
-----------------------------------------------------------------------------------------------
MATLAB passes the options struct by value and can reconstruct with the same struct again. The
Python pipeline (addProjector, loadCorrections, parseInputs, ...) changes the options object in
place and not idempotently, so reconstructions_main refuses an initialized object. The estimation
therefore never reconstructs with the same object twice:

  base    An uninitialized private copy of the caller's options (_privateOptionsCopy of
          recomain.py), with the options of the SSS forced (see _prepareScatterEstimation) and,
          after the load below, the measurement data. It is never run through the pipeline, it
          is the template of the objects below.
  source  A copy of base that is initialized (addProjector) and only LOADS: the measured prompts
          and randoms (_loadMeasurementData and _sumTOFBins of recomain.py, the same code the
          reconstruction uses) and, with loadCorrections of prepass.py, the attenuation image
          and the normalization. The simulation inputs that the pipeline later modifies are
          taken from here, i.e. before the precorrection, the subset permutation and the
          addition of the scatter to the randoms: the prompts and the randoms as loaded (summed
          over the TOF bins when options.TOF_bins_used == 1) and the scatter efficiency.
  work    For every reconstruction a new copy of base with options.keepOptionsUnchanged = False,
          given to reconstructions_main, which thus runs its normal pipeline in place on an
          object that has not been initialized before. After the call work is the object the
          native reconstruction used: its ctypes struct work.param is filled and the arrays the
          struct points to are attributes of work. computeRawSSS is called with this object and
          takes from it what the pipeline leaves in the form the simulation needs: the image
          geometry, the detector coordinates (the subset permutation of the axial coordinates
          is undone, see _naturalPlaneOrderZ), the TOF parameters and the attenuation image.

The loop is that of computePETScatterEstimate.m: for k = 1 ... options.nScatterIter: reconstruct
(first without scatter, then with the current estimate as the additive scatter), simulate on the
last iteration of that image, fit the tails on the device. reconstructions_main finally
reconstructs with the estimate. The copies share the measurement-sized arrays (prompts, randoms,
the estimate) and record them in _callerSharedArrays, so the pipeline never writes into them in
place (_sharesCallerMemory of recomain.py).

Saving and reusing the estimate (options.sssEstimateFile)
---------------------------------------------------------
If options.sssEstimateFile is a file name (a str or a path, .mat or .npz, the default '' = off), the estimate is
saved to the file when it has been computed and loaded from the file when it exists, so that further reconstructions
of the same data (for example other algorithms or reconstruction parameters) do not compute it again. The logic is in
_scatterEstimateWithFile, which computePETScatterEstimate and _reconstructWithSSS call around _runScatterEstimation. When
the file exists, neither the estimation loop nor the scatter efficiency is run. The extension, the folder of a new file
and its size (a .mat of 2 GB or more cannot be written from Python) are checked before the estimation starts.

The file holds ScatterC (the estimate, single precision, in the dimension order of the sinograms of MATLAB, (Ndist, Nang,
NSinos[, TOF bins]), so that the .mat files of MATLAB and Python are interchangeable) and the record sssInfo (a struct in a
.mat file, a JSON string in a .npz file): version (1), created, sinogramSize, dataCount, dataSum (the number of elements
and the sum of the prompts), randomsSum, attenuationCount, attenuationSum (the attenuation image) and settings, the
scatter settings that determine the estimate (E_LLD, E_UHD, Delta_E, coarseness_factor, nbr, mu_limit, scatterScale,
nScatterIter, useDSS, nDSSpairs, DSSAngleStep, DSSPlaneStep, DSSRs, sssDetEffExponent, sssMaskOpening, sssRingPairs,
scatterPointJitter, normalization_correction, randoms_correction and the number of TOF bins nTOF) as the simulation
effectively uses them, i.e. with its defaults for the options that are not set. The sums of the user-given
options.sssEfficiency and options.sssMaskAttenuation (efficiencySum and maskAttenuationSum, 0 if not given) are stored too.
The attenuation image is compared on the grid of the reconstruction: if its number of elements differs from the stored one
(for example because the image size of the reconstruction is different) it cannot be compared and a warning is given instead
of an error.

The normalization data themselves are NOT checked (only whether the normalization correction is on), so after changing the
normalization the file has to be deleted. A loaded file is checked against the current data and settings (the
double scatter settings only if useDSS is on in both) and a ValueError is raised if they differ within a relative
tolerance of 1e-6. The reconstruction algorithm, its parameters, the subsets and the image size are not stored or
compared. A file without sssInfo is used, with a warning, if it has as many elements as the prompts. A .mat file is read
with pymatreader (the reader of the measurement data) and written with scipy.io.savemat.

Copyright (C) 2026 Ville-Veikko Wettenhovi

This program is free software: you can redistribute it and/or modify it under the
terms of the GNU General Public License as published by the Free Software Foundation,
either version 3 of the License, or (at your option) any later version.

This program is distributed in the hope that it will be useful, but WITHOUT ANY
WARRANTY; without even the implied warranty of MERCHANTABILITY or FITNESS FOR A
PARTICULAR PURPOSE.  See the GNU General Public License for more details.
"""

import ctypes
import json
import os
import time
import warnings

import numpy as np


def _optionValue(options, name, default):
    """options.<name>, or default if the option does not exist, is None or is empty (MATLAB's isfield && ~isempty).
    Unlike `value or default`, a zero or False that has been set is returned as it is."""
    value = getattr(options, name, None)
    if value is None or (not isinstance(value, (str, bytes)) and np.size(value) == 0):
        return default
    return value


def _tofBinCount(options):
    """Number of TOF bins of the measurement data as it is reconstructed (1 = no TOF). For an initialized object after the
    measurement load, options.TOF_bins is already 1 when the TOF bins were summed (options.TOF_bins_used == 1)."""
    nTOF = int(getattr(options, 'TOF_bins', 1) or 1)
    tofBinsUsed = getattr(options, 'TOF_bins_used', None)
    if tofBinsUsed and int(tofBinsUsed) < nTOF:
        nTOF = int(tofBinsUsed)                         # the user may collapse the data to fewer bins
    return nTOF


def scaleScatterEstimate(rawScatter, prompts, randoms, tailMask, scatterScale, verbose=0, eff=None):
    """Scale a raw SSS scatter estimate to the measured data in the scatter tails.

    Host-side fallback only: the default path performs the same fit on the device inside
    ProjectorClass::scaleSSSTails. Kept for offline use and for rescaling a stored estimate.
    Mirror of scaleScatterEstimate.m.

    The fit is an UNCLAMPED least squares of s against d = prompts - randoms in the tail.
    Clamping d at zero per bin (max(d, 0)) keeps the positive noise and drops the negative,
    which with a smooth randoms estimate doubles the scatter (sum(max(p - r, 0)) was 4x
    sum(p - r) in the validation).

    scatterScale = 0 : one global tail least-squares factor, lambda = sum(s*(p-r)) / sum(s^2)
                       over the tail.
    scatterScale = 1 : a separate factor per plane along axis 2, smoothed: per-plane least
                       squares where the plane's tail holds at least 20 prompts (the global
                       factor elsewhere), limited to [0.25, 4] x the global factor, then a
                       5-tap moving average over the planes (edges replicated, if there are
                       >= 5 planes). Unlike ProjectorClass::scaleSSSTails this function has
                       no ring-pair information, so it cannot pool planes that share the
                       axial midpoint of their ring pairs (the C++ path does).

    rawScatter is (Ndist, Nang, planes) or, TOF-resolved, (Ndist, Nang, planes, TOF bins): everything slower than
    the planes belongs to the plane, i.e. the sums of a plane run over all its TOF bins and the plane's factor
    multiplies all of them (both scatterScale modes). An array with fewer than three dimensions is a single plane.
    prompts has the number of elements of rawScatter. randoms is None (or a scalar), has the number of elements of
    rawScatter or, for a TOF-resolved estimate, is one non-TOF sinogram, which is divided evenly among the TOF bins
    (the convention of computeRawSSS and loadCorrections). tailMask is None (every finite, positive bin of the
    estimate), has the number of elements of rawScatter or is one non-TOF sinogram (repeated for every TOF bin).

    eff (optional) is the scatter efficiency e (plane-averaged normalization, see _sssEfficiency): either an
    array of the shape of rawScatter or one non-TOF sinogram (flat or shaped, it is then replicated over the
    slow, e.g. TOF, dimension). When given, the fit (both scatterScale modes) is done on s * eff instead of s,
    so the returned lambda * s * eff is in measured units (detector efficiency included).

    The full sinogram stays float32 throughout (it can be tens of millions of bins),
    float64 is used only for the small vectors/sums extracted from the scatter tail.
    """
    raw = np.asarray(rawScatter)
    siz = raw.shape
    outType = raw.dtype if raw.dtype.kind == 'f' else np.float32
    s = np.asarray(raw, dtype=np.float32)
    hasEff = eff is not None and np.size(eff) > 0
    if hasEff:
        # Fit on the estimate in measured units, e * s
        effA = np.asarray(eff, dtype=np.float32)
        if effA.shape != s.shape:
            if effA.size == s.size:
                effA = effA.ravel('F').reshape(siz, order='F')
            elif effA.size > 0 and s.size % effA.size == 0:
                effA = np.tile(effA.ravel('F'), s.size // effA.size).reshape(siz, order='F')
            else:
                raise ValueError('scaleScatterEstimate: eff has %d elements, which does not divide the %d elements '
                                 'of rawScatter.' % (effA.size, s.size))
        s = s * effA

    # Planes = third axis, as in the MATLAB version. The slower axes (TOF bins) are gathered into a fourth one
    if s.ndim >= 3:
        s4 = s.reshape((s.shape[0], s.shape[1], s.shape[2], -1), order='F')
    else:
        s4 = s.reshape((-1, 1, 1, 1), order='F')
    nPlanes = s4.shape[2]
    nBin = s4.shape[3]

    p = np.asarray(prompts, dtype=np.float32)
    if p.size != s.size:
        raise ValueError('scaleScatterEstimate: prompts has %d elements, but rawScatter has %d.' % (p.size, s.size))
    p4 = p.reshape(s4.shape, order='F')
    if randoms is None or np.size(randoms) <= 1:
        r4 = None
    else:
        r = np.asarray(randoms, dtype=np.float32)
        if r.size == s.size:
            r4 = r.reshape(s4.shape, order='F')
        elif nBin > 1 and r.size * nBin == s.size:
            # One non-TOF randoms sinogram: divided evenly among the TOF bins (the slowest dimension)
            r4 = np.tile(r.ravel('F') / np.float32(nBin), nBin).reshape(s4.shape, order='F')
        else:
            raise ValueError('scaleScatterEstimate: randoms has %d elements, which is neither the size of rawScatter (%d) nor '
                             'that of one non-TOF sinogram (%d).' % (r.size, s.size, s.size // nBin))
    t4 = np.isfinite(s4) & (s4 > 0)
    if tailMask is not None and np.size(tailMask) > 0:
        tail = np.asarray(tailMask, dtype=bool)
        if tail.size == s.size:
            t4 &= tail.reshape(s4.shape, order='F')
        elif s.size % tail.size == 0:
            # One mask for every TOF bin
            t4 &= np.tile(tail.ravel('F'), s.size // tail.size).reshape(s4.shape, order='F')
        else:
            raise ValueError('scaleScatterEstimate: tailMask has %d elements, which does not divide the %d elements of '
                             'rawScatter.' % (tail.size, s.size))

    # Per-plane sums over the tail (all the TOF bins of the plane) of s*d, s^2 and the prompts, with d = p - r NOT
    # clamped at zero
    Ssd = np.zeros(nPlanes)
    Sss = np.zeros(nPlanes)
    Sp = np.zeros(nPlanes)
    for k in range(nPlanes):
        m = t4[:, :, k, :]
        sv = np.asarray(s4[:, :, k, :][m], dtype=np.float64)
        pv = np.asarray(p4[:, :, k, :][m], dtype=np.float64)
        dv = pv if r4 is None else pv - np.asarray(r4[:, :, k, :][m], dtype=np.float64)
        Ssd[k] = (sv * dv).sum()
        Sss[k] = (sv * sv).sum()
        Sp[k] = pv.sum()
    if Sss.sum() <= 0:
        print('scaleScatterEstimate: empty or all-zero scatter tail! Returning unscaled estimate.')
        if hasEff:
            return s.astype(outType)        # unscaled, measured units
        return raw
    lam0 = Ssd.sum() / Sss.sum()

    if scatterScale == 1:
        # Per-plane tail least squares, limited and smoothed
        if (not np.isfinite(lam0)) or lam0 <= 0:
            print('scaleScatterEstimate: tail data contain no positive scatter evidence! Setting scatter to zero')
            scalePlane = np.zeros(nPlanes)
        else:
            # A plane's own fit needs enough prompts in its tail (20), otherwise it takes the
            # global value. The limits keep a noisy plane from straying far from the global scale.
            minTailCounts = 20.0
            scalePlane = np.full(nPlanes, lam0)
            ok = (Sp >= minTailCounts) & (Sss > 0)
            scalePlane[ok] = Ssd[ok] / Sss[ok]
            scalePlane = np.minimum(np.maximum(scalePlane, 0.25 * lam0), 4.0 * lam0)
            if nPlanes >= 5:                              # 5-tap moving average, edges replicated
                pad = np.pad(scalePlane, (2, 2), mode='edge')
                scalePlane = np.convolve(pad, np.ones(5) / 5, 'valid')
        # The factor of a plane multiplies all the TOF bins of the plane
        scatterScaled = s4 * scalePlane.reshape(1, 1, nPlanes, 1).astype(np.float32)
        if verbose > 0:
            print('Per-plane scatter tail scaling (tail least squares): global lambda = %.6g, %d planes'
                  % (lam0, nPlanes))
            print('Per-plane scatter tail scaling: factors min / median / max = %.4g / %.4g / %.4g'
                  % (scalePlane.min(), np.median(scalePlane), scalePlane.max()))
    else:
        # One global tail least-squares factor
        lam = lam0
        if (not np.isfinite(lam)) or lam <= 0:
            print('scaleScatterEstimate: tail data contain no positive scatter evidence! Scatter set to zero')
            lam = 0.0
        scatterScaled = s4 * np.float32(lam)
        if verbose > 0:
            print('Global scatter scale (tail least squares): lambda = %.6g' % lam)

    return scatterScaled.reshape(siz, order='F').astype(outType)


def _jitterUnit(k):
    """Deterministic uniform numbers in [0, 1) from integer keys k (uint64, below 2**32): the lowbias32 mixer
    applied to k xor 0x9E3779B9, divided by 2**32. Same function as jitterUnit in sampleScatterPoints.m, so
    that MATLAB and Python give exactly the same jittered scatter points (numpy's and MATLAB's random generators
    cannot do that)."""
    key = np.asarray(k, dtype=np.uint64) ^ np.uint64(0x9E3779B9)
    key ^= key >> np.uint64(16); key = (key * np.uint64(2146121005)) % np.uint64(2 ** 32)    # 0x7feb352d
    key ^= key >> np.uint64(15); key = (key * np.uint64(2221713035)) % np.uint64(2 ** 32)    # 0x846ca68b
    key ^= key >> np.uint64(16)
    return key.astype(np.float64) / 2.0 ** 32


def sampleScatterPoints(mu, nbr, mu_limit, d, b, N, jitter=False, shuffle=False):
    """Distribute SSS scatter points on an nbr^3 grid over the attenuation image.

    Returns (spWorld, spMu): scatter point coordinates in the reconstruction (world)
    coordinate system (nPoints x 3, mm) and the attenuation coefficient at each point.
    Port of ScaP_3D.m / PixelValues_3D.m. With shuffle=True the points are returned in a fixed
    pseudo-random order instead of the raster order (used by the double scatter). With jitter=True each point
    is placed at a deterministic, hash-based position inside its grid cell instead of the cell center.
    """
    Nx, Ny, Nz = int(N[0]), int(N[1]), int(N[2])
    mu = np.asarray(mu, dtype=np.float64).reshape(Nx, Ny, Nz, order='F')
    dx, dy, dz = float(d[0]), float(d[1]), float(d[2])
    bx, by, bz = float(b[0]), float(b[1]), float(b[2])
    nbr = int(nbr)

    # Grid cell edges in image space [0, N*d]. np.linspace is deliberately NOT used: MATLAB and numpy round it
    # differently, and the cell centers very often fall exactly on voxel boundaries, so a one ulp difference
    # changes the floor() below and hence which voxel (and how many points) is picked. The edges are formed with
    # the same plain operations ((k * L) / nbr) in MATLAB and Python, so they are equal.
    xEdges = np.arange(nbr + 1, dtype=np.float64) * (Nx * dx) / nbr
    yEdges = np.arange(nbr + 1, dtype=np.float64) * (Ny * dy) / nbr
    zEdges = np.arange(nbr + 1, dtype=np.float64) * (Nz * dz) / nbr
    # Same point order as MATLAB's meshgrid(x, y, z)(:): y fastest, then x, then z. (indexing='ij' with a C-order
    # ravel would make z fastest.) The order matters for the shuffled double scatter pairs below.
    XX, YY, ZZ = np.meshgrid(xEdges[:-1], yEdges[:-1], zEdges[:-1], indexing='xy')
    XX = XX.ravel(order='F'); YY = YY.ravel(order='F'); ZZ = ZZ.ravel(order='F')

    cx = (Nx * dx) / nbr
    cy = (Ny * dy) / nbr
    cz = (Nz * dz) / nbr
    npnt = XX.size
    # Deterministic cell centers by default, see sampleScatterPoints.m for why. The jitter is a hash of the
    # candidate grid index (RNG free, identical to MATLAB's jitterUnit). The key of point i (0-based raster index
    # of the meshgrid above, before the outside points are removed) along axis a is 3*i + a + 1.
    if jitter:
        idx3 = np.uint64(3) * np.arange(npnt, dtype=np.uint64)
        px = XX + cx * _jitterUnit(idx3 + np.uint64(1))
        py = YY + cy * _jitterUnit(idx3 + np.uint64(2))
        pz = ZZ + cz * _jitterUnit(idx3 + np.uint64(3))
    else:
        px = XX + cx * 0.5
        py = YY + cy * 0.5
        pz = ZZ + cz * 0.5

    ix = np.floor(px / dx).astype(np.int64)
    iy = np.floor(py / dy).astype(np.int64)
    iz = np.floor(pz / dz).astype(np.int64)
    inside = (ix >= 0) & (ix < Nx) & (iy >= 0) & (iy < Ny) & (iz >= 0) & (iz < Nz)
    ix, iy, iz = ix[inside], iy[inside], iz[inside]
    px, py, pz = px[inside], py[inside], pz[inside]

    vals = mu[ix, iy, iz]
    keep = vals > mu_limit
    spWorld = np.stack([px[keep] + bx, py[keep] + by, pz[keep] + bz], axis=1)
    spMu = vals[keep]
    # Optional deterministic shuffle. The order is given by sorting a bijective 32-bit integer hash (the
    # "lowbias32" mixer) of the point index. It's RNG free and uses only integer operations, so it does not
    # depend on numpy's RandomState or on MATLAB's randperm: MATLAB (sampleScatterPoints.m) and Python produce
    # exactly the same order and hence the same double scatter pairs. The mixer is a bijection, so the keys are
    # unique and the sort order is unambiguous. Do NOT use a multiplicative (Fibonacci) hash, i.e. sorting by
    # (i*2654435761) mod 2^32: it is a low-discrepancy sequence, whose neighbors in the list are at near-constant
    # raster offsets. The double scatter pairs a point with partners a fixed stride away in the list and needs
    # effectively random partners, with the Fibonacci order the pairs had near-constant displacement vectors
    # (95 distinct ones instead of ~950) and the double scatter was biased by about 45%.
    if shuffle and spWorld.shape[0] > 1:
        nSp = spWorld.shape[0]
        key = np.arange(nSp, dtype=np.uint64)
        key ^= key >> np.uint64(16); key = (key * np.uint64(2146121005)) % np.uint64(2 ** 32)    # 0x7feb352d
        key ^= key >> np.uint64(15); key = (key * np.uint64(2221713035)) % np.uint64(2 ** 32)    # 0x846ca68b
        key ^= key >> np.uint64(16)
        perm = np.argsort(key, kind='stable')
        spWorld = spWorld[perm]
        spMu = spMu[perm]
    return spWorld.astype(np.float32), spMu.astype(np.float32)


def _runningExtreme(a, h, axis, useMin):
    """Running minimum (useMin) or maximum of a over a window of 2h+1 samples along axis, centered, with the samples outside
    the volume ignored (MATLAB movmin/movmax with the default 'shrink' endpoints)."""
    n = a.shape[axis]
    padShape = list(a.shape)
    padShape[axis] = h
    fill = np.ones(padShape, dtype=a.dtype) if useMin else np.zeros(padShape, dtype=a.dtype)    # neutral element of min / max
    p = np.concatenate((fill, a, fill), axis=axis)
    op = np.minimum if useMin else np.maximum
    sl = [slice(None)] * a.ndim
    sl[axis] = slice(0, n)
    out = p[tuple(sl)].copy()
    for k in range(1, 2 * h + 1):
        sl[axis] = slice(k, k + n)
        out = op(out, p[tuple(sl)])
    return out


def _sssMaskAttenuation(mu, options, dxyz, mu_limit):
    """Attenuation image used only for the scatter-tail mask, or None for the full mu (identical to sssMaskAttenuation.m).

    The patient bed and other thin non-emitting structures of a CT mu-map make every LOR that crosses them count as object,
    which pushes the scatter tail beyond the bed where the single scatter is negligible, and the global tail fit then
    over-scales the scatter. The mask image is mu restricted to the morphological opening (box element, erosion followed by
    dilation) of mu > mu_limit, which removes structures thinner than the element and keeps the patient.

    options.sssMaskAttenuation : optional user image (same number of voxels as mu) used as given, takes precedence.
    options.sssMaskOpening     : radius (mm) of the box element, default 6. <= 0 returns None (tail mask from the full mu).
    mu is Nx x Ny x Nz (1/mm), dxyz = (dx, dy, dz) in mm. Returns a float32 Nx x Ny x Nz array or None."""
    user = getattr(options, 'sssMaskAttenuation', None)
    if user is not None and np.size(user) > 0:
        if np.size(user) != mu.size:
            raise ValueError('sssMaskAttenuation: options.sssMaskAttenuation has %d elements but the attenuation image has %d, '
                             'it must have the same number of voxels.' % (np.size(user), mu.size))
        return np.asarray(user, dtype=np.float32).reshape(mu.shape, order='F')
    r = getattr(options, 'sssMaskOpening', None)
    if r is None or np.size(r) == 0:
        r = 6.
    r = float(np.ravel(r)[0])
    if r <= 0.:
        return None
    # MATLAB round() rounds halves away from zero (numpy rounds half to even). r / d is positive here
    h = [max(1, int(np.floor(r / float(d) + 0.5))) for d in dxyz]
    B = (mu > mu_limit).astype(np.float32)
    E = B
    for ax in range(3):                                   # erosion: running minimum along each axis in turn
        E = _runningExtreme(E, h[ax], ax, True)
    O = E
    for ax in range(3):                                   # dilation: running maximum
        O = _runningExtreme(O, h[ax], ax, False)
    O = (O > 0.5) & (B > 0.5)
    return mu.astype(np.float32) * O.astype(np.float32)


def _omegaPaths(options):
    """(libdir, headerDir) resolved exactly as reconstructions_main does, so the SSS runs against
    the same shared library and the same kernel sources as the reconstruction."""
    fPath = os.path.dirname(__file__)
    if os.path.exists(os.path.join(fPath, '..', 'util', 'usingPyPi.py')):
        libdir = os.path.join(os.path.abspath(os.path.join(fPath, '..')), 'libs')
        headerDir = os.path.abspath(os.path.join(fPath, '..', 'opencl')) + '/'
    else:
        libdir = os.path.abspath(os.path.join(fPath, '..', '..'))
        headerDir = os.path.abspath(os.path.join(fPath, '..', '..', '..', 'opencl')) + '/'
    return libdir, headerDir


def _libNames(options):
    """Names (without extension) of the OMEGA shared libraries of the selected backend, in order of preference; the first usable one
    is loaded by loadOmegaLibrary (the HIP build is preferred over the CUDA build). The SSS entry point takes its data as explicit
    float pointers, so the measurement dtype does not select a variant here the way it does for omegaMain."""
    if getattr(options, 'useCUDA', False):
        return ['HIP_matrixfree_lib', 'CUDA_matrixfree_lib']
    elif getattr(options, 'useCPU', False):
        return ['CPU_matrixfree_lib']
    return ['OpenCL_matrixfree_lib']


def sinogramRingPairs(options):
    """Ring pairs that the span compression sums into each sinogram plane.

    Python mirror of sinogramRingPairs.m. With span > 1 a sinogram plane is the SUM of the
    LORs of several ring pairs. OMEGA's sinogram_coordinates_3D only keeps their mean
    coordinate, which throws away the plane-to-plane multiplicity structure. Returns
    (ringPairs, pairStart, pairCount) with 0-based ring indices, grouped by plane. Column 0 of
    ringPairs is the ring at z1, i.e. the axial position of transaxial point 1 (x1, y1) of the plane's
    LORs, and column 1 the ring at z2 (point 2): the same assignment as options.z = [z1 z2 z1 z2 ...]
    and the projector use (getDetectorCoordinatesFullSinogram pairs (x1, y1) with z1).
    """
    rings = int(options.rings)
    span = int(options.span)
    TotSinos = int(options.TotSinos)
    Nz = rings * 2 - 1
    acc = [[] for _ in range(TotSinos)]

    def add(planes, r1, r2):
        n = min(len(planes), len(r1), len(r2))
        for kk in range(n):
            p = int(planes[kk])
            if 1 <= p <= TotSinos:
                acc[p - 1].append((int(r1[kk]), int(r2[kk])))

    if span <= 1:
        m = np.arange(1, min(TotSinos, rings * rings) + 1)
        add(m, (m - 1) % rings + 1, (m - 1) // rings + 1)
    else:
        st = np.asarray(options.segment_table, dtype=np.int64).ravel()
        offset2 = np.cumsum(st)
        nkk = (int(options.ring_difference) - int(np.ceil(span / 2))) // span + 1
        kkj = int(np.ceil(span / 2)) + span * np.arange(nkk)
        k = np.arange(1, rings + 1)
        add(2 * k - 1, k, k)
        for jh in range(1, span // 2 + 1):
            tgt = np.arange(jh + 1, offset2[0] - jh + 1, 2)
            kk = np.arange(1, tgt.size + 1)
            add(tgt, kk, kk + jh)
            add(tgt, kk + jh, kk)
        for ih in range(1, len(st) // 2 + 1):
            for jh in range(1, span + 1):
                d = kkj[ih - 1] + jh - 1
                # Ring differences larger than ring_difference are not stored by the loader (nor by sinogramCoordinates3D)
                if d > int(options.ring_difference):
                    continue
                tgt = np.arange(offset2[2*ih-2] + jh, offset2[2*ih-1] - jh + 2, 2)
                kk = np.arange(1, tgt.size + 1)
                add(tgt, kk, kk + d)
                tgt2 = np.arange(offset2[2*ih-1] + jh, offset2[2*ih] - jh + 2, 2)
                k2 = np.arange(1, tgt2.size + 1)
                add(tgt2, k2 + d, k2)

    for p in range(TotSinos):
        if not acc[p]:
            # MATLAB (sinogramRingPairs.m): round((plane + 1) / 2) with the 1-based plane = p + 1, the halves rounded away
            # from zero (Python's round() rounds them to the even integer)
            r = min(max(int(np.floor((p + 2) / 2 + 0.5)), 1), rings)
            acc[p] = [(r, r)]
    pairCount = np.array([len(a) for a in acc], dtype=np.int64)
    pairStart = np.concatenate([[0], np.cumsum(pairCount)[:-1]])
    ringPairs = np.array([pr for a in acc for pr in a], dtype=np.int64) - 1   # 0-based
    # The accumulation above lists each pair as (ring at z2, ring at z1) (sinogramCoordinates3D reports the
    # first and second column of z the other way round than the loops above index the rings). The projector,
    # and the SSS caller, attach column 0 to the detector at (x1, y1) which carries z1, so swap the columns.
    # Returned unswapped, every oblique LOR would be taken as its axial mirror image.
    ringPairs = ringPairs[:, ::-1].copy()
    return ringPairs, pairStart, pairCount


def _ringPositions(options):
    """Axial position (mm) of every detector ring, exactly as OMEGA places them (sssRingPositions.m).

    Taken from OMEGA's own span-1 sinogram coordinates (sinogramCoordinates3D with span = 1 and one plane
    per ring pair, which includes the ring gaps). For span 1 the plane m = t*rings + j (0-based) has
    z1 = ring t and z2 = ring j, so planes 0 .. rings-1 (t = 0) have z2 = ring 0 .. rings-1. The earlier shortcut
    of reading z1 of the direct planes is only right for the span > 1 plane layout. With span 1 it collapsed
    every LOR onto two rings."""
    import copy
    from omegatomo.projector.detcoord import sinogramCoordinates3D
    rings = int(options.rings)
    opt1 = copy.copy(options)
    opt1.span = 1
    opt1.TotSinos = rings * rings
    opt1.NSinos = rings * rings
    zs1 = np.asarray(sinogramCoordinates3D(opt1), dtype=np.float64)
    return zs1[:rings, 1].copy()


def _checkRingPairs(zRing, ringPairs, pairStart, pairCount, z, cr_pz):
    """Verify that the ring pairs reproduce the axial coordinates of the sinogram planes (sssCheckRingPairs.m).

    Column 0 of ringPairs is attached to detector A = (x1, y1), which carries z1, and column 1 to detector B
    with z2, so for every plane the mean of zRing over column 0 has to equal that plane's z1 and over column 1
    its z2 (options.z is interleaved [z1 z2 z1 z2 ...]). A mismatch means the plane order or axial layout of
    the data is not OMEGA's own (or that the pairs are swapped) and the scatter would silently be simulated at
    the wrong axial positions. Returns the largest deviation (mm) and raises ValueError above 1e-3 * cr_pz."""
    pairCount = np.asarray(pairCount, dtype=np.int64)
    nPl = pairCount.size
    z = np.asarray(z, dtype=np.float64).ravel()
    z1 = z[0:2 * nPl:2]
    z2 = z[1:2 * nPl:2]
    plane = np.repeat(np.arange(nPl), pairCount)               # the pairs of a plane are contiguous
    mA = np.bincount(plane, weights=zRing[ringPairs[:, 0]], minlength=nPl) / pairCount
    mB = np.bincount(plane, weights=zRing[ringPairs[:, 1]], minlength=nPl) / pairCount
    ok = np.isfinite(z1) & np.isfinite(z2)                      # planes without ring pairs are Inf in z
    maxDev = float(np.max(np.maximum(np.abs(mA[ok] - z1[ok]), np.abs(mB[ok] - z2[ok])))) if ok.any() else 0.0
    tol = 1e-3 * float(cr_pz)
    if maxDev > tol:
        raise ValueError('computeRawSSS: the axial ring pairs do not reproduce the sinogram plane coordinates '
                         '(max deviation %.4g mm, tolerance %.4g mm). The ring pairs assume the plane order and axial '
                         'layout of OMEGA\'s own sinograms. Set options.sssRingPairs = False to use a single mean '
                         'coordinate pair per plane instead.' % (maxDev, tol))
    return maxDev


def _naturalPlaneOrderZ(options):
    """Axial detector coordinates options.z of an initialized PET sinogram object as a flat vector [z1 z2 z1 z2 ...] in
    the natural plane order of the sinograms.

    With the subset types >= 8 and more than one subset addProjector() permutes the planes of options.z into the subset
    order (options.index), which is the order the projector kernels read them in. The transaxial coordinates options.x are
    not permuted, and the measurement data is permuted only later (parseInputs). The SSS works in the natural order (the
    prompts, the ring pairs of the planes), so the permutation is undone here, as in the SSS block of
    reconstructions_main.m."""
    z = np.asarray(options.z, dtype=np.float64).ravel()
    if int(options.subsets) > 1 and int(options.subsetType) >= 8 and not getattr(options, 'FDK', False):
        nPlanes = int(options.NSinos)
        index = options.index
        if isinstance(index, (list, tuple)):
            index = index[0]
        index = np.asarray(index).ravel().astype(np.int64)
        if index.size != nPlanes or z.size % nPlanes != 0 or not np.array_equal(np.sort(index), np.arange(nPlanes)):
            raise ValueError('The plane order of the subsets (options.subsetType >= 8) could not be undone for the SSS '
                             'scatter estimate!')
        zPlanes = z.reshape(nPlanes, -1)
        zNatural = np.empty_like(zPlanes)
        zNatural[index, :] = zPlanes                 # addProjector: z = z[index, :]
        z = zNatural.ravel()
    return z


def _detectorGrid(options):
    """Sampled LORs and the deduplicated detector grid (Werling et al. 2002, sec. 2.2.1).

    The LORs are sampled by taking every coarseness_factor:th RADIAL bin (all angles
    and planes kept). Their endpoints are deduplicated into a transaxial list T and
    an axial list Zc whose product is the sampled detector grid, so that each
    scatter point -> detector ray sum is computed once and reused by every LOR that
    ends on that detector.

    options is an initialized object (addProjector): options.x holds the transaxial coordinates of the sinogram bins
    (four values per bin) and options.z the axial ones (see _naturalPlaneOrderZ for their plane order).

    Returns (T, Zc, idxTA, idxTB, idxZA, idxZB, nRadial, zPairStart, zPairCount, nPairs)."""
    Ndist = int(options.Ndist); Nang = int(options.Nang); NSinos = int(options.NSinos)
    coarse = int(options.coarseness_factor)
    x = np.asarray(options.x, dtype=np.float64).ravel()
    z = _naturalPlaneOrderZ(options)
    if x.size != 4 * Ndist * Nang or z.size < 2 * NSinos:
        raise ValueError('computeRawSSS: options.x has %d and options.z %d elements, expected 4*Ndist*Nang = %d and at least '
                         '2*NSinos = %d. The options object has to be the one a reconstruction of sinogram data has been run '
                         'with.' % (x.size, z.size, 4 * Ndist * Nang, 2 * NSinos))
    nRadial = (Ndist + coarse - 1) // coarse
    # Endpoint-inclusive sampling: the last sample must land on the LAST radial bin, so that
    # the interpolation kernel has something to interpolate towards at the sinogram edge
    # instead of clamping the trailing bins flat (which distorts the scatter tail).
    if nRadial > 1:
        # MATLAB: round(linspace(0, Ndist - 1, nRadial)). linspace is formed as (k * (Ndist - 1)) / (nRadial - 1), as MATLAB
        # does (np.linspace multiplies k by the precomputed step, which can differ by one ulp), and the halves are
        # rounded away from zero as MATLAB's round does
        rows = np.floor((np.arange(nRadial, dtype=np.float64) * (Ndist - 1)) / (nRadial - 1) + 0.5).astype(np.int64)
    else:
        rows = np.zeros(1, dtype=np.int64)
    # sBin = r + ang*nRadial  (r fastest), matching the kernel indexing
    Rg, Ag = np.meshgrid(rows, np.arange(Nang), indexing='ij')
    tb = (Rg + Ag * Ndist).ravel(order='F')
    nBins = tb.size
    P = np.concatenate([np.stack([x[4 * tb], x[4 * tb + 1]], axis=1),
                        np.stack([x[4 * tb + 2], x[4 * tb + 3]], axis=1)], axis=0)
    T, inv = np.unique(P, axis=0, return_inverse=True)
    inv = np.asarray(inv).ravel()
    idxTA = inv[:nBins].astype(np.uint32)
    idxTB = inv[nBins:].astype(np.uint32)
    # Axial: expand each plane into the ring pairs the span compression sums into it.
    #
    # This assumes the measured sinogram is ordered the way OMEGA's segment table orders it. Data
    # binned by a vendor's own listmode converter may use a different plane ordering, in which case
    # the per-plane multiplicity would land on the wrong planes, options.sssRingPairs = False falls
    # back to the single mean coordinate per plane (mirrors computeRawSSS.m).
    if not bool(getattr(options, 'sssRingPairs', True)):
        slc = np.arange(NSinos)
        Zc, invz = np.unique(np.concatenate([z[2 * slc], z[2 * slc + 1]]), return_inverse=True)
        invz = np.asarray(invz).ravel()
        idxZA = invz[:NSinos].astype(np.uint32)
        idxZB = invz[NSinos:].astype(np.uint32)
        return (T, Zc, idxTA, idxTB, idxZA, idxZB, nRadial,
                np.arange(NSinos, dtype=np.uint32),
                np.ones(NSinos, dtype=np.uint32), NSinos)
    ringPairs, pairStart, pairCount = sinogramRingPairs(options)
    nKeep = int(pairStart[NSinos - 1] + pairCount[NSinos - 1])
    ringPairs = ringPairs[:nKeep]
    pairStart = pairStart[:NSinos]
    pairCount = pairCount[:NSinos]
    # Per-ring axial coordinate, taken exactly from OMEGA's own span-1 coordinates (ring gaps included).
    zRing = _ringPositions(options)
    # The ring pairs are (ring at z1, ring at z2) and column 0 is attached to detector A = (x1, y1) below, so the pair
    # means must reproduce each plane's z1/z2. Fail loudly rather than simulate at the wrong axial positions.
    _checkRingPairs(zRing, ringPairs, pairStart, pairCount, z, float(options.cr_pz))
    Zall = np.concatenate([zRing[ringPairs[:, 0]], zRing[ringPairs[:, 1]]])
    Zc, invz = np.unique(Zall, return_inverse=True)
    invz = np.asarray(invz).ravel()
    nPairs = ringPairs.shape[0]
    idxZA = invz[:nPairs].astype(np.uint32)
    idxZB = invz[nPairs:].astype(np.uint32)
    return (T, Zc, idxTA, idxTB, idxZA, idxZB, nRadial,
            pairStart.astype(np.uint32), pairCount.astype(np.uint32), nPairs)


def _sssEfficiency(options, perLOR=None):
    """Plane-averaged detector efficiency used by the SSS estimate (Python mirror of sssEfficiency.m).

    OMEGA's PET reconstruction model is ybar = e * (A x) + scatter + randoms, where e is the
    per-LOR normalization factor that MULTIPLIES the forward projection. The SSS estimate has to be
    multiplied by a scatter efficiency, and the tail fit has to be done on that product, so that the
    scatter is in measured units.

    The scatter efficiency is NOT the full per-LOR normalization: it is the normalization averaged
    over each sinogram plane, i.e. the axial sensitivity only. The radial and angular part of the
    normalization is dominated by geometric factors (solid angle, crystal interference, arc effects)
    that apply to trues but not to the scatter, so applying it to the scatter estimate would put
    geometry into it that the scatter does not share. Within a plane the mean is taken over the entries
    with a finite, positive efficiency. The zeros of the normalization (gaps, dead LORs) are kept as
    zeros, and the other entries of the plane are set to the mean.

    perLOR is the per-LOR efficiency e that is averaged, Ndist*Nang*NSinos entries (more are cut, Fortran
    order), or None when the reconstruction applies no normalization (e = 1). MATLAB's sssEfficiency.m loads
    the normalization itself. Here it is the normalization that loadCorrections (prepass.py), the loading code
    of the reconstruction, has loaded, see _reconstructionEfficiency.

    Ring-pair multiplicity: with span > 1 a sinogram plane is the SUM of pairCount[p] ring pairs (1 or 2 for
    span 3, see sinogramRingPairs), and computeRawSSS (default options.sssRingPairs = True) sums those ring
    pairs itself. OMEGA's forward projector, on the other hand, models only ONE mean LOR per plane, so a
    normalization that is consistent with OMEGA's model carries the plane multiplicity pairCount[p], and the
    plane mean of e contains it. Multiplying the SSS plane (already the ring-pair sum) by that mean would
    apply the multiplicity twice, so the plane mean is divided by pairCount[p] (planes without any ring pair
    count as 1, as in computeRawSSS). With options.sssRingPairs = False the SSS plane is a single mean-LOR
    simulation like the forward model, and no division is done.

    Override: if options.sssEfficiency is given (not None, non-empty) it is used AS GIVEN (also when
    normalization_correction is False), instead of the plane average, i.e. without any division by the
    ring-pair count: it multiplies the SSS plane as computed (the ring-pair sum when options.sssRingPairs is
    True):
      size == NSinos             : one value per sinogram plane (each plane of Ndist*Nang entries gets
                                   a constant value)
      size >= Ndist*Nang*NSinos  : one value per LOR (the first Ndist*Nang*NSinos entries are used)
    Any other size is an error.

    Returns the scatter efficiency as a float32 vector of Ndist*Nang*NSinos entries (Fortran order),
    or None when there is no normalization in the model (e = 1) and no override."""
    nPlane = int(options.Ndist) * int(options.Nang)
    nSino = int(options.NSinos)
    ov = getattr(options, 'sssEfficiency', None)
    if ov is not None and np.size(ov) > 0:
        ov = np.asarray(ov, dtype=np.float64).ravel('F')
        if ov.size == nSino:
            # one value per plane, plane p holds entries p*nPlane ... (p+1)*nPlane-1 of the sinogram vector
            ov = np.repeat(ov, nPlane)
        elif ov.size >= nPlane * nSino:
            ov = ov[:nPlane * nSino]
        else:
            raise ValueError('_sssEfficiency: options.sssEfficiency has %d elements, but it has to have either '
                             'NSinos = %d (one value per sinogram plane) or at least Ndist*Nang*NSinos = %d '
                             '(one value per LOR) elements.' % (ov.size, nSino, nPlane * nSino))
        return ov.astype(np.float32)
    if perLOR is None:
        return None
    eff = np.asarray(perLOR, dtype=np.float64).ravel('F')
    if eff.size < nPlane * nSino:
        raise ValueError('_sssEfficiency: the normalization has %d elements, but at least Ndist*Nang*NSinos = %d are '
                         'needed.' % (eff.size, nPlane * nSino))
    # Reduce the per-LOR efficiency to the plane average (axial sensitivity only). The Ndist*Nang entries of a
    # plane are consecutive in the (Fortran order) sinogram vector. Non-finite and non-positive entries are zeroed
    # BEFORE the sum so that they cannot leak into it, and stay zero.
    e = eff[:nPlane * nSino].reshape(nPlane, nSino, order='F')
    ok = np.isfinite(e) & (e > 0)
    e = np.where(ok, e, 0.)
    planeMean = e.sum(axis=0) / np.maximum(ok.sum(axis=0), 1)      # 0 for a plane without any valid entry
    # Divide by the ring-pair multiplicity of the plane (see the docstring): computeRawSSS already sums the ring
    # pairs. The condition is the one of computeRawSSS.
    if bool(getattr(options, 'sssRingPairs', True)):
        pairCount = sinogramRingPairs(options)[2][:e.shape[1]].astype(np.float64)
        planeMean = planeMean / pairCount
    e = np.where(ok, planeMean[np.newaxis, :], 0.)
    return e.ravel('F').astype(np.float32)


def _reconstructionEfficiency(normalization, fromFile, precorrected):
    """Per-LOR detector efficiency e of the reconstruction, the factor that MULTIPLIES the forward projection in the
    model ybar = e * (A x) + scatter + randoms, from the PET sinogram normalization as loadCorrections (prepass.py)
    stores it in options.normalization. Python counterpart of the per-LOR part of sssEfficiency.m, without a second
    implementation of the loading: the normalization file (the default file of the scanner, or the file of
    options.normalization_datafile with options.use_user_normalization) is found, read and cut to NSinos by
    loadCorrections.

    normalization : options.normalization after loadCorrections, loaded with corrections during the reconstruction
                    (see _prepareScatterEstimation), i.e. as the reconstruction uses it, in the natural order of the
                    sinograms (before the subset permutation of parseInputs).
    fromFile      : True if options.normalization was empty (not prefilled by the user) and loadCorrections loaded
                    it from a file (.mat, .nrm, .npy/.npz, or the Biograph .n/.ptd loader). The file holds correction
                    coefficients c and loadCorrections stores 1 / c (0 where c is 0), which is used as it is during
                    the reconstruction, and with precorrection the measurements are divided by it. So in both cases
                    e is the loaded normalization exactly as loadCorrections produces it. Only non-finite values
                    are set to 0 here (as sssLoadedEfficiency of sssEfficiency.m).
    precorrected  : Only for a prefilled normalization (fromFile False): True if the normalization is applied to the
                    measurements (precorrection) instead of the forward projection. A prefilled normalization then
                    MULTIPLIES the measurements, i.e. it is a correction coefficient c and e = 1 / c (entries <= 0
                    or non-finite give 0). During the reconstruction a prefilled normalization is used as it is,
                    e = normalization.
    Whichever case, entries <= 0 are left out of the plane mean in _sssEfficiency. Returns a float64 vector
    (Fortran order)."""
    v = np.asarray(normalization, dtype=np.float64).ravel('F')
    if fromFile:
        return np.where(np.isfinite(v), v, 0.)
    if not precorrected:
        return v
    ok = np.isfinite(v) & (v > 0)
    e = np.zeros(v.size)
    e[ok] = 1.0 / v[ok]
    return e


def _integerOption(options, name, default):
    """options.<name> (default if it is unset, see _optionValue) as an int, it has to be an integer scalar >= 1."""
    value = np.ravel(_optionValue(options, name, default))
    if value.size != 1 or value.dtype.kind not in 'buif' or not np.isfinite(float(value[0])) or float(value[0]) < 1 \
            or float(value[0]) != np.floor(float(value[0])):
        raise ValueError('computeRawSSS: options.%s must be an integer >= 1.' % name)
    return int(value[0])


def _checkSSSSizes(Ndist, Nang, NSinos, nTOF, nVoxels, prompts=None, randoms=None, image=None, eff=None, maskImage=None,
                   TOFCenter=None):
    """Checks the numbers of elements of the arrays that are handed to the native omegaSSS (None = not checked). The C
    entry point reads them through bare pointers and cannot check their lengths, so a wrong size has to be caught
    here. The arguments are the numbers of elements. The attenuation image is checked in _attenuationVolume."""
    nFull = Ndist * Nang * NSinos
    if prompts is not None and prompts != nFull * nTOF:
        raise ValueError('computeRawSSS: the prompts have %d elements, expected Ndist*Nang*NSinos*(TOF bins) = %d*%d*%d*%d = %d.'
                         % (prompts, Ndist, Nang, NSinos, nTOF, nFull * nTOF))
    if randoms is not None and randoms != nFull * nTOF and not (nTOF > 1 and randoms == nFull):
        raise ValueError('computeRawSSS: the randoms have %d elements, which is neither the size of the prompts (%d) '
                         'nor, for TOF data, the non-TOF sinogram size Ndist*Nang*NSinos (%d).'
                         % (randoms, nFull * nTOF, nFull))
    if image is not None and image != nVoxels:
        raise ValueError('computeRawSSS: the activity image has %d elements, expected Nx*Ny*Nz = %d.' % (image, nVoxels))
    if eff is not None and eff != nFull:
        raise ValueError('computeRawSSS: eff has %d elements, expected Ndist*Nang*NSinos = %d.' % (eff, nFull))
    if maskImage is not None and maskImage != nVoxels:
        raise ValueError('sssMaskAttenuation: options.sssMaskAttenuation has %d elements but the attenuation image has %d, '
                         'it must have the same number of voxels.' % (maskImage, nVoxels))
    if TOFCenter is not None and nTOF > 1 and TOFCenter != nTOF:
        raise ValueError('computeRawSSS: options.TOFCenter has %d entries but %d TOF bins are used.' % (TOFCenter, nTOF))


def _attenuationVolume(vaimennus, Nx, Ny, Nz):
    """The attenuation image as a float64 Nx x Ny x Nz array (1/mm), checked: the number of voxels, and no negative or
    non-finite (NaN, Inf) coefficients."""
    nVoxels = Nx * Ny * Nz
    if np.size(vaimennus) != nVoxels:
        raise ValueError('computeRawSSS: the attenuation image options.vaimennus has %d elements, expected Nx*Ny*Nz = %d. The '
                         'SSS needs an attenuation IMAGE of the size of the reconstructed image (options.CT_attenuation = True).'
                         % (np.size(vaimennus), nVoxels))
    mu = np.asarray(vaimennus, dtype=np.float64).reshape((Nx, Ny, Nz), order='F')
    finite = np.isfinite(mu)
    if not finite.all() or (mu[finite] < 0).any():
        raise ValueError('computeRawSSS: the attenuation image options.vaimennus contains negative or non-finite (NaN, Inf) '
                         'values (minimum %g 1/mm). The attenuation coefficients have to be non-negative.'
                         % (float(mu[finite].min()) if finite.any() else float('nan')))
    return mu


def _scatterPoints(options, mu, dxyz, bxyz):
    """Attenuation threshold and the scatter points of the simulation for the attenuation image mu (Nx x Ny x Nz, 1/mm).

    Returns (mu_limit, spWorld, spMu, useDSS). Raises a ValueError if the image gives no scatter points."""
    # Absolute threshold (1/mm), see computeRawSSS.m. A relative one rides on outliers. The default is 1e-3 1/mm:
    # safely below any tissue (water at 511 keV is 0.0096, lung about 0.0025) but well above air (about 1e-5). The earlier
    # default 0.0024 sat only 3 % below lung (0.002475 in the XCAT phantom).
    mu_limit = float(np.ravel(_optionValue(options, 'mu_limit', 0.))[0])
    if not mu_limit > 0.:
        mu_limit = 1e-3
    muLimitSet = mu_limit
    muMax = float(mu.max())
    if muMax <= mu_limit:
        # Nothing would be kept (e.g. an attenuation map in unexpected units), fall back to the relative threshold
        mu_limit = 0.02 * muMax
        warnings.warn('computeRawSSS: no voxel exceeds the attenuation threshold, falling back to a relative limit. '
                      'Check that options.vaimennus is in 1/mm (water at 511 keV is about 0.0096 1/mm).')
    # Optional double scatter (Watson et al. 2020). The scatter points come out in raster order, so they are
    # shuffled (last argument): a pair is formed with partners a fixed stride away in the list, and only a
    # shuffled list makes those partners spread through the volume instead of being neighbors. The shuffle is
    # a deterministic, RNG-free permutation (see sampleScatterPoints) so that MATLAB and Python agree exactly.
    useDSS = bool(getattr(options, 'useDSS', False))
    # Scatter point jitter: unset (None or empty) means on for the double scatter and off otherwise so an explicit
    # True/False wins. On a regular grid all scatter point pair directions are lattice vectors, which gives the
    # double scatter an angular artifact. The (deterministic) jitter makes the directions continuous. The
    # single scatter alone keeps the cell centres, so its output is unchanged.
    spJitter = bool(np.ravel(_optionValue(options, 'scatterPointJitter', useDSS))[0])
    nbr = int(options.nbr)
    spWorld, spMu = sampleScatterPoints(mu, nbr, mu_limit, list(dxyz), list(bxyz), list(mu.shape), spJitter, useDSS)
    if spWorld.shape[0] == 0:
        raise ValueError('computeRawSSS: the attenuation image gives no scatter points: none of the %d points of the scatter '
                         'point grid (options.nbr = %d per dimension) is in a voxel whose attenuation coefficient exceeds the '
                         'threshold (options.mu_limit: %g 1/mm, used: %g 1/mm, the largest coefficient of the image, max(mu), '
                         'is %g 1/mm). The attenuation image has to be in 1/mm, water at 511 keV is about 0.0096 1/mm: use '
                         'options.attIncm = True for an image that is in 1/cm and options.attIncm = False for one that already '
                         'is in 1/mm.' % (nbr ** 3, nbr, muLimitSet, mu_limit, muMax))
    return mu_limit, spWorld, spMu, useDSS


def computeRawSSS(options, image, prompts, randoms=None, tailMargin=4, eff=None):
    """SSS scatter sinogram, scaled to the measured tails, plus the raw estimate and the mask.

    Python mirror of computeRawSSS.m. The host-side preparation (scatter points, the sampled LOR
    grid, the deduplicated detector lists and the ring pairs of each sinogram plane) is identical,
    and the simulation itself is handed to the SAME C++ code the MATLAB path uses -
    ProjectorClass::computeSSS - through the omegaSSS entry point of the OMEGA shared library.

    options has to be the object a reconstruction has just been run with, i.e. the object
    reconstructions_main worked on (given to it with options.keepOptionsUnchanged = False), still alive and
    not modified since. The following is taken from it, all in the state the pipeline leaves it in:
      options.param            the ctypes struct that transferData() filled for the native reconstruction (an
                               object that has not been reconstructed with has an empty struct). omegaSSS builds
                               its projector from it and the arrays it points to are attributes of options.
      Nx/Ny/Nz, dx/dy/dz, bx/by/bz  the image geometry (arrays after addProjector(), element 0 is used).
      options.x, options.z     the detector coordinates of the sinogram bins. The plane order of z is restored
                               when the subsets have permuted it (_naturalPlaneOrderZ). MATLAB passes x and z in
                               explicitly instead.
      options.vaimennus        the attenuation image as the reconstruction used it: loaded, resized, oriented
                               (rotateAttImage, flipAttImageXY/Z) and in 1/mm (attIncm) by loadCorrections. An
                               image (options.CT_attenuation = True) is not touched after that.
      TOF_bins, TOFCenter, sigma_x, TOF_width  the TOF bins as the reconstruction used them.
    The measurement-sized inputs are NOT taken from options, because the pipeline has precorrected them,
    permuted them into the subset order and added the scatter to the randoms: prompts and randoms are the
    measured data as loaded, in the natural order of the sinograms (Fortran order, TOF bin slowest): prompts
    Ndist*Nang*NSinos*(TOF bins) elements, randoms (or None) the same or, with TOF data, one non-TOF sinogram,
    which is divided evenly among the TOF bins.

    eff (optional) is the scatter efficiency e (plane-averaged normalization, see _sssEfficiency),
    Ndist*Nang*NSinos entries (NOT TOF dimensioned), which multiplies the scatter estimate to put it in
    the units of the measured data. When given, the tail fit is
    done on e * s (s = the raw estimate) and scatterScaled = lambda * e * s, i.e. it is in MEASURED
    units (efficiency included) and must not be divided by the normalization again. scatterRaw
    never includes the efficiency. None = no efficiency.

    Returns (scatterScaled, scatterRaw, tailMask)."""
    Nx = int(options.Nx[0]); Ny = int(options.Ny[0]); Nz = int(options.Nz[0])
    dx = float(options.dx[0]); dy = float(options.dy[0]); dz = float(options.dz[0])
    bx = float(options.bx[0]); by = float(options.by[0]); bz = float(options.bz[0])
    Ndist = int(options.Ndist); Nang = int(options.Nang); NSinos = int(options.NSinos)
    coarse = int(options.coarseness_factor); nbr = int(options.nbr)
    verbose = getattr(options, 'verbose', 1)
    nFull = Ndist * Nang * NSinos
    nVoxels = Nx * Ny * Nz
    # A TOF sinogram carries the bin as its slowest dimension
    nTOF = _tofBinCount(options)

    # ---- Sizes of the inputs (omegaSSS cannot check them) and the attenuation image ----
    _checkSSSSizes(Ndist, Nang, NSinos, nTOF, nVoxels, prompts=int(np.size(prompts)),
                   randoms=None if (randoms is None or np.size(randoms) <= 1) else int(np.size(randoms)),
                   image=int(np.size(image)), eff=None if (eff is None or np.size(eff) == 0) else int(np.size(eff)),
                   TOFCenter=int(np.size(options.TOFCenter)) if nTOF > 1 else None)
    mu = _attenuationVolume(options.vaimennus, Nx, Ny, Nz)
    mu_limit, spWorld, spMu, useDSS = _scatterPoints(options, mu, (dx, dy, dz), (bx, by, bz))
    nScatter = spWorld.shape[0]
    # Attenuation image for the scatter-tail mask only (thin structures such as the patient bed removed, see
    # _sssMaskAttenuation). None = the kernel builds the tail mask from mu itself.
    muMask = _sssMaskAttenuation(mu, options, (dx, dy, dz), mu_limit)
    if muMask is not None and not np.any(muMask):
        # An all-zero mask image would leave no object, so every LOR would be a tail LOR. Without a mask image the kernel
        # builds the tail mask from the physics image mu itself.
        warnings.warn('computeRawSSS: the attenuation image of the scatter-tail mask (options.sssMaskAttenuation or the opening '
                      'of options.vaimennus with options.sssMaskOpening) is all zero. Calling the simulation without a mask '
                      'image: the tail is defined by the attenuation image options.vaimennus.')
        muMask = None
    # Double scatter parameters. An unset option (None) means the default, a zero that has been set is used (DSSRs = 0)
    nDSSpairs = _integerOption(options, 'nDSSpairs', 8)
    DSSRs = float(np.ravel(_optionValue(options, 'DSSRs', 25.))[0])     # default 2.5 cm, the value used in the paper
    if not np.isfinite(DSSRs) or DSSRs < 0.:
        raise ValueError('computeRawSSS: options.DSSRs must be a finite scalar that is not negative.')

    (T, Zc, idxTA, idxTB, idxZA, idxZB, nRadial,
     zPairStart, zPairCount, nPairs) = _detectorGrid(options)
    nT = T.shape[0]; nZ = Zc.size
    nDet = nT * nZ
    nBins = nRadial * Nang
    nCoarse = nBins * NSinos
    if verbose > 1:
        print('SSS: %d sampled LORs, %d distinct detectors (%d transaxial x %d axial), reuse %.0fx'
              % (nCoarse, nDet, nT, nZ, 2.0 * nCoarse / nDet))

    # The kernels use detDim*detDim as the detector face area. The face is cr_p (transaxial) times cr_pz (axial) and
    # the two differ in general, so pass the side of the equal-area square.
    detDim = float(np.sqrt(float(options.cr_p) * float(options.cr_pz)))
    objSize = float(dx * dy * dz * np.count_nonzero(mu > mu_limit))
    spVolume = objSize / max(nScatter, 1)
    g = 1.0
    sigmaKN511 = float(2 * np.pi * ((1 + g) / g**2 * ((2 + 2 * g) / (1 + 2 * g) - np.log(1 + 2 * g) / g)
                                    + np.log(1 + 2 * g) / (2 * g) - (1 + 3 * g) / (1 + 2 * g)**2))
    # Upper energy discriminator (keV): unset or non-positive means 650 keV, as in computeRawSSS.m
    E_UHD = float(np.ravel(_optionValue(options, 'E_UHD', 650.))[0])
    if not E_UHD > 0.:
        E_UHD = 650.

    # ---- Time of flight ----
    # A TOF sinogram carries the bin as its slowest dimension. OMEGA's projector class has already
    # turned TOF_width/TOF_FWHM into the bin centers as signed positions along the LOR (TOFCenter,
    # mm, center bin first then +1, -1, ...) and the spatial resolution sigma_x, so reuse those
    # rather than recomputing them: the scatter then lands in exactly the bins the projector uses.
    if nTOF > 1:
        cmm = 299792458.0 * 1e3                                     # speed of light in mm/s
        uBinW = float(cmm * float(options.TOF_width) / 2.0)         # one TOF bin as a distance (mm)
        sigmaTOF = float(options.sigma_x)
        TOFCenterF = np.asarray(options.TOFCenter, dtype=np.float32).ravel()
        # The emission profile along a ray (counted in steps of uBinW here) has to span the
        # longest scatter point to detector distance that can occur.
        # Safe upper bound by the triangle inequality: no scatter point to detector distance can
        # exceed the largest |detector| plus the largest |scatter point|, both measured from the
        # origin (OMEGA centers both the ring and the image box there).
        maxDet = float(np.hypot(np.sqrt(T[:, 0] ** 2 + T[:, 1] ** 2).max(), np.abs(Zc).max()))
        maxSp = float(np.sqrt(np.sum(spWorld.astype(np.float64) ** 2, axis=1)).max())
        maxRay = maxDet + maxSp
        # nUbins counts steps of uBinW. ProjectorClass::computeSSS samples the profile at the finer step
        # min(uBinW, sigma_x / 4) and rescales it. No upper limit here: it builds the kernels with -DSSSTOFMAXU = the
        # rescaled profile length (and -DSSSTOFMAXBINS = nTOF, -DSSSTOFHALFW from sigma_x / the profile step).
        nUbins = int(np.ceil(maxRay / uBinW)) + 2
    else:
        uBinW = 1.0
        sigmaTOF = 0.0
        TOFCenterF = np.zeros(1, dtype=np.float32)      # dummy pointer, the C++ side ignores it when nTOF <= 1
        nUbins = 1

    # ---- Call the shared C++ library ----
    # This is the same host code the MATLAB path runs (ProjectorClass::computeSSS), only the entry
    # point differs: omegaSSS in the library here, the SSS_matrixfree MEX there.
    libdir, headerDir = _omegaPaths(options)
    headerDir = getattr(options, 'headerDir', '') or headerDir
    from omegatomo.util.nativelib import loadOmegaLibrary
    c_lib = loadOmegaLibrary(libdir, _libNames(options))

    imgF = np.asarray(image, dtype=np.float32).ravel('F')
    muF = mu.astype(np.float32).ravel('F')
    promptsF = np.asarray(prompts, dtype=np.float32).ravel('F')
    if randoms is None or np.size(randoms) <= 1:
        randomsP = ctypes.POINTER(ctypes.c_float)()
    else:
        randomsF = np.asarray(randoms, dtype=np.float32).ravel('F')
        # computeSSS wraps the randoms as exactly as many floats as the prompts (Ndist*Nang*NSinos*nTOF). The delayed
        # randoms are normally NON-TOF, so passing them as they are with TOF data would be read nTOF times past the end
        # of the array. Spread them uniformly over the TOF bins: each bin gets randoms / nTOF (the convention of
        # loadCorrections), replicated along the slowest, TOF dimension (the sizes were checked above).
        if nTOF > 1 and randomsF.size == nFull:
            randomsF = np.tile(randomsF / np.float32(nTOF), nTOF)
        randomsP = randomsF.ctypes.data_as(ctypes.POINTER(ctypes.c_float))
    # Scatter efficiency (plane-averaged normalization): a NULL pointer when there is none
    if eff is None or np.size(eff) == 0:
        effF = None
        effP = ctypes.POINTER(ctypes.c_float)()
    else:
        effF = np.asarray(eff, dtype=np.float32).ravel('F')
        effP = effF.ctypes.data_as(ctypes.POINTER(ctypes.c_float))
    # Attenuation image for the tail mask only: a NULL pointer when the tail mask is built from mu
    if muMask is None:
        maskF = None
        maskP = ctypes.POINTER(ctypes.c_float)()
    else:
        maskF = muMask.astype(np.float32, copy=False).ravel('F')
        maskP = maskF.ctypes.data_as(ctypes.POINTER(ctypes.c_float))
    spW = spWorld.astype(np.float32, copy=False).ravel()     # x,y,z per point
    spM = spMu.astype(np.float32, copy=False).ravel()
    TF = T.astype(np.float32).ravel()            # interleaved [x0,y0,x1,y1,...]
    ZcF = Zc.astype(np.float32).ravel()
    iTA = idxTA.astype(np.uint32, copy=False).ravel()
    iTB = idxTB.astype(np.uint32, copy=False).ravel()
    iZA = idxZA.astype(np.uint32, copy=False).ravel()
    iZB = idxZB.astype(np.uint32, copy=False).ravel()
    pS = zPairStart.astype(np.uint32, copy=False).ravel()
    pC = zPairCount.astype(np.uint32, copy=False).ravel()

    # A TOF sinogram carries the bin as its slowest dimension. The scatter-tail mask comes from the
    # attenuation and is the same in every TOF bin, so it stays a single sinogram (see SSS_matrixfree.cpp,
    # nBinsSino vs. nFull).
    scatterScaled = np.zeros(nFull * nTOF, dtype=np.float32)
    scatterRaw = np.zeros(nFull * nTOF, dtype=np.float32)
    tailMask = np.zeros(nFull, dtype=np.uint8)

    # Exponent of the energy-dependent detection efficiency (511/E)^p, 0 = off. omegaSSS has no argtypes, so it must
    # be passed as an explicit c_float (a bare Python float would be passed as a double).
    detEffExp = float(np.ravel(_optionValue(options, 'sssDetEffExponent', 0.))[0])
    if not np.isfinite(detEffExp):
        raise ValueError('computeRawSSS: options.sssDetEffExponent must be a finite scalar.')

    # Angle and plane step of the thinned LOR grid of the double scatter (integers >= 1, the double scatter is
    # interpolated in between). A non-integer value is an error, as in computeRawSSS.m
    dssAngleStep = _integerOption(options, 'DSSAngleStep', 4)
    dssPlaneStep = _integerOption(options, 'DSSPlaneStep', 4)

    fp = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_float))
    up = lambda a: a.ctypes.data_as(ctypes.POINTER(ctypes.c_uint32))

    status = c_lib.omegaSSS(
        options.param, ctypes.c_char_p(headerDir.encode('utf-8')),
        fp(imgF), fp(muF), fp(promptsF), randomsP,
        fp(spW), fp(spM), fp(TF), fp(ZcF),
        up(iTA), up(iTB), up(iZA), up(iZB),
        up(pS), up(pC), ctypes.c_uint32(nPairs),
        ctypes.c_uint32(nScatter), ctypes.c_uint32(nT), ctypes.c_uint32(nZ),
        ctypes.c_uint32(Ndist), ctypes.c_uint32(Nang), ctypes.c_uint32(NSinos), ctypes.c_uint32(coarse),
        ctypes.c_float(float(options.E_LLD)), ctypes.c_float(E_UHD),
        ctypes.c_float(float(options.Delta_E)),
        ctypes.c_float(detDim), ctypes.c_float(spVolume), ctypes.c_float(sigmaKN511),
        ctypes.c_int32(int(tailMargin)), ctypes.c_uint32(int(options.scatterScale)),
        ctypes.c_uint32(int(useDSS)), ctypes.c_uint32(nDSSpairs), ctypes.c_float(DSSRs),
        ctypes.c_uint32(int(nTOF)), ctypes.c_uint32(int(nUbins)),
        ctypes.c_float(float(uBinW)), ctypes.c_float(float(sigmaTOF)), fp(TOFCenterF),
        ctypes.c_uint32(int(getattr(options, 'deviceNum', 0))), ctypes.c_uint32(int(verbose)),
        fp(scatterScaled), fp(scatterRaw), tailMask.ctypes.data_as(ctypes.POINTER(ctypes.c_uint8)),
        effP, maskP, ctypes.c_float(detEffExp),
        ctypes.c_uint32(dssAngleStep), ctypes.c_uint32(dssPlaneStep))
    if status != 0:
        raise RuntimeError('omegaSSS: the SSS computation failed.')

    shp = (Ndist, Nang, NSinos, nTOF) if nTOF > 1 else (Ndist, Nang, NSinos)
    return (scatterScaled.reshape(shp, order='F'),
            scatterRaw.reshape(shp, order='F'),
            tailMask.reshape((Ndist, Nang, NSinos), order='F').astype(bool))


# ------------------------------------------------------------------------------------------------------------------
# The estimation loop: reconstruct -> simulate -> tail fit (see the module docstring for the objects involved)
# ------------------------------------------------------------------------------------------------------------------

class _ScatterEstimationSetup:
    """What _prepareScatterEstimation() hands to the estimation loop and to the final reconstruction.

    base       : the uninitialized private options that every reconstruction gets a copy of (_nestedOptions).
    forced     : dict of the options that differ in base from the caller's object: the forced SSS options and the
                 loaded measurement data. Applied to the caller's own object when it runs the final reconstruction
                 (options.keepOptionsUnchanged = False).
    prompts    : measured prompts as loaded, summed over the TOF bins if options.TOF_bins_used == 1.
    randoms    : measured randoms as loaded (float), or None without randoms correction.
    eff        : scatter efficiency (_sssEfficiency) or None.
    tailMargin : radial guard bins between the object edge and the scatter tail.
    estimateFile : the scatter estimate file name (options.sssEstimateFile) or None.
    loadEstimate : True if the estimate file exists and is loaded instead of computed (then eff is not formed).
    sinogramSize : size of the estimate as MATLAB sees it (list of ints), the layout of the estimate file.
    settings     : the scatter settings of the estimate file (_estimateSettings).
    attenuationCount, attenuationSum : number of elements and sum of the attenuation image of the simulation.
    efficiencySum, maskAttenuationSum : sums of the user-given options.sssEfficiency and options.sssMaskAttenuation (0 if not given).
    """

    def __init__(self):
        self.base = None
        self.forced = {}
        self.prompts = None
        self.randoms = None
        self.eff = None
        self.tailMargin = 4
        self.verbose = 1
        self.estimateFile = None
        self.loadEstimate = False
        self.sinogramSize = None
        self.settings = None
        self.attenuationCount = 0
        self.attenuationSum = 0.
        self.efficiencySum = 0.
        self.maskAttenuationSum = 0.


def _singleFrame(data, name):
    """The array of static data. One time frame given as a one-element list is accepted, several frames are an error."""
    if isinstance(data, (list, tuple)):
        if len(data) > 1:
            raise ValueError('options.computePETScatter (SSS scatter correction) is only supported with static data (one time '
                             'frame), but %s holds %d time frames!' % (name, len(data)))
        if len(data) == 0:
            return np.empty(0, dtype=np.float32)
        data = data[0]
    return np.asarray(data)


def _prepareScatterEstimation(callerOptions):
    """Checks the options, loads the measured data and forms everything the SSS scatter estimation needs before its
    first reconstruction. Returns a _ScatterEstimationSetup. The caller's object is not modified. If options.sssEstimateFile
    names an existing file, the scatter efficiency is not formed (setup.loadEstimate is True).

    Forced options (the caller's values are replaced in the private copy and a warning is given where that changes
    something the user has selected):
      computePETScatter = False        the nested reconstructions must not start another estimation.
      subtract_scatter = True          the estimate is an additive term in counts. With False master would use it
                                       as a multiplicative correction (corrVector).
      normalize_scatter = False        the estimate already includes the scatter efficiency (measured units).
      scatter_smoothing = False, scatter_variance_reduction = False   the estimate is not measured scatter data.
                                       The randoms options variance_reduction and randoms_smoothing stay as they
                                       are: loadCorrections applies them to the randoms only, before the scatter is
                                       added to the randoms.
      precorrect = True                only with options.corrections_during_reconstruction = False: the estimate
                                       can then only be applied by precorrecting the measurements here, so the
                                       measurement file is read for the raw data (raw_SinM), not for data that
                                       has already been precorrected (precorrect = False is an error, see
                                       _checkSSSOptions, so is the same with PDHG, PDHGL1, PDDY, FISTA, FISTAL1,
                                       LSQR and CGLS, which master always precorrects).
      scatter_correction, ScatterC     set for every reconstruction by the loop (external scatter data is not used).
      SinM, SinDelayed, fpath, randoms_correction   the measurement data as loaded here once, so that the nested
                                       reconstructions do not load (or ask for) the files again. Integer randoms
                                       are converted to float32 (master adds the scatter to the randoms with the
                                       dtype of the randoms) and the randoms array is made Fortran-ordered in memory
                                       (with one subset master hands the array to the native code in its memory
                                       order). Randoms that have been input although
                                       options.randoms_correction is False are left out: with them master would add
                                       the scatter to randoms that are then not used at all.
    """
    from .recomain import _privateOptionsCopy, _loadMeasurementData, _sumTOFBins
    from .prepass import loadCorrections
    if getattr(callerOptions, 'projectorAdded', False):
        # As in reconstructions_main: the copies of an initialized object would be initialized a second time
        raise ValueError('The options object has already been initialized (addProjector() or initProj() has been called), which '
                         'changes several options in place. Use a new projectorClass object for the SSS scatter estimation.')
    setup = _ScatterEstimationSetup()
    setup.verbose = getattr(callerOptions, 'verbose', 1)
    # The checks that do not need an initialized object, before anything is copied or loaded
    callerOptions._checkSSSOptions()
    # The scatter estimate file: its name and folder are checked here, before anything is loaded or computed
    setup.estimateFile = _estimateFileName(getattr(callerOptions, 'sssEstimateFile', None))
    if setup.estimateFile is not None:
        _prepareEstimateFile(setup)
    base = _privateOptionsCopy(callerOptions)
    # base is never run through the pipeline. Its copies record the arrays they share with it themselves
    # (_privateOptionsCopy would deep copy the arrays of an inherited record)
    vars(base).pop('_callerSharedArrays', None)
    setup.base = base

    def force(name, value):
        setattr(base, name, value)
        setup.forced[name] = value

    force('computePETScatter', False)
    if base.scatter_correction:
        warnings.warn('Both options.scatter_correction (external scatter data) and options.computePETScatter (SSS) are enabled. '
                      'The external scatter data is not used, the SSS estimate is the scatter term.')
    if not base.subtract_scatter:
        warnings.warn('options.subtract_scatter = False is not possible with the SSS scatter estimate (it is in counts, an '
                      'additive term). Using options.subtract_scatter = True.')
    force('subtract_scatter', True)
    if base.normalize_scatter or base.scatter_smoothing or base.scatter_variance_reduction:
        warnings.warn('options.normalize_scatter, options.scatter_smoothing and options.scatter_variance_reduction are ignored '
                      'for the SSS scatter estimate.')
    force('normalize_scatter', False)
    force('scatter_smoothing', False)
    force('scatter_variance_reduction', False)
    if not base.corrections_during_reconstruction:
        force('precorrect', True)
    force('scatter_correction', False)
    force('ScatterC', np.empty(0, dtype=np.float32))

    # ---- The source object: initialized, but it only loads ----
    src = _privateOptionsCopy(base)
    src.addProjector()
    if src.errorChecking:
        src._checkAlgorithmSelection()
    # Again, now with the values that addProjector() derives (list-mode data, NSinos, TotSinos, the number of time frames)
    src._checkSSSOptions()
    # The measurement data: the same loading code as in the reconstruction, at the same point of the pipeline
    _loadMeasurementData(src)
    force('fpath', src.fpath)
    force('SinM', src.SinM)
    force('randoms_correction', src.randoms_correction)
    delayed = _singleFrame(src.SinDelayed, 'options.SinDelayed')
    if not src.randoms_correction:
        force('SinDelayed', np.empty(0, dtype=np.float32))
    elif delayed.size > 1:
        if delayed.dtype.kind != 'f':
            delayed = delayed.astype(np.float32)
        # Fortran-ordered memory (no copy if it already is): with one subset master hands a multi-dimensional randoms array to
        # the native code in its memory order, and the sum of the randoms and the estimate takes the memory layout of the randoms
        delayed = np.asfortranarray(delayed)
        setup.randoms = delayed
        force('SinDelayed', delayed)
    else:
        force('SinDelayed', src.SinDelayed)
    # The prompts of the simulation: summed over the TOF bins exactly when the reconstruction sums them. base keeps the
    # data as loaded, every reconstruction sums its own copy as usual.
    _sumTOFBins(src)
    setup.prompts = _singleFrame(src.SinM, 'options.SinM')

    Nx = int(src.Nx[0]); Ny = int(src.Ny[0]); Nz = int(src.Nz[0])
    Ndist = int(src.Ndist); Nang = int(src.Nang); NSinos = int(src.NSinos)
    nTOF = _tofBinCount(src)
    userMask = getattr(src, 'sssMaskAttenuation', None)
    _checkSSSSizes(Ndist, Nang, NSinos, nTOF, Nx * Ny * Nz, prompts=int(setup.prompts.size),
                   randoms=None if setup.randoms is None else int(setup.randoms.size),
                   maskImage=None if (userMask is None or np.size(userMask) == 0) else int(np.size(userMask)),
                   TOFCenter=int(np.size(src.TOFCenter)) if nTOF > 1 else None)
    # The layout and the settings of the scatter estimate file, and its size checked before the estimation
    setup.sinogramSize = _matlabSize((Ndist, Nang, NSinos) + ((nTOF,) if nTOF > 1 else ()))
    setup.settings = _estimateSettings(base, nTOF)
    if setup.estimateFile is not None:
        _checkEstimateSize(setup)

    # ---- The attenuation image and the normalization, loaded by the loading code of the reconstruction ----
    # loadCorrections is run on the source object as a loader only: without randoms and scatter (their data must not be
    # touched) and with the corrections during the reconstruction, in which mode it loads the normalization and stores it as
    # the reconstruction uses it without applying it to the measurements. How the reconstructions apply the normalization is
    # decided by the options of base.
    normalizationFromFile = np.size(src.normalization) == 0
    normalizationPrecorrected = not base.corrections_during_reconstruction
    src.randoms_correction = False
    src.scatter_correction = False
    src.corrections_during_reconstruction = True
    src.precorrect = False
    loadCorrections(src)
    if not setup.loadEstimate:
        # (Not needed when the estimate is loaded from options.sssEstimateFile)
        perLOR = None
        if src.normalization_correction:
            perLOR = _reconstructionEfficiency(src.normalization, normalizationFromFile, normalizationPrecorrected)
        setup.eff = _sssEfficiency(src, perLOR)
    # The attenuation image is checked already here, before the first reconstruction. The simulation itself uses the image of
    # the object of each reconstruction, which is loaded by the same code from the same options.
    mu = _attenuationVolume(src.vaimennus, Nx, Ny, Nz)
    setup.attenuationCount = int(mu.size)
    setup.attenuationSum = float(np.sum(mu, dtype=np.float64))
    # The user-given efficiency and tail mask image, as given (the default efficiency is not formed for this)
    userEfficiency = _optionValue(base, 'sssEfficiency', None)
    setup.efficiencySum = 0. if userEfficiency is None else float(np.sum(userEfficiency, dtype=np.float64))
    setup.maskAttenuationSum = 0. if userMask is None or np.size(userMask) == 0 else float(np.sum(userMask, dtype=np.float64))
    _scatterPoints(src, mu, (float(src.dx[0]), float(src.dy[0]), float(src.dz[0])),
                   (float(src.bx[0]), float(src.by[0]), float(src.bz[0])))
    return setup


def _nestedOptions(setup, estimate):
    """A new, uninitialized options object for one reconstruction: a private copy of the base options with the current
    scatter estimate (None = no scatter correction). It is given to reconstructions_main with keepOptionsUnchanged =
    False, i.e. the pipeline works on this object itself, which afterwards is the object the native reconstruction used.
    The measurement data, the randoms and the estimate are shared with the base options and recorded as such
    (_callerSharedArrays), so the pipeline does not write into them in place."""
    from .recomain import _privateOptionsCopy
    base = setup.base
    if estimate is None:
        base.scatter_correction = False
        base.ScatterC = np.empty(0, dtype=np.float32)
    else:
        base.scatter_correction = True
        base.ScatterC = estimate
    work = _privateOptionsCopy(base)
    work.keepOptionsUnchanged = False
    return work


def _lastIterationImage(result, options):
    """The image of the last iteration (and the only time frame) of what reconstructions_main returned, as an
    Nx x Ny x Nz array. The first output holds the saved iterations along its last dimension."""
    output = np.asarray(result[0] if isinstance(result, (tuple, list)) else result)
    Nx = int(options.Nx[0]); Ny = int(options.Ny[0]); Nz = int(options.Nz[0])
    nVoxels = Nx * Ny * Nz
    if output.size < nVoxels or output.size % nVoxels != 0:
        raise ValueError('SSS scatter estimation: the reconstructed image has %d elements, which is not a multiple of '
                         'Nx*Ny*Nz = %d.' % (output.size, nVoxels))
    return output.reshape((Nx, Ny, Nz, -1), order='F')[:, :, :, -1]


def _runScatterEstimation(setup):
    """The estimation loop of computePETScatterEstimate.m. Returns (scatterEstimate, image): the estimate in the
    shape of the prompts (float32, counts) and the image of the last nested reconstruction."""
    from .recomain import reconstructions_main
    nScatterIter = int(setup.base.nScatterIter)
    estimate = None
    image = None
    for sIter in range(nScatterIter):
        if setup.verbose > 0:
            print('SSS scatter estimation: iteration %d/%d' % (sIter + 1, nScatterIter))
        # (1) Reconstruct with the current estimate: the first round without scatter correction, the later ones with the
        # previous estimate as the additive scatter term. A new object every time, through the normal pipeline.
        work = _nestedOptions(setup, estimate)
        result = reconstructions_main(work)
        # The last iteration of the image is the activity of the simulation
        image = np.asarray(_lastIterationImage(result, work), dtype=np.float32)
        del result
        # (2) Simulate, expand and fit the tails (all on the device, see computeRawSSS). work is now the object the native
        # reconstruction used. The measured prompts and randoms and the efficiency come from the load in
        # _prepareScatterEstimation, in the form the simulation needs.
        scaled = computeRawSSS(work, image, setup.prompts, setup.randoms, setup.tailMargin, setup.eff)[0]
        del work
        # In the shape of the prompts, as MATLAB (reshape(scatterEstimate, size(prompts))): the shape of the measurements when
        # loadCorrections subtracts the estimate from them or adds it to the randoms
        estimate = np.asarray(scaled, dtype=np.float32).reshape(setup.prompts.shape, order='F')
    return estimate, image


_ESTIMATE_FILE_EXTENSIONS = ('.mat', '.npz')
_ESTIMATE_MAT_MAX_BYTES = 2 ** 31       # a mat-file (version 5) written by scipy cannot hold a variable of this size or more
_ESTIMATE_RTOL = 1e-6                   # relative tolerance of the checks of a loaded estimate file
_ESTIMATE_DSS_SETTINGS = ('nDSSpairs', 'DSSAngleStep', 'DSSPlaneStep', 'DSSRs')   # compared only with the double scatter
_ESTIMATE_FIX_MESSAGE = 'Delete the file or give another file name in options.sssEstimateFile to compute a new estimate.'


def _estimateFileName(value):
    """The scatter estimate file name (options.sssEstimateFile) as a str, or None if it is not set (None or ''). Raises a
    ValueError if it is not a str or a path, or if its extension is not .mat or .npz."""
    if value is None:
        return None
    try:
        name = os.fspath(value)
    except TypeError:
        name = None
    if not isinstance(name, str):
        raise ValueError('options.sssEstimateFile has to be empty or a file name (a str or a path)!')
    if len(name) == 0:
        return None
    if os.path.splitext(name)[1].lower() not in _ESTIMATE_FILE_EXTENSIONS:
        raise ValueError('options.sssEstimateFile has to be a .mat or .npz file, not %s!' % name)
    return name


def _matlabSize(shape):
    """The size vector (a list of ints) that MATLAB gives an array of this shape: at least two dimensions and no trailing
    singleton dimensions."""
    size = [int(s) for s in shape]
    while len(size) < 2:
        size.append(1)
    while len(size) > 2 and size[-1] == 1:
        size.pop()
    return size


def _estimateSettings(options, nTOF):
    """The scatter settings of the estimate file as a dict of floats (logicals as 0/1), each with the value that the simulation
    effectively uses, i.e. the default of computeRawSSS (and of the options) where the option is not set. NaN = not set and
    no default. The same settings and defaults as in computePETScatterEstimate.m."""
    def number(name, default):
        return float(np.ravel(_optionValue(options, name, default))[0])
    nan = float('nan')
    settings = {}
    settings['E_LLD'] = number('E_LLD', nan)
    E_UHD = number('E_UHD', 650.)
    settings['E_UHD'] = E_UHD if E_UHD > 0 else 650.         # an unset or non-positive value means 650 keV
    settings['Delta_E'] = number('Delta_E', nan)
    settings['coarseness_factor'] = number('coarseness_factor', nan)
    settings['nbr'] = number('nbr', nan)
    muLimit = number('mu_limit', 0.)
    settings['mu_limit'] = muLimit if muLimit > 0 else 1e-3   # an unset or non-positive value means 1e-3 1/mm
    settings['scatterScale'] = number('scatterScale', nan)
    settings['nScatterIter'] = number('nScatterIter', nan)
    useDSS = number('useDSS', 0.) != 0
    settings['useDSS'] = float(useDSS)
    settings['nDSSpairs'] = number('nDSSpairs', 8.)
    settings['DSSAngleStep'] = number('DSSAngleStep', 4.)
    settings['DSSPlaneStep'] = number('DSSPlaneStep', 4.)
    settings['DSSRs'] = number('DSSRs', 25.)
    settings['sssDetEffExponent'] = number('sssDetEffExponent', 0.)
    settings['sssMaskOpening'] = number('sssMaskOpening', 6.)
    # Ring pairs summed per plane (the default). False only if the option is given and false (as in computeRawSSS.m)
    settings['sssRingPairs'] = float(number('sssRingPairs', 1.) != 0)
    # Scatter point jitter: unset means on with the double scatter and off otherwise
    settings['scatterPointJitter'] = float(number('scatterPointJitter', float(useDSS)) != 0)
    settings['normalization_correction'] = float(number('normalization_correction', 0.) != 0)
    settings['randoms_correction'] = float(number('randoms_correction', 0.) != 0)
    settings['nTOF'] = float(nTOF)
    return settings


def _estimateInfo(setup):
    """The information record (sssInfo) of the scatter estimate file: what the estimate is computed from (the sums of the
    prompts, the randoms and the attenuation image that the estimation uses) and the scatter settings that determine it. The
    scale factors of the iterations are not stored. All the numbers are floats (doubles in a mat-file)."""
    randomsSum = 0. if setup.randoms is None else float(np.sum(setup.randoms, dtype=np.float64))
    return {'version': 1.,
            'created': time.strftime('%Y-%m-%d %H:%M:%S'),
            'sinogramSize': [float(s) for s in setup.sinogramSize],
            'dataCount': float(setup.prompts.size),
            'dataSum': float(np.sum(setup.prompts, dtype=np.float64)),
            'randomsSum': randomsSum,
            'attenuationCount': float(setup.attenuationCount),
            'attenuationSum': float(setup.attenuationSum),
            'efficiencySum': float(setup.efficiencySum),
            'maskAttenuationSum': float(setup.maskAttenuationSum),
            'settings': dict(setup.settings)}


def _prepareEstimateFile(setup):
    """Checks the scatter estimate file before anything is loaded or computed: sets setup.loadEstimate if the file exists
    and otherwise checks that a new file can be written (it is not a folder, its folder exists and, for a .mat file, scipy
    is available). Raises a ValueError if not, so that a long estimation is not lost at its end."""
    name = setup.estimateFile
    if os.path.isdir(name):
        raise ValueError('options.sssEstimateFile (%s) is a folder, not a file name!' % name)
    if os.path.isfile(name):
        setup.loadEstimate = True
        return
    folder = os.path.dirname(os.path.abspath(name))
    if not os.path.isdir(folder):
        raise ValueError('The folder of options.sssEstimateFile (%s) does not exist! Create it before the estimation, so that '
                         'the estimate is not lost at the end.' % folder)
    if os.path.splitext(name)[1].lower() == '.mat':
        try:
            import scipy.io
        except ModuleNotFoundError:
            raise ValueError('scipy package not found! The scatter estimate cannot be saved to a .mat file. Use a .npz file '
                             'in options.sssEstimateFile, or install scipy with "pip install scipy".') from None


def _checkEstimateSize(setup):
    """Checks, before the estimation, that a new estimate fits the file format: a .mat file written from Python cannot
    hold a variable of 2 GB or more."""
    if setup.loadEstimate or os.path.splitext(setup.estimateFile)[1].lower() != '.mat':
        return
    nBytes = 4 * int(setup.prompts.size)
    if nBytes >= _ESTIMATE_MAT_MAX_BYTES:
        raise ValueError('The scatter estimate (%d bytes) is too large to be saved to options.sssEstimateFile (%s): a .mat '
                         'file of this size cannot be written from Python (a variable of a mat-file has to be smaller than '
                         '2^31 bytes). Use a .npz file, or create the file from MATLAB.' % (nBytes, setup.estimateFile))


def _readEstimateFile(name):
    """Reads a scatter estimate file. Returns (estimate, info): the stored array as it was read and the information record
    sssInfo as a dict (None if the file has none). A .mat file is read with pymatreader, as the measurement data."""
    ext = os.path.splitext(name)[1].lower()
    try:
        if ext == '.npz':
            with np.load(name, allow_pickle=False) as data:
                estimate = data['ScatterC'] if 'ScatterC' in data.files else None
                info = json.loads(str(data['sssInfo'].item())) if 'sssInfo' in data.files else None
        else:
            try:
                from pymatreader import read_mat
            except ModuleNotFoundError:
                raise ValueError('pymatreader package not found! Mat-files cannot be loaded. You can install pymatreader '
                                 'package with "pip install pymatreader".') from None
            variables = read_mat(name)
            estimate = variables.get('ScatterC')
            info = variables.get('sssInfo')
    except ValueError as error:
        if str(error).startswith('pymatreader package not found'):
            raise
        raise ValueError('The scatter estimate file %s could not be read (%s). %s' % (name, error, _ESTIMATE_FIX_MESSAGE)) from error
    except (OSError, KeyError, EOFError) as error:
        raise ValueError('The scatter estimate file %s could not be read (%s). %s' % (name, error, _ESTIMATE_FIX_MESSAGE)) from error
    if estimate is None:
        raise ValueError('The scatter estimate file %s does not contain the variable ScatterC! %s' % (name, _ESTIMATE_FIX_MESSAGE))
    return np.asarray(estimate), (info if isinstance(info, dict) else None)


def _infoNumber(value):
    """The first element of a stored value as a float (NaN if it is empty)."""
    value = np.ravel(value)
    return float(value[0]) if value.size > 0 else float('nan')


def _sameEstimateValue(stored, current, tolerance):
    """True if the values are equal within the relative tolerance (an absolute tolerance if the stored value is 0); NaN equals NaN."""
    if np.isnan(stored) or np.isnan(current):
        return bool(np.isnan(stored) and np.isnan(current))
    if stored == 0:
        return abs(current) <= tolerance
    return abs(current - stored) <= tolerance * abs(stored)


def _compareEstimateInfo(name, stored, current):
    """The differences (a list of text lines, empty if there are none) between the information record read from the file
    (stored) and the current one. A field that is missing in the stored record (an older file version) is skipped with a
    warning, and so are the double scatter settings if the double scatter is not on in both."""
    differences = []

    def present(record, field, label):
        if field in record:
            return True
        warnings.warn('computePETScatterEstimate: the scatter estimate file %s has no %s in its sssInfo record (an older file '
                      'version?). It is not checked.' % (name, label))
        return False

    def sizeString(size):
        return '[' + ' '.join(str(int(round(float(s)))) for s in size) + ']'

    # The size and the counts have to be equal
    if present(stored, 'sinogramSize', 'field sinogramSize'):
        storedSize = [int(round(float(s))) for s in np.ravel(stored['sinogramSize'])]
        if storedSize != [int(round(s)) for s in current['sinogramSize']]:
            differences.append('  sinogramSize: stored %s, current %s' % (sizeString(storedSize), sizeString(current['sinogramSize'])))
    if present(stored, 'dataCount', 'field dataCount') and not _sameEstimateValue(_infoNumber(stored['dataCount']), current['dataCount'], 0.):
        differences.append('  dataCount: stored %.10g, current %.10g' % (_infoNumber(stored['dataCount']), current['dataCount']))
    # The attenuation image is on the grid of the reconstruction. With another number of voxels (another image size) it cannot
    # be compared: a warning is given and neither its count nor its sum is an error
    if present(stored, 'attenuationCount', 'field attenuationCount'):
        if _sameEstimateValue(_infoNumber(stored['attenuationCount']), current['attenuationCount'], 0.):
            if present(stored, 'attenuationSum', 'field attenuationSum') and not _sameEstimateValue(
                    _infoNumber(stored['attenuationSum']), current['attenuationSum'], _ESTIMATE_RTOL):
                differences.append('  attenuationSum: stored %.10g, current %.10g'
                                   % (_infoNumber(stored['attenuationSum']), current['attenuationSum']))
        else:
            warnings.warn('computePETScatterEstimate: the attenuation image has another size than when the scatter estimate file '
                          '%s was saved (stored %.10g elements, current %.10g), for example because the image size of the '
                          'reconstruction is different. The attenuation data are not checked.'
                          % (name, _infoNumber(stored['attenuationCount']), current['attenuationCount']))
    # The sums are compared with a relative tolerance
    for field in ('dataSum', 'randomsSum', 'efficiencySum', 'maskAttenuationSum'):
        if present(stored, field, 'field ' + field) \
                and not _sameEstimateValue(_infoNumber(stored[field]), current[field], _ESTIMATE_RTOL):
            differences.append('  %s: stored %.10g, current %.10g' % (field, _infoNumber(stored[field]), current[field]))
    # The scatter settings. The double scatter settings do not matter without the double scatter.
    if present(stored, 'settings', 'field settings') and isinstance(stored['settings'], dict):
        storedSettings = stored['settings']
        currentSettings = current['settings']
        bothDSS = 'useDSS' in storedSettings and _infoNumber(storedSettings['useDSS']) != 0 and currentSettings['useDSS'] != 0
        for field, value in currentSettings.items():
            if field in _ESTIMATE_DSS_SETTINGS and not bothDSS:
                continue
            if not present(storedSettings, field, 'setting ' + field):
                continue
            if not _sameEstimateValue(_infoNumber(storedSettings[field]), value, _ESTIMATE_RTOL):
                differences.append('  settings.%s: stored %.10g, current %.10g' % (field, _infoNumber(storedSettings[field]), value))
    return differences


def _loadScatterEstimate(setup):
    """Loads the scatter estimate of options.sssEstimateFile and checks it against the current data and scatter settings
    (a ValueError if they differ). Returns the float32 estimate in the shape of the prompts."""
    name = setup.estimateFile
    stored, info = _readEstimateFile(name)
    differences = []
    if stored.size != setup.prompts.size:
        differences.append('  number of elements of the estimate: stored %d, current %d' % (stored.size, setup.prompts.size))
    created = 'unknown date'
    if info is None:
        warnings.warn('computePETScatterEstimate: the scatter estimate file %s has no sssInfo record (was it written by OMEGA?). '
                      'Only the number of elements can be checked.' % name)
    else:
        if isinstance(info.get('created'), str):
            created = info['created']
        differences += _compareEstimateInfo(name, info, _estimateInfo(setup))
    if len(differences) > 0:
        raise ValueError('The scatter estimate file %s was computed from other data or with other scatter settings:\n%s\n%s'
                         % (name, '\n'.join(differences), _ESTIMATE_FIX_MESSAGE))
    # The dimension order of MATLAB: a reader that gives the axes of a MATLAB array reversed (h5py with a mat-file of version
    # 7.3) is recognized by the stored size. Singleton dimensions may have been squeezed, they are not compared.
    if info is not None and 'sinogramSize' in info:
        want = tuple(int(round(float(s))) for s in np.ravel(info['sinogramSize']) if int(round(float(s))) != 1)
        got = tuple(s for s in stored.shape if s != 1)
        if got != want and got == want[::-1]:
            stored = stored.T
        elif got != want:
            raise ValueError('The scatter estimate file %s is inconsistent: the estimate has the shape %s, but its sinogramSize '
                             'is %s. %s' % (name, tuple(stored.shape), tuple(np.ravel(info['sinogramSize'])), _ESTIMATE_FIX_MESSAGE))
    estimate = np.asarray(stored, dtype=np.float32).reshape(-1, order='F').reshape(setup.prompts.shape, order='F')
    if setup.verbose > 0:
        print('SSS scatter estimate loaded from %s (saved %s)' % (name, created))
    return estimate


def _saveScatterEstimate(setup, estimate):
    """Saves the scatter estimate and its information record to options.sssEstimateFile (.mat or .npz). The estimate is
    written in the dimension order of MATLAB (setup.sinogramSize), the file is written to a temporary name first so that
    an interrupted write does not leave a file that would be loaded later."""
    name = setup.estimateFile
    info = _estimateInfo(setup)
    array = np.asarray(estimate, dtype=np.float32).reshape(setup.sinogramSize, order='F')
    tmpName = name + '.tmp'
    try:
        with open(tmpName, 'wb') as fid:
            if os.path.splitext(name)[1].lower() == '.npz':
                np.savez(fid, ScatterC=array, sssInfo=np.array(json.dumps(info)))
            else:
                from scipy.io import savemat
                matInfo = dict(info)
                matInfo['sinogramSize'] = np.array(info['sinogramSize'], dtype=np.float64)
                # (savemat does not compress by default, do_compression=False, which is what is wanted here)
                savemat(fid, {'ScatterC': array, 'sssInfo': matInfo})
        os.replace(tmpName, name)
    except BaseException:
        try:
            os.remove(tmpName)
        except OSError:
            pass
        raise
    if setup.verbose > 0:
        print('SSS scatter estimate saved to %s' % name)


def _scatterEstimateWithFile(setup):
    """The scatter estimate of a prepared setup, with options.sssEstimateFile: loaded from the file if it exists (the
    estimation loop is not run, the image is None), otherwise estimated (_runScatterEstimation) and, if a file name is given,
    saved to it. Returns (estimate, image) as _runScatterEstimation does."""
    if setup.estimateFile is None:
        return _runScatterEstimation(setup)
    if setup.loadEstimate:
        return _loadScatterEstimate(setup), None
    estimate, image = _runScatterEstimation(setup)
    _saveScatterEstimate(setup, estimate)
    return estimate, image


def computePETScatterEstimate(options, returnImage=False):
    """Iterative SSS scatter estimate (Python counterpart of computePETScatterEstimate.m).

    options is the options object as given to reconstructions_main: not initialized (no addProjector() or initProj()
    call) and with the SSS options set (options.computePETScatter itself is not needed). It is not modified. The
    measurement data is taken from options.SinM/options.SinDelayed or loaded from options.fpath as in a reconstruction.

    For round = 1 ... options.nScatterIter the data is reconstructed with the user's reconstruction settings (the first
    round without scatter correction, the later ones with the estimate of the previous round as the additive scatter
    term), the scatter is simulated from the last iteration of that image and the attenuation image, and fitted to the
    measured data in the scatter tails (computeRawSSS, on the device).

    The estimate is in MEASURED units: the scatter efficiency e (plane-averaged normalization, see
    _sssEfficiency) is applied BEFORE the tail fit, so the fit is done on e * s and the returned
    estimate is lambda * e * s, in counts. To reconstruct with it, input it as options.ScatterC with
    options.scatter_correction = True, options.subtract_scatter = True and options.normalize_scatter = False
    (reconstructions_main does this itself when options.computePETScatter is True). Without normalization
    correction e = 1.

    Returns the scatter sinogram (float32) in the shape of the measurement data, TOF-resolved if the data is
    reconstructed with TOF, with returnImage = True the tuple (scatter sinogram, image of the last round). The image is
    None when the estimate was loaded from options.sssEstimateFile (no estimation was done).

    Saving and reusing the estimate: if options.sssEstimateFile is a file name (a str or a path, .mat or .npz, '' = off), the
    estimate is saved to the file when it has been computed and loaded from it when the file exists, without the estimation
    (neither the reconstructions nor the scatter efficiency are computed), so that the same data can be reconstructed again
    without computing the estimate again. The file holds ScatterC (the estimate, float32, in the dimension order of MATLAB,
    (Ndist, Nang, NSinos[, TOF bins]). A .mat file written here can be read by MATLAB and the other way round) and the record
    sssInfo with the version, the creation time, the size of the estimate, the number of elements and the sums of the prompts,
    the randoms of the tail fit and the attenuation image, and the scatter settings that determine the estimate (E_LLD, E_UHD,
    Delta_E, coarseness_factor, nbr, mu_limit, scatterScale, nScatterIter, useDSS, nDSSpairs, DSSAngleStep, DSSPlaneStep,
    DSSRs, sssDetEffExponent, sssMaskOpening, sssRingPairs, scatterPointJitter, normalization_correction, randoms_correction
    and the number of TOF bins nTOF, with their defaults where an option is not set) and the sums of the user-given
    options.sssEfficiency and options.sssMaskAttenuation (efficiencySum, maskAttenuationSum, 0 if not given). The
    normalization data themselves are NOT checked (only whether the normalization correction is on), so after changing the
    normalization the file has to be deleted. The attenuation image is compared on the grid of the reconstruction: if its
    number of elements differs from the stored one (for example because the image size of the reconstruction is different) it
    cannot be compared and a warning is given instead of an error. A loaded file is compared with the current ones (the
    double scatter settings only if useDSS is on in both, with a relative tolerance of 1e-6) and a ValueError is raised if the file
    was computed from other data or with other scatter settings. The reconstruction algorithm, its parameters, the subsets
    and the image size are not stored or compared. A file without sssInfo is used, with a warning, if it has as many elements
    as the prompts. The extension and the folder of a new file are checked before the estimation starts, and a .mat file
    of 2 GB or more cannot be written from Python (use .npz)."""
    estimate, image = _scatterEstimateWithFile(_prepareScatterEstimation(options))
    if returnImage:
        return estimate, image
    return estimate


def _reconstructWithSSS(callerOptions):
    """reconstructions_main for options.computePETScatter = True: estimates the scatter (see computePETScatterEstimate and
    the module docstring) and reconstructs with the estimate. Returns what reconstructions_main returns.

    options.keepOptionsUnchanged = True (default): the final reconstruction is run with a private copy like the nested
    ones. The caller's object only receives options.image_properties, as in any reconstruction.
    options.keepOptionsUnchanged = False: the nested reconstructions cannot run with the caller's object (it can be
    initialized only once), so the estimation uses private copies as above and only the final reconstruction is run with
    the caller's object, in place. Before that the forced SSS options (computePETScatter = False, subtract_scatter = True,
    ...), the loaded measurement data and the estimate (ScatterC, with scatter_correction = True) are stored in it, so
    afterwards it is the initialized object of the final reconstruction, as after any reconstruction with
    keepOptionsUnchanged = False."""
    from .recomain import reconstructions_main
    if getattr(callerOptions, 'verbose', 1) > 0:
        print('Computing the PET scatter estimate with the single scatter simulation (SSS)')
    setup = _prepareScatterEstimation(callerOptions)
    estimate, _ = _scatterEstimateWithFile(setup)
    if getattr(callerOptions, 'keepOptionsUnchanged', True):
        final = _nestedOptions(setup, estimate)
        result = reconstructions_main(final)
        if 'image_properties' in vars(final):
            callerOptions.image_properties = final.image_properties
        return result
    for name, value in setup.forced.items():
        setattr(callerOptions, name, value)
    callerOptions.scatter_correction = True
    callerOptions.ScatterC = estimate
    return reconstructions_main(callerOptions)
