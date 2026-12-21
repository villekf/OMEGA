"""
Automatic CT backprojection mask (prototype).

autoMaskCT() derives a voxel mask (and optionally a ray mask) from the measured CT projections alone: detector
samples that see only air are found by thresholding the (smoothed) line integrals, the air indicator of the
detector is backprojected with OMEGA's own projector onto a coarse grid, and every voxel that is hit by an
"air" ray in more than a small fraction of the views that see it is dropped. The result is conservative:
a voxel is skipped only if (almost) all the rays through it miss the object.

The module only needs numpy and scipy at import time; cupy/pyopencl are imported when a backend is used. It works
both as omegatomo.util.automask and as a single copied file imported as plain automask.
"""
import copy
import os
import time
import warnings
from concurrent.futures import ThreadPoolExecutor

import numpy as np
import scipy.ndimage as ndi


# ---------------------------------------------------------------------------------------------------------------------
# helpers
# ---------------------------------------------------------------------------------------------------------------------
def _mapChunks(fn, items, nThreads):
    """[fn(item) for item in items], on up to nThreads threads (the results are in the order of items). The functions used here write
    their own slice of an output array, so the result does not depend on the number of threads."""
    items = list(items)
    if nThreads <= 1 or len(items) <= 1:
        return [fn(i) for i in items]
    with ThreadPoolExecutor(min(nThreads, len(items))) as ex:
        return list(ex.map(fn, items))


def _scalar(value, default=0.0):
    """First element of a scalar/array option as float, `default` if it is None or empty."""
    if value is None:
        return float(default)
    a = np.asarray(value)
    if a.size == 0:
        return float(default)
    return float(a.ravel()[0])


def _dim(value):
    return int(round(_scalar(value, 1)))


def _copyValueFn():
    """OMEGA's own recursive container copy (proj._copyValue), with a local fallback if OMEGA cannot be imported."""
    try:
        from omegatomo.projector.proj import _copyValue
        return _copyValue
    except Exception:
        def _cv(value):
            if isinstance(value, np.ndarray):
                return value.copy(order='K')
            if isinstance(value, list):
                return [_cv(v) for v in value]
            if isinstance(value, tuple):
                items = [_cv(v) for v in value]
                if hasattr(value, '_fields'):
                    return type(value)(*items)
                return tuple(items)
            if isinstance(value, dict):
                return {k: _cv(v) for k, v in value.items()}
            return value
        return _cv


# Large measurement-sized fields of the options object that the coarse projector does not need. They are not copied
# (the copy gets the class default, i.e. empty) so that the copy costs no memory.
_DATA_FIELDS = ('SinM', 'SinDelayed', 'ScatterC', 'normalization', 'corrVector', 'vaimennus', 'x0', 'maskFP',
                'maskBP', 'maskPrior', 'trIndex', 'axIndex', 'TOFIndices')

# Boolean/integer switches of reconstruction algorithms, priors and corrections that are turned off on the copy.
_OFF_FLAGS = ('OSEM', 'LSQR', 'CGLS', 'SART', 'FISTA', 'FISTAL1', 'MRAMLA', 'RAMLA', 'ROSEM', 'RBI', 'DRAMA', 'COSEM',
              'ECOSEM', 'ACOSEM', 'OSL_OSEM', 'MBSREM', 'BSREM', 'ROSEM_MAP', 'OSL_RBI', 'PKMA', 'SPS', 'PDHG',
              'PDHGKL', 'PDHGL1', 'PDDY', 'ASD_POCS', 'FDK', 'SAGA', 'BB', 'MAP',
              'MRP', 'quad', 'Huber', 'L', 'FMH', 'weighted_mean', 'TV', 'AD', 'APLS', 'TGV', 'NLM', 'RDP', 'GGMRF',
              'ProxTV', 'ProxTGV', 'ProxNLM', 'ProxRDP', 'NLTV', 'NLRD', 'NLLange', 'NLGGMRF', 'NLGM', 'NLM_MRP',
              'offsetCorrection', 'use_psf', 'useMaskFP', 'useMaskBP', 'usePriorMask', 'normalization_correction',
              'attenuation_correction', 'randoms_correction', 'scatter_correction', 'compute_sensitivity_image',
              'useEFOV', 'useMultiResolutionVolumes', 'largeDim',
              # master (single scatter simulation): the switch of the SSS scatter estimation and of its double scatter term
              'computePETScatter', 'useDSS')


def _privateCopy(options, placeholder):
    """
    Private working copy of `options` for the coarse projector. Same mechanism as
    omegatomo.reconstruction.recomain._privateOptionsCopy (shallow copy.copy, then every instance attribute is
    replaced by _copyValue(...) so that no array or container is shared with the caller, and a fresh ctypes
    parameter struct), except that the measurement-sized data fields are not copied but reset to their class default.
    The caller's object is never written to.
    """
    cv = _copyValueFn()
    work = copy.copy(options)
    if hasattr(options, 'param'):
        work.param = type(options.param)()
    cls = type(options)
    for name, value in list(vars(options).items()):
        if name == 'param':
            continue
        if name in _DATA_FIELDS:
            default = getattr(cls, name, None)
            setattr(work, name, cv(default) if default is not None else np.empty(0, dtype=np.float32))
        else:
            setattr(work, name, cv(value))
    for name in _DATA_FIELDS:
        if name not in vars(work):
            default = getattr(cls, name, None)
            if default is not None:
                setattr(work, name, cv(default))
    # Detached from anything the caller may have initialized
    work.projectorAdded = False
    work.projectorInitialized = False
    work.SinM = placeholder
    return work


def _configureCopy(work, Nc, subsets, backend):
    work.Nx, work.Ny, work.Nz = int(Nc[0]), int(Nc[1]), int(Nc[2])
    work.projector_type = 4
    work.subsets = int(subsets)
    work.subsetType = 8
    work.Nt = 1
    work.usingLinearizedData = True      # the placeholder data must not be linearized by the prepass of initProj()
    work.Niter = 1
    dLold = _scalar(getattr(work, 'dL', 0.0), 0.0)
    work.dL = min(dLold, 0.5) if dLold > 0 else 0.5
    work.verbose = 0
    work.CT = True
    work.listmode = 0
    work.sampling = 1
    work.filteringIterations = 0
    work.saveNIter = np.empty(0, dtype=np.uint32)
    for name in _OFF_FLAGS:
        if hasattr(work, name):
            setattr(work, name, False)
    work.OSL_COSEM = 0
    # nChunks > 1 without largeDim divides the forward projection of projector types 1, 4 and 5 into z-slabs: not wanted on the copy
    work.nChunks = 1
    for name in ('precondTypeImage', 'precondTypeMeas'):
        if hasattr(work, name):
            arr = np.array(getattr(work, name), copy=True)
            arr[...] = False
            setattr(work, name, arr)
    work.maskBP = np.empty(0, dtype=np.uint8)
    work.maskFP = np.empty(0, dtype=np.uint8)
    work.x0 = np.empty(0, dtype=np.float32)
    work.useAF = False
    work.useCPU = False
    work.useMetal = False
    work.useTorch = False
    if backend == 'cupy':
        work.useCUDA = True
        work.useCuPy = True
    else:
        work.useCUDA = False
        work.useCuPy = False
    return work


class _Dev(object):
    """Minimal host<->device transfer wrapper for the operator interface (cupy or pyopencl)."""

    def __init__(self, work, backend):
        self.work = work
        self.be = backend
        if backend == 'cupy':
            import cupy as cp
            self.cp = cp
        else:
            import pyopencl as cl
            import pyopencl.array  # noqa: F401 (initProjector uses cl.array without importing it)
            self.cl = cl

    def up(self, a):
        flat = np.ascontiguousarray(np.asarray(a, np.float32).ravel(order='F'))
        if self.be == 'cupy':
            return self.cp.asarray(flat)
        return self.cl.array.to_device(self.work.queue, flat)

    def down(self, d):
        if self.be == 'cupy':
            return self.cp.asnumpy(d)
        return d.get(self.work.queue)

    def ones(self, n):
        if self.be == 'cupy':
            return self.cp.ones(int(n), dtype=self.cp.float32)
        return self.up(np.ones(int(n), np.float32))

    def release(self):
        if self.be == 'cupy':
            try:
                self.cp.get_default_memory_pool().free_all_blocks()
                self.cp.get_default_pinned_memory_pool().free_all_blocks()
            except Exception:
                pass


def _releaseProjector(work):
    """Releases the device memory that the operators of the private projector object keep between calls (CUDA arrays or OpenCL
    images of the texture cache, projectorClass.releaseTextureCache); nothing happens if the object has no such method."""
    fn = getattr(work, 'releaseTextureCache', None)
    if fn is not None:
        try:
            fn()
        except Exception:
            pass


def _applyUserMask(fp, valid2D, valid3D):
    """Ray mask AND the user's mask (2D form broadcast over the projections); fp is changed in place."""
    if valid2D is not None:
        fp *= valid2D[:, :, None].astype(np.uint8)
    elif valid3D is not None:
        fp *= valid3D.astype(np.uint8)
    return fp


def _fallbackResult(options, reason, nR, nC, nP, N, mask3D, computeMaskFP, info, t0, valid2D=None, valid3D=None):
    warnings.warn('autoMaskCT: ' + reason + '; returning an all-ones mask.')
    shape = (N[0], N[1], N[2]) if mask3D else (N[0], N[1])
    maskBP = np.ones(shape, dtype=np.uint8, order='F')
    maskFP = np.ones((nR, nC, nP), dtype=np.uint8, order='F') if computeMaskFP else None
    if maskFP is not None:
        _applyUserMask(maskFP, valid2D, valid3D)
    info['fallback'] = reason
    info['keptFraction'] = 1.0
    info['keptFraction2D'] = 1.0
    info['timings']['total'] = time.time() - t0
    return {'maskBP': maskBP, 'maskFP': maskFP,
            'bbox': (0, N[0], 0, N[1], 0, N[2]), 'info': info}


def _anglesRad(options, nP):
    """Projection angles in radians (OMEGA's unit rule, proj.py: degrees if max(|angles|) > 6 pi and not helical), or None."""
    a = getattr(options, 'angles', None)
    if a is None:
        return None
    try:
        a = np.asarray(a, dtype=np.float64).ravel()
    except Exception:
        return None
    if a.size != nP or a.size == 0 or not np.all(np.isfinite(a)):
        return None
    if np.max(np.abs(a)) > 6.0 * np.pi and not getattr(options, 'useHelical', False):
        a = a * (np.pi / 180.0)
    return a


def _carveStride(options, nP, viewStep, carveAngleStep):
    """Stride of the view subsampling of the carving stage (every stride-th projection is used)."""
    if viewStep is not None:
        s = int(viewStep)
    else:
        s = None
        ang = _anglesRad(options, nP)
        if ang is not None and ang.size > 1:
            delta = float(np.median(np.abs(np.diff(ang))))
            if np.isfinite(delta) and delta > 0:
                s = int(np.floor(np.radians(carveAngleStep) / delta + 1e-6))
        if s is None:
            s = nP // 90
    return int(max(1, min(s, nP)))


def _constantAir(ps, minContrast, maxContrast, noiseFactor=5.0):
    """
    Constant air level from the histogram of the smoothed line integrals. Returns (tau, airLevel, sigma, reason);
    tau is None and reason set if no usable air level is found.
    """
    view = ps.reshape(-1, order='F')
    stride = max(1, int(np.ceil(view.size / 4e6)))
    v = view[::stride]
    v = v[np.isfinite(v)].astype(np.float64)
    if v.size == 0 or np.count_nonzero(v < 0.2) < 0.01 * v.size:
        return None, None, None, 'no air detected'
    lo = max(float(v.min()), -0.5)
    hist, edges = np.histogram(v, bins=512, range=(lo, 0.2))
    k = int(np.argmax(hist))
    a0 = 0.5 * (edges[k] + edges[k + 1])
    if np.count_nonzero(np.abs(v - a0) <= 0.05) < 0.01 * v.size:
        return None, None, None, 'no air detected'
    if abs(a0) > 0.1:
        return None, None, None, 'air level implausible (check the flat value)'
    sel = v[(v >= a0 - 0.2) & (v < a0)]
    sigma = float(np.median(a0 - sel) / 0.6745) if sel.size > 0 else 0.0
    tau = a0 + min(max(noiseFactor * sigma, minContrast), maxContrast)
    return float(tau), float(a0), sigma, None


def _monomials(order, useU, useV):
    ex = []
    for i in range(order + 1):
        if i > 0 and not useU:
            continue
        for j in range(order + 1 - i):
            if j > 0 and not useV:
                continue
            ex.append((i, j))
    return ex


def _percentile3Nan(a, p):
    """Percentile along the third axis over the finite values of each pixel (numpy's linear interpolation), NaN if none."""
    s = np.sort(a, axis=2).astype(np.float64)          # NaN sorts last
    cnt = np.isfinite(a).sum(axis=2)
    pos = (cnt - 1) * (p / 100.0)
    lo = np.floor(pos)
    t = pos - lo
    loi = np.clip(lo, 0, None).astype(np.int64)
    hii = np.minimum(loi + 1, np.maximum(cnt - 1, 0))
    a1 = np.take_along_axis(s, loi[:, :, None], 2)[:, :, 0]
    b1 = np.take_along_axis(s, hii[:, :, None], 2)[:, :, 0]
    d = b1 - a1
    q = np.where(t >= 0.5, b1 - d * (1 - t), a1 + d * t)
    q[cnt == 0] = np.nan
    return q


def _surfaceAir(ps, airOrder, airPercentile, maxAirVariation, maxAirOffset, minContrast, maxContrast, noiseFactor=5.0):
    """
    Per-pixel air surface (low-order polynomial over the detector) plus a per-view offset, estimated from the smoothed
    line integrals `ps` (nR, nC, K) of the carving views. On success `ps` is changed in place so that the air level is
    0, and (tau, stats, None) is returned; otherwise (None, stats, reason) and `ps` is not modified.
    """
    nR, nC, K = ps.shape
    stats = {}
    # a. block mean over the detector (each side at most about 256)
    fr = max(1, int(np.ceil(nR / 256.0)))
    fc = max(1, int(np.ceil(nC / 256.0)))
    nRb, nCb = nR // fr, nC // fc
    pb = np.empty((nRb, nCb, K), dtype=np.float32)
    ch = max(1, int(8e6 // max(1, nR * nC)))
    for k0 in range(0, K, ch):
        k1 = min(K, k0 + ch)
        blk = ps[:nRb * fr, :nCb * fc, k0:k1].reshape(nRb, fr, nCb, fc, k1 - k0)
        fin = np.isfinite(blk)
        if fin.all():
            pb[:, :, k0:k1] = blk.mean(axis=(1, 3))
        else:
            # samples excluded by the user's mask are NaN: block mean over the finite samples, NaN if there are none
            cnt = fin.sum(axis=(1, 3))
            sm = np.where(fin, blk, 0).sum(axis=(1, 3), dtype=np.float64)
            pb[:, :, k0:k1] = np.where(cnt > 0, sm / np.maximum(cnt, 1), np.nan)
    ub = 2.0 * (np.arange(nRb) * fr + fr / 2.0) / nR - 1.0
    vb = 2.0 * (np.arange(nCb) * fc + fc / 2.0) / nC - 1.0
    # b. low percentile over the views
    if np.isnan(pb).any():
        q = _percentile3Nan(pb, airPercentile)
    else:
        q = np.percentile(pb, airPercentile, axis=2).astype(np.float64)
    del pb
    # c. candidate air pixels
    fin = np.isfinite(q)
    if not fin.any():
        return None, stats, 'no air detected'
    qLo = float(np.percentile(q[fin], 1.0))
    if qLo > maxAirOffset:
        return None, stats, 'no air detected'
    C = fin & (q <= qLo + maxAirVariation)
    if C.mean() < 0.02:
        return None, stats, 'no air detected'
    # d. asymmetric least-squares polynomial fit
    ex = _monomials(airOrder, nRb >= 4, nCb >= 4)
    Ub, Vb = np.meshgrid(ub, vb, indexing='ij')
    uC = Ub[C]
    vC = Vb[C]
    yC = q[C]
    X = np.stack([uC ** i * vC ** j for (i, j) in ex], axis=1)
    w = np.ones(yC.size)
    sw = np.sqrt(w)
    coef = np.linalg.lstsq(X * sw[:, None], yC * sw, rcond=None)[0]
    for it in range(20):
        fitC = X @ coef
        wn = np.where(yC < fitC, 0.95, 0.05)
        if it > 0 and np.array_equal(wn, w):
            break
        w = wn
        sw = np.sqrt(w)
        coef = np.linalg.lstsq(X * sw[:, None], yC * sw, rcond=None)[0]
    fitC = X @ coef
    # e. full-resolution surface, clamped to the range of the fit over C
    u = 2.0 * (np.arange(nR) + 0.5) / nR - 1.0
    v = 2.0 * (np.arange(nC) + 0.5) / nC - 1.0
    a = np.zeros((nR, nC), dtype=np.float64)
    for c, (i, j) in zip(coef, ex):
        a += c * (u ** i)[:, None] * (v ** j)[None, :]
    fmin, fmax = float(fitC.min()), float(fitC.max())
    a = np.clip(a, fmin, fmax)
    # f. guards
    med = float(np.median(fitC))
    stats.update({'airLevel': med, 'airRange': (fmin, fmax)})
    if abs(med) > maxAirOffset:
        return None, stats, 'air level implausible (check the flat value)'
    cov = float(np.mean(np.abs(yC - fitC) <= 0.03))
    stats['airCoverage'] = cov
    if cov < 0.5:
        return None, stats, 'air level not uniform enough'
    # g. per-view offsets (only negative ones are applied), h. subtraction in place, i. noise of the residuals
    Cfull = np.zeros((nR, nC), dtype=bool)
    Cfull[:nRb * fr, :nCb * fc] = np.repeat(np.repeat(C, fr, axis=0), fc, axis=1)
    Cflat = np.flatnonzero(Cfull.ravel(order='F'))
    aF = a.astype(np.float32)
    aC = aF.ravel(order='F')[Cflat]
    nMin = 0.01 * nR * nC
    ck = np.zeros(K)
    st = max(1, int(np.ceil(Cflat.size * K / 4e6)))
    resid = []
    for k in range(K):
        pv = ps[:, :, k].ravel(order='F')
        d = pv[Cflat] - aC
        d = d[d <= 0.1]
        if d.size >= nMin:
            ck[k] = min(0.0, float(np.median(d)))
        ps[:, :, k] -= aF + np.float32(ck[k])
        pv = ps[:, :, k].ravel(order='F')
        resid.append(pv[Cflat[(k % st)::st]])
    r = np.concatenate(resid)
    sel = r[(r >= -0.2) & (r < 0)]
    sigma = float(np.median(-sel) / 0.6745) if sel.size > 0 else 0.0
    tau = min(max(noiseFactor * sigma, minContrast), maxContrast)
    stats.update({'airSigma': sigma, 'viewOffsetMin': float(ck.min()), 'viewOffsetCount': int(np.sum(ck < -0.01))})
    return float(tau), stats, None


# ---------------------------------------------------------------------------------------------------------------------
# public API
# ---------------------------------------------------------------------------------------------------------------------
# ---------------------------------------------------------------------------------------------------------------------
# mask cache: signature, save and load
# ---------------------------------------------------------------------------------------------------------------------
# Raise the version whenever the algorithm of autoMaskCT or autoMaskAttenuation changes: a cache file of another version is
# refused. autoMaskCT has its own version (2: the flat value of raw data without options.flat is the maximum of the carving views
# instead of the maximum of all the data; 3: the z range of the bounding box of a transaxial mask is that of the 3D mask).
_MASK_VERSION = 1
_MASK_VERSION_CT = 3

# Scalar geometry and data-layout options that decide the mask (each is part of the signature if the attribute exists).
_SIG_SCALARS = (
    'CT', 'SPECT', 'PET', 'listmode', 'use_raw_data', 'usingLinearizedData', 'flat', 'binning', 'sampling', 'sampling_raw',
    'nRowsD', 'nColsD', 'nProjections', 'dPitch', 'dPitchX', 'dPitchY', 'sourceToDetector', 'sourceToCRot', 'useHelical',
    'helicalRadius', 'pitch', 'flip_image', 'offangle', 'offsetCorrection', 'nBed', 'nLayers', 'dL', 'projector_type',
    'n_rays_transaxial', 'n_rays_axial', 'tube_width_xy', 'tube_width_z', 'machine_name',
    'Ndist', 'Nang', 'NSinos', 'TotSinos', 'span', 'ring_difference', 'rings', 'det_per_ring', 'det_w_pseudo',
    'blocks_per_ring', 'cryst_per_block', 'cryst_per_block_axial', 'linear_multip', 'transaxial_multip', 'diameter', 'cr_p',
    'cr_pz', 'TOF_bins', 'TOF_bins_used', 'TOF_width',
    'nHeads', 'colL', 'colR', 'colD', 'iR', 'colFxy', 'colFz', 'dSeptal', 'flipImageX', 'flipImageY', 'flipImageZ',
    'ellipsePower', 'ellipseRadiusX', 'ellipseRadiusY', 'ellipseRadiusZ', 'ellipseCenterX', 'ellipseCenterY', 'ellipseCenterZ',
    'rotateAttImage', 'flipAttImageXY', 'flipAttImageZ', 'attIncm', 'CT_attenuation',
    'Nx', 'Ny', 'Nz', 'FOVa_x', 'FOVa_y', 'axial_fov', 'oOffsetX', 'oOffsetY', 'oOffsetZ')
# Geometry arrays (every numeric array of this name with 2 to 4e6 elements is part of the signature, as is every other numeric
# array with a dimension equal to nProjections).
_SIG_ARRAYS = (
    'angles', 'x', 'y', 'z', 'uV', 'pitchRoll', 'radiusPerProj', 'swivelAngles', 'detOffsetRow', 'detOffsetCol', 'sourceOffsetRow',
    'sourceOffsetCol', 'bedOffset', 'ringGaps', 'transaxialGaps', 'pseudot', 'segment_table', 'DetectorVector')
# Measurement and correction data: never hashed as geometry arrays (SinM, a user maskFP and the attenuation map have their own entries)
_SIG_DATA = ('SinM', 'SinDelayed', 'ScatterC', 'normalization', 'corrVector', 'vaimennus', 'x0', 'maskFP', 'maskBP', 'maskPrior',
             'trIndex', 'axIndex', 'TOFIndices')


def _sigValue(v):
    """JSON-safe value of a signature entry: number, bool, string or (short arrays) list of those."""
    if v is None:
        return 'None'
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        f = float(v)
        return f if np.isfinite(f) else repr(f)
    if isinstance(v, str):
        return v
    if isinstance(v, (list, tuple, np.ndarray)):
        a = np.asarray(v)
        if a.dtype.kind in 'biuf':
            if a.size <= 16:
                return [_sigValue(x) for x in a.ravel(order='F')]
            return _arrayDigest(a)
    return str(v)


def _arrayDigest(a):
    """'shape|dtype|blake2b digest' of all the elements of an array (in Fortran order)."""
    import hashlib
    a = np.asarray(a)
    h = hashlib.blake2b(digest_size=16)
    flat = a.ravel(order='F')
    if flat.size:
        h.update(np.ascontiguousarray(flat).view(np.uint8).ravel())
    return '%s|%s|%s' % (str(tuple(a.shape)), str(a.dtype), h.hexdigest())


def _sampleDigest(a, maxElements=2 ** 24):
    """Like _arrayDigest, but of a regular strided sample (in Fortran order) of at most maxElements elements."""
    import hashlib
    a = np.asarray(a)
    n = a.size
    stride = max(1, -(-n // maxElements))
    if stride == 1:
        return _arrayDigest(a) + '|stride1'
    if a.flags.f_contiguous or a.ndim == 1:
        samp = a.ravel(order='F')[::stride]
    else:
        idx = np.arange(0, n, stride)
        samp = a[np.unravel_index(idx, a.shape, order='F')]
    h = hashlib.blake2b(digest_size=16)
    h.update(np.ascontiguousarray(samp).view(np.uint8).ravel())
    return '%s|%s|%s|stride%d' % (str(tuple(a.shape)), str(a.dtype), h.hexdigest(), stride)


def _maskSignature(options, kind, params, extra=None):
    """
    Signature of a mask calculation: a flat dict (name -> number, string or short hex digest) of everything that decides the
    mask: the version of the algorithm (_MASK_VERSION, _MASK_VERSION_CT for autoMaskCT), the function name (kind), every keyword argument of the call (params),
    the volume grid, the scalar geometry and data-layout options (_SIG_SCALARS, if present; subsets and subsetType also for
    autoMaskAttenuation), the digest of the geometry arrays (_SIG_ARRAYS and every other numeric array with a dimension equal to
    nProjections), and the data: a digest of a regular strided sample of at most 2**24 elements of SinM, for autoMaskCT the full
    digest of a user maskFP, for autoMaskAttenuation the full digest of options.vaimennus and the file name, size and modification
    time of the attenuation file options (attenuation_datafile, fpathCT). Reconstruction settings (algorithm and prior flags,
    iterations, regularisation and step parameters, device and backend options, verbosity, x0, output options) are not part of it.
    A single changed element of SinM outside the strided sample is not detected.
    """
    import os
    sig = {'version': int(_MASK_VERSION_CT if kind == 'autoMaskCT' else _MASK_VERSION), 'kind': str(kind)}
    for k in sorted(params):
        sig['arg.' + k] = _sigValue(params[k])
    names = list(_SIG_SCALARS)
    if kind == 'autoMaskAttenuation':
        names += ['subsets', 'subsetType']
    for name in names:
        if hasattr(options, name):
            sig['opt.' + name] = _sigValue(getattr(options, name))
    try:
        nP = int(round(_scalar(getattr(options, 'nProjections', 0), 0)))
    except Exception:
        nP = 0
    arrNames = set(_SIG_ARRAYS)
    for name, v in vars(options).items():
        if isinstance(v, np.ndarray) and v.dtype.kind in 'biuf' and nP > 1 and nP in v.shape:
            arrNames.add(name)
    for name in sorted(arrNames):
        if name in _SIG_DATA:
            continue
        v = getattr(options, name, None)
        if isinstance(v, np.ndarray) and v.dtype.kind in 'biuf' and 2 <= v.size <= 4e6:
            sig['geom.' + name] = _arrayDigest(v)
    sm = getattr(options, 'SinM', None)
    if isinstance(sm, (list, tuple)):
        for i, frame in enumerate(sm):
            sig['data.SinM.%d' % i] = _sampleDigest(frame)
    elif sm is not None:
        sig['data.SinM'] = _sampleDigest(np.asarray(sm))
    if kind == 'autoMaskCT':
        sig['opt.CT'] = True       # autoMaskCT treats the data as CT whatever the flag of the caller
        um = getattr(options, 'maskFP', None)
        if um is not None and np.size(um) > 1:
            sig['data.maskFP'] = _arrayDigest(np.asarray(um))
    else:
        va = getattr(options, 'vaimennus', None)
        if isinstance(va, np.ndarray) and va.size > 1:
            sig['data.vaimennus'] = _arrayDigest(va)
        for name in ('attenuation_datafile', 'fpathCT'):
            p = getattr(options, name, '') or ''
            sig['file.' + name] = str(p)
            if p and os.path.exists(p):
                st = os.stat(p)
                sig['file.' + name + '.size'] = int(st.st_size)
                sig['file.' + name + '.mtime'] = float(st.st_mtime)
    if extra:
        for k, v in extra.items():
            sig[k] = _sigValue(v)
    import json
    return json.loads(json.dumps(sig))          # exactly what a cache file stores (JSON round trip)


def _jsonable(v):
    if isinstance(v, dict):
        return {str(k): _jsonable(x) for k, x in v.items()}
    if isinstance(v, (list, tuple)):
        return [_jsonable(x) for x in v]
    if isinstance(v, np.ndarray):
        return _jsonable(v.tolist())
    if isinstance(v, (bool, np.bool_)):
        return bool(v)
    if isinstance(v, (int, np.integer)):
        return int(v)
    if isinstance(v, (float, np.floating)):
        f = float(v)
        return f if np.isfinite(f) else repr(f)
    if v is None or isinstance(v, str):
        return v
    return str(v)


def saveAutoMask(filename, result):
    """
    Saves the result of autoMaskCT or autoMaskAttenuation to one .npz file: the masks bit-packed (np.packbits of the Fortran-order
    raveled array, 8 times smaller), their shapes, bbox, info as JSON (including the signature) and, if the result has one, the
    'attenuation' map. The file is written to a temporary file in the same folder and renamed (os.replace).
    """
    import json
    import os
    arrays = {}
    for name in ('maskBP', 'maskFP'):
        m = result.get(name, None)
        if m is not None:
            m = np.asarray(m)
            arrays[name + '_bits'] = np.packbits(m.ravel(order='F') != 0)
            arrays[name + '_shape'] = np.asarray(m.shape, dtype=np.int64)
    arrays['bbox'] = np.asarray(result['bbox'], dtype=np.int64)
    arrays['info_json'] = np.frombuffer(json.dumps(_jsonable(result['info'])).encode('utf-8'), dtype=np.uint8)
    if result.get('attenuation', None) is not None:
        arrays['attenuation'] = np.asfortranarray(result['attenuation'], dtype=np.float32)
    tmp = '%s.tmp%d' % (filename, os.getpid())
    try:
        with open(tmp, 'wb') as fh:
            np.savez(fh, **arrays)
        os.replace(tmp, filename)
    finally:
        if os.path.exists(tmp):
            try:
                os.remove(tmp)
            except OSError:
                pass


def loadAutoMask(filename):
    """Loads a file written by saveAutoMask: a result dict (uint8 masks in Fortran order, bbox tuple, info, attenuation if saved)."""
    import json
    res = {}
    with open(filename, 'rb') as fh, np.load(fh, allow_pickle=False) as z:
        for name in ('maskBP', 'maskFP'):
            if name + '_bits' in z.files:
                shape = tuple(int(s) for s in z[name + '_shape'])
                n = int(np.prod(shape))
                res[name] = np.unpackbits(z[name + '_bits'], count=n).reshape(shape, order='F')
            else:
                res[name] = None
        res['bbox'] = tuple(int(b) for b in z['bbox'])
        info = json.loads(bytes(z['info_json'].tobytes()).decode('utf-8'))
        if 'attenuation' in z.files:
            res['attenuation'] = np.asfortranarray(z['attenuation'])
    for key in ('coarseDims', 'detDilation', 'airRange'):
        if isinstance(info.get(key, None), list):
            info[key] = tuple(info[key])
    res['info'] = info
    return res


def _cacheCompare(saved, current):
    """Names of the signature entries that differ between two signatures."""
    keys = sorted(set(saved) | set(current))
    return [k for k in keys if saved.get(k, '<missing>') != current.get(k, '<missing>')]


def _cacheLoad(cacheFile, sig, name):
    """Result loaded from cacheFile if it exists, can be read and carries the signature sig; None otherwise (with warnings)."""
    import os
    if not os.path.exists(cacheFile):
        return None
    t = time.time()
    try:
        res = loadAutoMask(cacheFile)
        saved = res['info'].get('signature', None)
        if not isinstance(saved, dict):
            raise ValueError('the file has no signature')
    except Exception as e:
        warnings.warn('%s: the cache file %s cannot be read (%s); computing the mask and overwriting the file.' % (name, cacheFile, e))
        return None
    diff = _cacheCompare(saved, sig)
    if diff:
        warnings.warn('%s: the cache file %s does not match the current data and options (differing entries: %s%s); computing the '
                      'mask and overwriting the file.' % (name, cacheFile, ', '.join(diff[:10]), ', ...' if len(diff) > 10 else ''))
        return None
    info = res['info']
    tm = dict(info.get('timings', {}))
    tm['load'] = time.time() - t
    info['timings'] = tm
    info['fromCache'] = True
    info['cacheFile'] = cacheFile
    return res


def _cacheStore(res, cacheFile, name):
    """Saves a freshly computed result to cacheFile (a failure only warns) and returns it."""
    if cacheFile:
        t = time.time()
        try:
            saveAutoMask(cacheFile, res)
        except Exception as e:
            warnings.warn('%s: the mask could not be saved to %s (%s).' % (name, cacheFile, e))
        res['info']['timings']['save'] = time.time() - t
    return res


def autoMaskCT(options, threshold=None, coarseN=128, tolerance=0.02, detMargin=2, smoothSize=5, voxelMargin=0,
               mask3D=None, computeMaskFP=True, backend=None, maxViewsPerSubset=512, verbose=True,
               minContrast=0.03, maxContrast=0.03, carveAngleStep=4.0, viewStep=None, airModel='auto', airOrder=2,
               airPercentile=5.0, maxAirVariation=0.25, maxAirOffset=0.2, strongContrast=0.3, noiseFactor=5.0, cacheFile=None):
    """
    Computes an automatic CT backprojection mask (and optionally a forward-projection ray mask).

    options : projectorClass filled in by the user (geometry, SinM, ...), on which addProjector()/initProj() have NOT
        been called (the function still has to be called before them). It is left unmodified: the options of the CT example
        scripts can be passed as they are, the CT flag (options.CT) is not needed (the function always treats the data as CT
        and sets the flag only on its private copy), and options.largeDim is no error either (the coarse mask
        calculation is done on a private copy with largeDim off, and the loaders' float nRowsD/nColsD/nProjections are accepted).
        Options with options.SPECT or options.PET set raise a ValueError (use autoMaskAttenuation for PET and SPECT).
    threshold : line-integral value above which a (smoothed) detector sample is object, used as is (constant air
        semantics, no estimation, no fallback checks). None = automatic (see airModel).
    coarseN : number of voxels along the longest axis of the coarse grid used for the mask.
    tolerance : a coarse voxel is kept if and only if the backprojected air weight is at most tolerance times the
        total weight of the views that see it.
    detMargin : extra detector pixels added to the air-indicator dilation radius (and to the ray mask dilation).
    smoothSize : box size (detector pixels) of the smoothing applied before thresholding.
    voxelMargin : extra margin (full-grid voxels) around the kept region.
    mask3D : None (default) = automatic: a 3D (Nx, Ny, Nz) mask, except when options.largeDim is set, where the transaxial
        mask is returned because OMEGA rejects a 3D backprojection mask with largeDim. False gives a transaxial (Nx, Ny) mask
        that is the projection of the 3D mask along z (the ray mask is then computed from that extruded mask, so it keeps
        more rays). True forces the 3D mask; together with largeDim it is allowed but gives a warning (OMEGA rejects it).
        The bounding box ('bbox', including the z range) is also with a transaxial mask that of the 3D mask the transaxial
        mask was made from, so that cropToMask can crop axially. The resolved value is in info['mask3D'] and in the cache signature.
    computeMaskFP : also compute the ray mask (nRowsD, nColsD, nProjections).
    backend : 'cupy', 'opencl' or None (cupy if available and options.useCUDA, otherwise opencl).
    maxViewsPerSubset : maximum number of projections in one subset of the coarse projector (memory).
    minContrast, maxContrast, noiseFactor : the automatic threshold is airLevel + min(max(noiseFactor * sigma, minContrast),
        maxContrast), noiseFactor = 5 by default, where sigma is the robust (median-based) noise of the air samples. By
        default maxContrast equals minContrast, so the threshold term is 0.03 whatever the noise. Reason: on data without a
        clean air level the measured air spread is large, the noise term then raises the threshold far above the floor
        (0.09 on a real dataset) and thin real structures are classified as air; on all tested datasets with a clean air
        level the noise term is below the floor, so the cap changes nothing there. Raising maxContrast lets the noise term
        raise the threshold, which gives a tighter mask on noisy data at the risk of cutting thin, weakly attenuating
        structures.
    carveAngleStep : angular step (degrees) of the views used for the carving (backprojection) stage. The stride is
        floor(carveAngleStep / median angular step of the projections), at least 1. The ray mask always uses all views.
    viewStep : explicit stride of the carving views (overrides carveAngleStep). If neither the angles nor viewStep are
        usable the stride is nProjections // 90.
    airModel : 'constant' (one air level from the histogram), 'surface' (per-pixel polynomial air surface plus a
        per-view offset, for a non-uniform open beam) or 'auto' (constant first; surface if and only if the constant
        model falls back). A given threshold always uses the constant semantics.
    airOrder : total polynomial order of the air surface (surface model).
    airPercentile : percentile over the views that estimates the air level of each (binned) detector pixel.
    maxAirVariation : pixels whose air estimate is within this value of the lowest 1 % are the candidate air pixels.
    maxAirOffset : largest accepted air level (flat value check); also the largest accepted lowest-1 % estimate.
    strongContrast : a carving-view object sample is "strong" if and only if its smoothed value (the residual for the
        surface model) exceeds the threshold by more than strongContrast; used by the strong-ray diagnostic only.

    Flat value (raw data, i.e. options.usingLinearizedData is not set): the line integrals are -log(SinM / flat). If options.flat is
    set and positive it is used as it is. Otherwise flat is the maximum of SinM over the carving views, sampled at every 4th row and
    column (a few hot pixels elsewhere in the data cannot raise it); data that are already line integrals need no flat.

    options.maskFP : if it is set (more than one element; nRowsD x nColsD for all projections or nRowsD x nColsD x
        nProjections in natural projection order), the zero samples are taken as excluded by the user (non-irradiated
        rows, dead pixels, ...). They are left out of the smoothing, the air estimation and the carving (they never
        count as air, and no air evidence is taken within the dilation radius of them) and the returned ray mask is
        ANDed with the user's mask. Any other size is an error.

    cacheFile : name of a cache file (.npz, see saveAutoMask). If the file exists, can be read and carries the signature of the
        current data and options (_maskSignature: the version of the algorithm, every argument of this call, the volume grid, the
        scalar geometry and data-layout options, the geometry arrays, a digest of a strided sample of at most 2**24 elements of
        SinM and of a user maskFP), the saved result is returned (info['fromCache'] = True, the load time is
        info['timings']['load']). Otherwise (no file, unreadable file, or another signature: a warning names the differing entries)
        the mask is computed, saved to the file and returned (info['fromCache'] = False). Reconstruction settings (algorithm and
        prior flags, iterations, regularisation and step parameters, device and backend options, verbosity, x0, output options)
        are not part of the signature, so parameter sweeps reuse the mask. A single changed element of SinM outside the strided
        sample is not detected; delete the file to force a recompute. info['signature'] is always set.

    Returns a dict with 'maskBP', 'maskFP', 'bbox' and 'info'. info has threshold, airLevel, airSigma, airFraction,
    keptFraction, keptFraction2D, coarseDims, detDilation, subsets, viewStep, carveViews, airModel (the model that
    produced the mask), fallback (None or the reason), the surface-model statistics (airRange, airCoverage,
    viewOffsetMin, viewOffsetCount), noiseLimited (True if and only if noiseFactor * airSigma > maxContrast for the model that
    produced the mask, False with an explicit threshold; a warning is given then: the air level is not well defined), maskedFraction (share of samples excluded by the user's mask), unexplainedRayFraction
    and unexplainedRayCount (a diagnostic of the carving views: among the samples that are object before the dilation of the
    air indicator, the share whose ray does not touch the kept volume; it is sensitive to faint material and to air that the
    air model could not flatten; None if computeMaskFP is False), unexplainedStrongFraction and unexplainedStrongCount (the same
    for the strong object samples only, i.e. those more than strongContrast above the threshold: clearly attenuated rays that do
    not touch the kept volume; expected near 0, a large value means attenuating material outside the mask or outside the
    reconstructed volume) and timings (setup, detector, airModel, backprojection, forwardprojection,
    upsample (full-grid mask, bounding box and kept fractions), total, signature).
    """
    # resolve mask3D before the arguments are captured for the cache signature (the signature holds the resolved boolean)
    largeDim = bool(getattr(options, 'largeDim', False))
    if mask3D is None:
        mask3D = not largeDim
    else:
        mask3D = bool(mask3D)
        if mask3D and largeDim:
            warnings.warn('autoMaskCT: mask3D = True together with largeDim: OMEGA rejects a 3D backprojection mask with '
                          'largeDim (use a 2D (transaxial) mask, mask3D = False or None).')
    del largeDim
    _args = {k: v for k, v in locals().items() if k not in ('options', 'verbose', 'cacheFile', 'backend')}
    t0 = time.time()
    timings = {'setup': 0.0, 'detector': 0.0, 'airModel': 0.0, 'backprojection': 0.0, 'forwardprojection': 0.0,
               'upsample': 0.0, 'total': 0.0}

    # ---- 0. validation --------------------------------------------------------------------------------------------
    if getattr(options, 'SPECT', False) or getattr(options, 'PET', False):
        raise ValueError('autoMaskCT is for CT data (options.SPECT or options.PET is set); use autoMaskAttenuation for PET and SPECT.')
    # OMEGA ignores useMultiResolutionVolumes if useEFOV is off (proj.py), so it is only an error together with useEFOV
    if getattr(options, 'useEFOV', False):
        raise NotImplementedError('autoMaskCT does not support extended FOV and multi-resolution volumes (useEFOV).')
    if getattr(options, 'projectorAdded', False):
        raise ValueError('autoMaskCT must be called before addProjector()/initProj() has been called on the options.')
    if airModel not in ('auto', 'constant', 'surface'):
        raise ValueError("airModel must be 'auto', 'constant' or 'surface'.")
    SinM = options.SinM
    if isinstance(SinM, (list, tuple)):
        raise NotImplementedError('autoMaskCT does not support dynamic (list) measurement data.')
    nR = int(options.nRowsD)
    nC = int(options.nColsD)
    nP = int(options.nProjections)
    SinM = np.asarray(SinM)
    if SinM.size != nR * nC * nP:
        raise ValueError('options.SinM has %d elements, but nRowsD * nColsD * nProjections = %d.' % (SinM.size, nR * nC * nP))
    if SinM.shape != (nR, nC, nP):
        SinM = SinM.reshape((nR, nC, nP), order='F')   # a view for F-ordered/1-D data, never written to
    N = (_dim(options.Nx), _dim(options.Ny), _dim(options.Nz))
    if backend is None:
        backend = 'opencl'
        if getattr(options, 'useCUDA', False):
            try:
                import cupy  # noqa: F401
                backend = 'cupy'
            except Exception:
                backend = 'opencl'
    if backend not in ('cupy', 'opencl'):
        raise ValueError("backend must be 'cupy', 'opencl' or None.")

    FOVx = _scalar(options.FOVa_x)
    FOVy = _scalar(options.FOVa_y)
    FOVz = _scalar(options.axial_fov)

    info = {'threshold': None, 'airLevel': None, 'airSigma': None, 'airFraction': None, 'keptFraction': None,
            'keptFraction2D': None, 'coarseDims': None, 'detDilation': None, 'subsets': None, 'viewStep': None,
            'carveViews': None, 'airModel': None, 'airRange': None, 'airCoverage': None, 'viewOffsetMin': None,
            'viewOffsetCount': None, 'placeholder': None, 'maskedFraction': 0.0, 'unexplainedRayFraction': None,
            'unexplainedRayCount': None, 'unexplainedStrongFraction': None, 'unexplainedStrongCount': None,
            'noiseLimited': False, 'fallback': None, 'mask3D': mask3D, 'timings': timings}

    # user's ray mask: the zero samples are excluded from the analysis
    valid2D = None
    valid3D = None
    um = getattr(options, 'maskFP', None)
    if um is not None and np.size(um) > 1:
        um = np.asarray(um)
        if um.size == nR * nC:
            valid2D = um.reshape((nR, nC), order='F') != 0
            info['maskedFraction'] = float(1.0 - valid2D.mean())
        elif um.size == nR * nC * nP:
            valid3D = um.reshape((nR, nC, nP), order='F') != 0
            info['maskedFraction'] = float(1.0 - valid3D.mean())
        else:
            raise ValueError('options.maskFP must have nRowsD x nColsD (%d x %d) or nRowsD x nColsD x nProjections (%d x %d x %d) '
                             'elements, it has %d.' % (nR, nC, nR, nC, nP, um.size))
    hasMask = valid2D is not None or valid3D is not None

    # ---- signature of the data and options, mask cache -----------------------------------------------------------------
    tSig = time.time()
    sig = _maskSignature(options, 'autoMaskCT', _args)
    timings['signature'] = time.time() - tSig
    info['signature'] = sig
    info['fromCache'] = False
    info['cacheFile'] = cacheFile
    if cacheFile:
        cached = _cacheLoad(cacheFile, sig, 'autoMaskCT')
        if cached is not None:
            cached['info']['timings']['signature'] = timings['signature']
            cached['info']['mask3D'] = mask3D
            return cached

    def _log(msg):
        if verbose:
            print('autoMaskCT: ' + msg)

    # ---- 4a. coarse grid and detector dilation radius -------------------------------------------------------------
    f = max(1.0, max(N) / float(coarseN))
    Nc = tuple(max(8, int(np.floor(n / f + 0.5))) for n in N)
    dc = (FOVx / Nc[0], FOVy / Nc[1], FOVz / Nc[2])
    hc = 0.5 * float(np.sqrt(dc[0] ** 2 + dc[1] ** 2 + dc[2] ** 2))
    SDD = _scalar(getattr(options, 'sourceToDetector', None), 0.0)
    SOD = _scalar(getattr(options, 'sourceToCRot', None), 0.0)
    if SDD > 0 and SOD > 0:
        Rf = 0.5 * float(np.sqrt(FOVx ** 2 + FOVy ** 2)) + float(np.sqrt(_scalar(getattr(options, 'oOffsetX', 0.0)) ** 2 +
                                                                       _scalar(getattr(options, 'oOffsetY', 0.0)) ** 2))
        M = SDD / max(SOD - Rf, 0.25 * SOD)
    else:
        M = 1.0
    pitchDefault = _scalar(getattr(options, 'dPitch', 0.0), 0.0)
    dPX = _scalar(getattr(options, 'dPitchX', 0.0), 0.0)
    dPY = _scalar(getattr(options, 'dPitchY', 0.0), 0.0)
    dPX = dPX if dPX > 0 else pitchDefault
    dPY = dPY if dPY > 0 else pitchDefault
    if dPX <= 0 or dPY <= 0:
        raise ValueError('autoMaskCT needs the detector pixel size (dPitchX/dPitchY or dPitch).')
    rx = min(nR, int(np.ceil(hc * M / dPX)) + 1 + int(detMargin))
    ry = min(nC, int(np.ceil(hc * M / dPY)) + 1 + int(detMargin))
    info['coarseDims'] = Nc
    info['detDilation'] = (rx, ry)

    # ---- subsets of the coarse projector, view subsampling of the carving stage -----------------------------------
    stride = _carveStride(options, nP, viewStep, carveAngleStep)
    m = max(1, int(np.ceil(nP / float(stride * maxViewsPerSubset))))
    nSub = stride * m
    info['subsets'] = nSub
    info['viewStep'] = stride

    # ---- 5a. private copy and addProjector() first (placeholder SinM), to know the subset view order --------------
    tS = time.time()
    # An empty SinM is accepted by addProjector(), but initProj() then treats the projector as having no measurement data and
    # the backprojection returns an unusable result (verified: empty mask). A zero-memory broadcast array of the full shape works,
    # but initProj() (parseInputs) would reorder it by the subset index and copy it to a Fortran-ordered float32 array: a copy of
    # the full measurement data (14.6 GB for 1425 x 1425 x 1801) that takes seconds. loadTOF = False on the private copy skips the
    # cast, and the uint8 type makes the reorder 4 times smaller; the copy never reaches the device.
    work = _privateCopy(options, np.broadcast_to(np.uint8(0), (nR, nC, nP)))
    # the SkyScan loader leaves nRowsD/nColsD as floats: integers on the private copy (the caller's options are not touched)
    for _name in ('nRowsD', 'nColsD', 'nProjections'):
        if hasattr(work, _name):
            setattr(work, _name, int(nR if _name == 'nRowsD' else nC if _name == 'nColsD' else nP))
    _configureCopy(work, Nc, nSub, backend)
    work.loadTOF = False
    work.addProjector()
    info['placeholder'] = 'broadcast uint8'
    # Subset order: addProjector -> formSubsetIndices (indices.py) builds work.index (permutation of the projections,
    # subsets stored one after another); addProjector reorders the geometry (x, z, uV) with it but not SinM. initProj()
    # does run prepassPhase (projector/init.py), which reorders a non-empty SinM by the same index, but that only touches
    # the placeholder here: this module passes its own per-subset arrays (air indicator ordered by idx) to backwardProject.
    if nSub > 1:
        idx = np.asarray(work.index).ravel().astype(np.int64)
    else:
        idx = np.arange(nP, dtype=np.int64)
    if idx.size != nP or not np.array_equal(np.sort(idx), np.arange(nP)):
        raise RuntimeError('autoMaskCT: unexpected subset index (not a permutation of the projections).')
    nPs = np.asarray(work.nProjSubset)[0, :].astype(np.int64)
    if int(nPs.sum()) != nP or nPs.size != nSub:
        raise RuntimeError('autoMaskCT: unexpected subset sizes %s.' % str(nPs))
    offs = np.concatenate(([0], np.cumsum(nPs)))
    carveSubsets = list(range(0, nSub, stride))
    cv = np.concatenate([idx[offs[s]:offs[s + 1]] for s in carveSubsets])
    K = int(cv.size)
    info['carveViews'] = K
    timings['setup'] += time.time() - tS

    # ---- 1. line integrals, 2. smoothing (chunked over the carving views) ----------------------------------------
    tD = time.time()
    raw = not bool(getattr(options, 'usingLinearizedData', False))
    flatv = None
    if raw:
        fl = getattr(options, 'flat', None)
        flv = _scalar(fl, 0.0) if fl is not None else 0.0
        # no options.flat: the maximum of the carving views at every 4th row and column (the maximum of all the data is raised by
        # a single hot pixel, which made the air level implausible and the mask fall back to all ones)
        flatv = flv if flv > 0 else float(np.max(SinM[::4, ::4, cv]))
        if not np.isfinite(flatv) or flatv <= 0:
            flatv = 1.0
    sx = max(1, min(int(smoothSize), nR))
    sy = max(1, min(int(smoothSize), nC))
    chunk = max(1, int(16e6 // (nR * nC)))
    ps = np.empty((nR, nC, K), dtype=np.float32, order='F')
    tiny = np.float32(1e-30)
    nThreads = max(1, min(4, os.cpu_count() or 1))

    def _smoothChunk(c0):
        c1 = min(K, c0 + chunk)
        s = SinM[:, :, cv[c0:c1]]
        if raw:
            s32 = np.maximum(np.asarray(s, dtype=np.float32), tiny)
            pc = -np.log(s32 / np.float32(flatv))
        else:
            pc = np.array(s, dtype=np.float32, copy=True)
        pc[~np.isfinite(pc)] = 50.0
        np.maximum(pc, -0.5, out=pc)
        if hasMask:
            vc = np.broadcast_to(valid2D[:, :, None], pc.shape) if valid2D is not None else valid3D[:, :, cv[c0:c1]]
            pc[~vc] = 0.0
            num = ndi.uniform_filter(pc, size=(sx, sy, 1), mode='nearest')
            den = ndi.uniform_filter(vc.astype(np.float32), size=(sx, sy, 1), mode='nearest')
            with np.errstate(divide='ignore', invalid='ignore'):
                sm = np.where(den > 0, num / den, np.float32(np.nan)).astype(np.float32)
            sm[~vc] = np.nan
            ps[:, :, c0:c1] = sm
        else:
            ps[:, :, c0:c1] = ndi.uniform_filter(pc, size=(sx, sy, 1), mode='nearest')

    _mapChunks(_smoothChunk, range(0, K, chunk), nThreads)
    known = np.isfinite(ps) if hasMask else None
    timings['detector'] += time.time() - tD

    # ---- 3. air model and threshold -------------------------------------------------------------------------------
    tA = time.time()
    tau = None
    reason = None
    if threshold is not None:
        tau = float(threshold)
        info['airModel'] = 'constant'
    else:
        if airModel in ('auto', 'constant'):
            tau, a0, sigma, reason = _constantAir(ps, minContrast, maxContrast, float(noiseFactor))
            if tau is not None:
                info['airModel'] = 'constant'
                info['airLevel'] = a0
                info['airSigma'] = sigma
        if tau is None and airModel in ('auto', 'surface'):
            tau, stats, reason = _surfaceAir(ps, int(airOrder), float(airPercentile), float(maxAirVariation),
                                              float(maxAirOffset), minContrast, maxContrast, float(noiseFactor))
            info['airModel'] = 'surface' if tau is not None else ('surface' if airModel != 'constant' else 'constant')
            for key in ('airRange', 'airCoverage', 'viewOffsetMin', 'viewOffsetCount'):
                if key in stats:
                    info[key] = stats[key]
            if tau is not None:
                info['airLevel'] = stats['airLevel']
                info['airSigma'] = stats['airSigma']
    timings['airModel'] += time.time() - tA
    if tau is None:
        del ps
        work = None
        import gc
        gc.collect()
        return _cacheStore(_fallbackResult(options, reason, nR, nC, nP, N, mask3D, computeMaskFP, info, t0, valid2D, valid3D),
                           cacheFile, 'autoMaskCT')
    info['threshold'] = float(tau)
    if threshold is None and info['airSigma'] is not None and float(noiseFactor) * info['airSigma'] > maxContrast:
        info['noiseLimited'] = True
        warnings.warn('autoMaskCT: the air level is not well defined (large spread: little clean air, drift between projections, '
                      'scatter, or high noise; info[airSigma] = %.4f). The mask may be loose and thin structures may still be cut.'
                      % info['airSigma'])

    # ---- 4b. detector-domain air indicator (written over ps, chunk by chunk) --------------------------------------
    tD = time.time()
    objAll = np.empty((nR, nC, K), dtype=np.uint8, order='F') if computeMaskFP else None   # undilated object samples

    def _airChunk(c0):
        c1 = min(K, c0 + chunk)
        if hasMask:
            kc = known[:, :, c0:c1]
            objb = (ps[:, :, c0:c1] > np.float32(tau)) & kc
            if objAll is not None:
                # 1 = object, 2 = strong object (more than strongContrast above the threshold)
                objAll[:, :, c0:c1] = objb.astype(np.uint8) + ((ps[:, :, c0:c1] > np.float32(tau + strongContrast)) & kc)
            # unknown samples count as object in the dilation: no air evidence within the radius of excluded data
            dil = ndi.maximum_filter((objb | ~kc).astype(np.uint8), size=(2 * rx + 1, 2 * ry + 1, 1), mode='nearest')
            airb = (dil == 0) & kc
            nAir = int(np.count_nonzero(airb))
            ps[:, :, c0:c1] = airb.astype(np.float32)
        else:
            obj = (ps[:, :, c0:c1] > np.float32(tau)).astype(np.uint8)
            if objAll is not None:
                objAll[:, :, c0:c1] = obj + (ps[:, :, c0:c1] > np.float32(tau + strongContrast))
            dil = ndi.maximum_filter(obj, size=(2 * rx + 1, 2 * ry + 1, 1), mode='nearest')
            nAir = int(dil.size - np.count_nonzero(dil))
            ps[:, :, c0:c1] = 1.0 - dil.astype(np.float32)
        return nAir

    airCount = int(sum(_mapChunks(_airChunk, range(0, K, chunk), nThreads)))
    info['airFraction'] = airCount / float(int(np.count_nonzero(known)) if hasMask else nR * nC * K)
    air = ps
    timings['detector'] += time.time() - tD
    _log('model %s threshold %.4f (air level %s), air fraction %.3f, detector dilation (%d, %d), coarse grid %s, stride %d (%d of %d views)'
         % (info['airModel'], tau, info['airLevel'], info['airFraction'], rx, ry, str(Nc), stride, K, nP))

    # ---- 5b. coarse backprojection of the carving subsets with OMEGA's projector ----------------------------------
    dev = None
    try:
        tS = time.time()
        work.initProj()
        dev = _Dev(work, backend)
        timings['setup'] += time.time() - tS
        tB = time.time()
        A = np.zeros(Nc, dtype=np.float64)
        V = np.zeros(Nc, dtype=np.float64)
        pos = 0
        for s in carveSubsets:
            ns = int(nPs[s])
            ys = air[:, :, pos:pos + ns]          # a Fortran-ordered slab: _Dev.up needs no copy
            bpA = dev.down(work.backwardProject(dev.up(ys), s, 0))
            A += np.asarray(bpA, dtype=np.float64).reshape(Nc, order='F')
            del ys, bpA
            # the weight of a voxel is the number of known samples that see it (all samples without a user mask)
            wv = dev.up(known[:, :, pos:pos + ns].astype(np.float32)) if hasMask else dev.ones(nR * nC * ns)
            pos += ns
            bpV = dev.down(work.backwardProject(wv, s, 0))
            del wv
            V += np.asarray(bpV, dtype=np.float64).reshape(Nc, order='F')
            del bpV
        timings['backprojection'] = time.time() - tB
        keepC = (V > 1e-6 * V.max()) & (A <= tolerance * V)
        if voxelMargin > 0:
            keepC = ndi.binary_dilation(keepC, structure=np.ones((3, 3, 3), dtype=bool),
                                        iterations=int(np.ceil(voxelMargin / f)))
        keepForFP = keepC if mask3D else np.broadcast_to(keepC.any(axis=2)[:, :, None], Nc)

        # ---- 7. ray mask over all subsets (device-side threshold and dilation on cupy) ----------------------------
        maskFP = None
        if computeMaskFP:
            tF = time.time()
            work.SinM = np.empty(0, dtype=np.float32)
            del air, ps
            r = 1 + int(detMargin)
            fp = np.empty((nR, nC, nP), dtype=np.uint8, order='F')
            xdev = dev.up(np.ascontiguousarray(keepForFP, dtype=np.float32))
            runMax = 0.0
            if backend == 'cupy':
                import cupy as cp
                from cupyx.scipy import ndimage as cndi
            for s in range(nSub):
                ids = idx[offs[s]:offs[s + 1]]
                ns = int(nPs[s])
                out = work.forwardProject(xdev, s, 0)
                if backend == 'cupy':
                    runMax = max(runMax, float(out.max()))
                    b = (out > np.float32(1e-6 * runMax)).reshape((nR, nC, ns), order='F').astype(cp.uint8)
                    # the host block must be Fortran-ordered like fp: cp.asnumpy of the C-ordered filter output would make the
                    # assignment below a transposing copy (about 10 times slower)
                    b = cp.asfortranarray(cndi.maximum_filter(b, size=(2 * r + 1, 2 * r + 1, 1), mode='nearest'))
                    fp[:, :, ids] = b.get(order='F')
                    del b
                else:
                    ls = np.asarray(dev.down(out), dtype=np.float32)
                    runMax = max(runMax, float(ls.max()))
                    b = (ls > np.float32(1e-6 * runMax)).reshape((nR, nC, ns), order='F').astype(np.uint8)
                    bo = np.empty(b.shape, dtype=np.uint8, order='F')        # Fortran-ordered like fp (the default output is C-ordered)
                    ndi.maximum_filter(b, size=(2 * r + 1, 2 * r + 1, 1), mode='nearest', output=bo)
                    fp[:, :, ids] = bo
                    del ls, b, bo
                del out
            del xdev
            # diagnostic: object samples (before the dilation) of the carving views whose ray does not touch the kept volume
            nObj = int(np.count_nonzero(objAll))
            fpcv = fp[:, :, cv]
            nUnexpl = int(np.count_nonzero((objAll != 0) & (fpcv == 0)))
            info['unexplainedRayCount'] = nUnexpl
            info['unexplainedRayFraction'] = nUnexpl / float(nObj) if nObj > 0 else 0.0
            nStrong = int(np.count_nonzero(objAll == 2))
            nStrongUnexpl = int(np.count_nonzero((objAll == 2) & (fpcv == 0)))
            info['unexplainedStrongCount'] = nStrongUnexpl
            info['unexplainedStrongFraction'] = nStrongUnexpl / float(nStrong) if nStrong > 0 else 0.0
            del fpcv
            del objAll
            if hasMask:
                _applyUserMask(fp, valid2D, valid3D)
            maskFP = fp
            timings['forwardprojection'] = time.time() - tF
    finally:
        # free everything the coarse projector holds on the device
        work.SinM = np.empty(0, dtype=np.float32)
        _releaseProjector(work)
        del work
        dev_ = dev
        dev = None
        import gc
        gc.collect()
        if dev_ is not None:
            dev_.release()
        elif backend == 'cupy':
            try:
                import cupy as cp
                cp.get_default_memory_pool().free_all_blocks()
            except Exception:
                pass

    # ---- 6. full-grid mask by nearest-neighbour upsampling ---------------------------------------------------------
    # Everything is computed on the coarse grid: every full-grid index maps to one coarse index (ids), so the 2D union, the
    # bounding box and the kept fractions follow from the coarse mask and the number of full-grid voxels per coarse voxel
    # (exact integer counts). The full 3D grid is only built if the 3D mask is returned, and then directly as uint8 in
    # Fortran order (an advanced-indexing gather or an astype and asfortranarray of the 3.8e9 voxels takes tens of seconds).
    tU = time.time()
    ids = []
    for i in range(3):
        ii = np.floor((np.arange(N[i]) + 0.5) * Nc[i] / N[i]).astype(np.int64)
        ids.append(np.clip(ii, 0, Nc[i] - 1))
    hit = [np.unique(i) for i in ids]                                  # coarse indices that the full grid uses
    pos = [np.searchsorted(h, i) for h, i in zip(hit, ids)]            # full-grid index -> position in hit
    cnt = [np.bincount(i, minlength=Nc[k])[hit[k]].astype(np.int64) for k, i in enumerate(ids)]   # full-grid voxels per coarse voxel
    kc = keepC[np.ix_(hit[0], hit[1], hit[2])]
    kc2 = kc.any(axis=2)
    mask2D = kc2[np.ix_(pos[0], pos[1])]
    if mask3D:
        kT = np.ascontiguousarray(kc.T.astype(np.uint8))               # (z, y, x): its transpose is the Fortran-ordered result
        mask = kT.take(pos[2], axis=0).take(pos[1], axis=1).take(pos[0], axis=2).T
    else:
        mask = mask2D

    # ---- 8. bbox and info ----------------------------------------------------------------------------------------
    def _range(v):
        nz = np.flatnonzero(v)
        return (int(nz[0]), int(nz[-1]) + 1) if nz.size else (0, 0)
    anyKept = bool(kc.any())
    if mask3D:
        bx = _range(kc.any(axis=(1, 2))[pos[0]])
        by = _range(kc.any(axis=(0, 2))[pos[1]])
        bz = _range(kc.any(axis=(0, 1))[pos[2]])
    else:
        bx = _range(kc2.any(axis=1)[pos[0]])
        by = _range(kc2.any(axis=0)[pos[1]])
        # the axial range is that of the 3D mask the transaxial mask was made from (cropToMask can crop axially)
        bz = _range(kc.any(axis=(0, 1))[pos[2]])
    if not anyKept:
        warnings.warn('autoMaskCT: the mask is empty (no voxel kept).')
    n2 = int((kc2.astype(np.int64) * cnt[0][:, None] * cnt[1][None, :]).sum())
    if mask3D:
        n3 = int((kc.astype(np.int64) * cnt[0][:, None, None] * cnt[1][None, :, None] * cnt[2][None, None, :]).sum())
    else:
        n3 = n2 * int(N[2])
    info['keptFraction'] = float(n3) / float(int(N[0]) * int(N[1]) * int(N[2]))
    info['keptFraction2D'] = float(n2) / float(int(N[0]) * int(N[1]))
    maskBP = np.asfortranarray(mask if mask.dtype == np.uint8 else mask.astype(np.uint8))
    timings['upsample'] = time.time() - tU
    timings['total'] = time.time() - t0
    _log('kept fraction %.4f (3D), %.4f (2D), timings %s' % (info['keptFraction'], info['keptFraction2D'], str(timings)))
    return _cacheStore({'maskBP': maskBP, 'maskFP': maskFP,
                        'bbox': (bx[0], bx[1], by[0], by[1], bz[0], bz[1]), 'info': info}, cacheFile, 'autoMaskCT')


# ---------------------------------------------------------------------------------------------------------------------
# attenuation-based mask for emission tomography (PET, SPECT)
# ---------------------------------------------------------------------------------------------------------------------
def _hasAttenuationImage(options):
    """
    True if options carries an image-based attenuation map that OMEGA can use: options.vaimennus with the size of the
    reconstructed image (or any non-empty vaimennus with CT_attenuation), or no vaimennus but a file option that loadCorrections
    reads (attenuation_datafile, or fpathCT for SPECT).
    """
    n = _dim(options.Nx) * _dim(options.Ny) * _dim(options.Nz)
    va = getattr(options, 'vaimennus', None)
    if isinstance(va, (list, tuple)):
        raise NotImplementedError('autoMaskAttenuation does not support a dynamic (list) attenuation map.')
    if va is not None and np.size(va) > 1:
        return bool(getattr(options, 'CT_attenuation', True)) or np.size(va) == n
    if len(getattr(options, 'attenuation_datafile', '') or '') > 0:
        return True
    if getattr(options, 'SPECT', False) and len(getattr(options, 'fpathCT', '') or '') > 0:
        return True
    return False


def _emissionPlaceholder(options):
    """Zero-memory placeholder with the shape of the (non-TOF) measurement data of options.SinM."""
    sm = options.SinM
    if isinstance(sm, (list, tuple)):
        sm = sm[0]
    shape = tuple(np.shape(sm))
    tof = max(1, _dim(getattr(options, 'TOF_bins', 1)))
    if tof > 1 and not getattr(options, 'SPECT', False):
        if len(shape) == 4 and shape[3] == tof:
            shape = shape[:3]
        elif len(shape) == 1 and shape[0] % tof == 0:
            shape = (shape[0] // tof,)
    return np.broadcast_to(np.float32(0), shape)


def _configureEmissionCopy(work, backend):
    """Switches off everything of the private copy that the plain geometric projector does not need (see autoMaskAttenuation)."""
    work.subsets = 1
    work.Nt = 1
    work.Niter = 1
    work.verbose = 0
    work.filteringIterations = 0
    work.saveNIter = np.empty(0, dtype=np.uint32)
    for name in _OFF_FLAGS:
        if hasattr(work, name):
            setattr(work, name, False)
    work.OSL_COSEM = 0
    # nChunks > 1 without largeDim divides the forward projection of projector types 1, 4 and 5 into z-slabs: not wanted on the copy
    work.nChunks = 1
    for name in ('precondTypeImage', 'precondTypeMeas'):
        if hasattr(work, name):
            arr = np.array(getattr(work, name), copy=True)
            arr[...] = False
            setattr(work, name, arr)
    work.maskBP = np.empty(0, dtype=np.uint8)
    work.maskFP = np.empty(0, dtype=np.uint8)
    work.x0 = np.empty(0, dtype=np.float32)
    work.TOF_bins = 1
    work.TOF_bins_used = 1
    work.useAF = False
    work.useCPU = False
    work.useMetal = False
    work.useTorch = False
    if backend == 'cupy':
        work.useCUDA = True
        work.useCuPy = True
    else:
        work.useCUDA = False
        work.useCuPy = False
    return work


def _isRotationProjector(options):
    """True for the rotation-based SPECT projector: projector_type 6, or a two-digit type with either digit 6."""
    pt = int(_scalar(getattr(options, 'projector_type', 1), 1))
    return pt == 6 or (10 <= pt <= 99 and 6 in (pt // 10, pt % 10))


def _maskFPSupport(options):
    """Returns (supported, note, twoDimensionalOnly) for the layouts OMEGA accepts for options.maskFP (projector/proj.py)."""
    if getattr(options, 'listmode', 0) or getattr(options, 'useIndexBasedReconstruction', False):
        return False, ('list-mode and index-based data have no sinogram or projection layout: options.maskFP is only checked '
                       'against Nang*Ndist(*NSinos) for sinograms and nRowsD*nColsD(*nProjections) for SPECT (proj.py:1441-1453)'), False
    if not getattr(options, 'SPECT', False) and getattr(options, 'use_raw_data', 0):
        return False, 'raw detector-pair PET data (use_raw_data) has no sinogram layout for options.maskFP (proj.py:1441)', False
    if _isRotationProjector(options):
        return False, ('the measurement mask is not computed for the rotation-based SPECT projector (projector_type 6): its forward projection cannot be run through the operator interface used by the mask calculation'), False
    if int(getattr(options, 'subsetType', 1)) in (3, 6, 7):
        return False, 'options.maskFP is only available with subset types 1, 2, 4, 5 and >= 8 (proj.py:2577), subsetType is %d' % int(options.subsetType), False
    if bool(getattr(options, 'useCPU', False)) or int(getattr(options, 'implementation', 0)) == 4:
        return True, 'CPU implementation: only a 2D forward projection mask (the union over all projections) is accepted (proj.py, handling of options.maskFP in addProjector)', True
    if (not getattr(options, 'SPECT', False) and int(getattr(options, 'subsets', 1)) > 1
            and int(getattr(options, 'subsetType', 1)) in (1, 2, 4, 5)):
        # The shared C++ host (cpp/ProjectorClass.h:5692-5696, CUDA; the OpenCL buffers at 5670-5672) creates one 3D mask texture per subset
        # with depth length[kk], the number of measurements of the subset, and reads it from maskFP[pituus[kk] * vecSize], which is the
        # number of sinograms only for subset types >= 8. The kernels index a 3D mask with the global sinogram index for these subset types,
        # but init.py (1494-1515 CUDA/CuPy, 1704 OpenCL) uploads a 3D mask as one texture per subset cut at the cumulative nProjSubset, which is
        # right only for subset types >= 8. Verified again on master 584eac8e (2026-12-15, CUDA): with 8 subsets of subset type 1, 2, 4 and
        # 5 a 3D maskFP fails in the CuPy operators ("cudaErrorInvalidValue: invalid argument") and in the MATLAB/C++ host
        # ("GPUassert ... ProjectorClass.h, line 5696"), while a 2D mask gives exactly y * mask in all four.
        return True, ('3D PET forward projection masks fail with subset types 1, 2, 4, 5 and more than one subset (init.py:1494-1515 and '
                      'ProjectorClass.h:5692-5696 cut the mask per subset as for subsetType >= 8): the union over all sinograms is returned'), True
    return True, '', False


def autoMaskAttenuation(options, relThreshold=0.15, muThreshold=None, margin=None, fillHoles=True, computeMaskFP=True,
                        verbose=True, cacheFile=None, mask3D=None):
    """
    Backprojection mask (maskBP) and measurement mask (maskFP) of PET or SPECT data from the attenuation image.

    options : projectorClass of PET or SPECT data with an image-based attenuation map (options.vaimennus of the size of the
        image, or a file option that loadCorrections reads), on which addProjector()/initProj() have NOT been called. It is left
        unmodified; options.attenuation_correction need not be True. For SPECT data options.SPECT must be True (as for CT data
        options.CT in autoMaskCT): reconstructions_mainSPECT sets it only when it runs, i.e. after this function.
    relThreshold : a voxel is body if its attenuation exceeds relThreshold * muReference, where muReference is the median of
        the map values above 2 % of the 99.9th percentile of the map (soft tissue or water).
    muThreshold : absolute threshold (in the units of the processed map, 1/mm), overrides relThreshold.
    margin : width (mm) of the zone around the body that is also reconstructed. Default (None), scaled with the resolution: PET
        3 * options.cr_p (transaxial crystal pitch, mm), SPECT 4 * max(dPitchX, dPitchY) (detector pixel size, mm); if the attribute
        is missing or not positive, 10 mm (PET) or 20 mm (SPECT). The value used is info['margin'].
    fillHoles : fill the enclosed holes of each axial slice (lungs, gas) before the margin is applied.
    mask3D : None (default) = automatic: a 3D (Nx, Ny, Nz) mask, except when options.largeDim is set, where the transaxial (Nx, Ny)
        mask (the union of the 3D mask over z) is returned because OMEGA rejects a 3D backprojection mask with largeDim (proj.py,
        OMEGA_error_check.m). False gives the transaxial mask, True the 3D mask; True together with largeDim is allowed but gives
        a warning (OMEGA rejects it). The bounding box ('bbox', including the z range) is always that of the 3D mask, so that
        cropToMask crops axially also with a transaxial maskBP. The measurement mask is computed from the volume that the
        returned maskBP reconstructs (a transaxial maskBP is extruded over all z). The resolved value is in info['mask3D'] and,
        as a boolean, in the cache signature. largeDim itself is no error: it is switched off on the private copies.
    computeMaskFP : also forward-project the mask with OMEGA's own projector (same projector type and geometry, one subset, no
        corrections, no PSF, TOF off: for TOF data a measurement is kept if any TOF bin can be non-zero) and return the
        measurements it touches, dilated by one sample in the two detector dimensions. The layout is the one options.maskFP
        expects: PET sinograms (Ndist, Nang, NSinos), SPECT (nRowsD, nColsD, nProjections), Fortran order, uint8. It is None, with
        the reason in info['maskFPNote'], for list-mode/index-based and raw PET data and for subset types 3, 6 and 7. With the
        CPU implementation (useCPU), and for PET sinograms with more than one subset of type 1, 2, 4 or 5, only a 2D mask (the union
        over all projections) can be used (see info['maskFPNote']) and is returned.
        A mask the user has set in options.maskFP is not used.
    verbose : print progress.
    cacheFile : name of a cache file (.npz, see saveAutoMask). If the file exists, can be read and carries the signature of the
        current data and options (_maskSignature: the version of the algorithm, every argument of this call (margin as resolved),
        the volume grid, the scalar geometry and data-layout options including subsets and subsetType, the geometry arrays, the
        full digest of options.vaimennus, the attenuation file options with their size and modification time, a digest of a
        strided sample of at most 2**24 elements of SinM and the maskFP layout that the options allow), the saved result including the
        attenuation map is returned (info['fromCache'] = True, the load time is info['timings']['load']). Otherwise (no file,
        unreadable file, or another signature: a warning names the differing entries) the mask is computed, saved and returned
        (info['fromCache'] = False). Reconstruction settings are not part of the signature. A single changed element of SinM
        outside the strided sample is not detected; delete the file to force a recompute. info['signature'] is always set.

    Projector type 6 (rotation-based SPECT projector; a two-digit type with a digit 6 counts as well): no measurement mask is computed
    (maskFP is None, see info['maskFPNote']). maskBP gives no speed-up with it (about 0.10 s per iteration with and without it on one
    dataset; the voxels outside the mask come out at a constant 1e-5 in OSEM) and cropToMask raises an error.

    The attenuation map is processed by OMEGA itself (loadCorrections on a private copy: file loading, resize, rotateAttImage,
    flipAttImageXY/Z, attIncm), i.e. the mask is built from the map in the orientation the projector uses.

    Returns a dict with 'maskBP' (uint8, Fortran order, (Nx, Ny, Nz), or (Nx, Ny) if mask3D is False), 'maskFP', 'bbox' (half-open index ranges
    x0, x1, y0, y1, z0, z1) and 'info': muReference, threshold, margin (mm), keptFraction (of the returned maskBP), keptFraction3D and
    keptFraction2D (the 3D mask and its transaxial union), mask3D, keptFractionFP, emptySlices (number of
    axial slices without a voxel above the threshold), outsideCountFraction (share of the counts of options.SinM in measurements
    excluded by maskFP, None if it cannot be computed; with SPECT flipImageZ the flip of SinM that addProjector applies is accounted for), maskFPNote, timings. It also returns 'attenuation', the processed attenuation
    map (float32, Fortran order, (Nx, Ny, Nz), 1/mm, in the orientation the projector uses; see cropToMask).
    """
    # resolve mask3D before the arguments are captured for the cache signature (the signature holds the resolved boolean)
    largeDim = bool(getattr(options, 'largeDim', False))
    if mask3D is None:
        mask3D = not largeDim
    else:
        mask3D = bool(mask3D)
        if mask3D and largeDim:
            warnings.warn('autoMaskAttenuation: mask3D = True together with largeDim: OMEGA rejects a 3D backprojection mask with '
                          'largeDim (use a 2D (transaxial) mask, mask3D = False or None).')
    del largeDim
    _args = {k: v for k, v in locals().items() if k not in ('options', 'verbose', 'cacheFile')}
    t0 = time.time()
    timings = {'attenuationMap': 0.0, 'mask': 0.0, 'forwardprojection': 0.0, 'total': 0.0}
    info = {'muReference': None, 'threshold': None, 'margin': None, 'keptFraction': None, 'keptFractionFP': None,
            'emptySlices': None, 'outsideCountFraction': None, 'maskFPNote': '', 'mask3D': mask3D, 'timings': timings}

    def _log(msg):
        if verbose:
            print('autoMaskAttenuation: ' + msg)

    # ---- 0. validation --------------------------------------------------------------------------------------------
    if getattr(options, 'CT', False):
        raise ValueError('autoMaskAttenuation is for PET and SPECT data; use autoMaskCT for CT data.')
    # OMEGA ignores useMultiResolutionVolumes if useEFOV is off (proj.py), so it is only an error together with useEFOV
    if getattr(options, 'useEFOV', False):
        raise NotImplementedError('autoMaskAttenuation does not support extended FOV and multi-resolution volumes (useEFOV).')
    if getattr(options, 'projectorAdded', False):
        raise ValueError('autoMaskAttenuation must be called before addProjector()/initProj() has been called on the options.')
    if not _hasAttenuationImage(options):
        raise ValueError('autoMaskAttenuation needs an image-based attenuation map: set options.vaimennus to an image of the '
                         'size of the reconstructed image (Nx x Ny x Nz) or give OMEGA a file to load it from '
                         '(options.attenuation_datafile, or options.fpathCT for SPECT).')
    isSPECT = bool(getattr(options, 'SPECT', False))
    if not isSPECT and np.size(getattr(options, 'radiusPerProj', ())) > 0:
        warnings.warn('autoMaskAttenuation: options.radiusPerProj is set but options.SPECT is not True; for SPECT data set '
                      'options.SPECT = True before the call (reconstructions_mainSPECT sets it only when it runs).')
    N =(_dim(options.Nx), _dim(options.Ny), _dim(options.Nz))
    if margin is None:
        if isSPECT:
            pix = max(_scalar(getattr(options, 'dPitchX', 0.0), 0.0), _scalar(getattr(options, 'dPitchY', 0.0), 0.0))
            margin = 4.0 * pix if pix > 0 else 20.0
        else:
            cr = _scalar(getattr(options, 'cr_p', 0.0), 0.0)
            margin = 3.0 * cr if cr > 0 else 10.0
    margin = float(margin)
    _args['margin'] = margin
    if margin < 0 or relThreshold < 0:
        raise ValueError('margin and relThreshold must not be negative.')
    backend = 'opencl'
    if getattr(options, 'useCUDA', False):
        try:
            import cupy  # noqa: F401
            backend = 'cupy'
        except Exception:
            backend = 'opencl'
    d = (_scalar(options.FOVa_x) / N[0], _scalar(options.FOVa_y) / N[1], _scalar(options.axial_fov) / N[2])

    # ---- signature of the data and options, mask cache -----------------------------------------------------------------
    tSig = time.time()
    okFP, _noteFP, twoDFP = _maskFPSupport(options)
    sig = _maskSignature(options, 'autoMaskAttenuation', _args, {'derived.maskFPLayout': '%s,%s' % (okFP, twoDFP)})
    timings['signature'] = time.time() - tSig
    info['signature'] = sig
    info['fromCache'] = False
    info['cacheFile'] = cacheFile
    if cacheFile:
        cached = _cacheLoad(cacheFile, sig, 'autoMaskAttenuation')
        if cached is not None:
            cached['info']['timings']['signature'] = timings['signature']
            cached['info']['mask3D'] = mask3D
            return cached

    # ---- 1. attenuation map as the projector uses it ------------------------------------------------------------------
    # loadCorrections (reconstruction/prepass.py), called by initProjector() before parseInputs/prepassPhase, loads the map from
    # its file option, resizes it, applies rotateAttImage/flipAttImageXY/flipAttImageZ and attIncm, and leaves it as a flat float32
    # vector. addProjector() is needed first (it turns Nx, Ny, Nz into arrays and checks the options), no GPU is touched.
    tA = time.time()
    placeholder = _emissionPlaceholder(options)
    cv = _copyValueFn()
    wa = _privateCopy(options, placeholder)
    for name in ('trIndex', 'axIndex', 'TOFIndices'):      # index-based data: shared read-only references, never written
        if hasattr(options, name):
            setattr(wa, name, getattr(options, name))
    if getattr(options, 'listmode', 0):
        wa.SinM = options.SinM
    wa.vaimennus = cv(options.vaimennus)
    _configureEmissionCopy(wa, 'opencl')
    wa.listmode = getattr(options, 'listmode', 0)
    wa.useIndexBasedReconstruction = getattr(options, 'useIndexBasedReconstruction', False)
    wa.attenuation_correction = True
    wa.addProjector()
    from omegatomo.reconstruction.prepass import loadCorrections
    loadCorrections(wa)
    mu = np.asarray(wa.vaimennus, dtype=np.float32)
    if mu.size != N[0] * N[1] * N[2]:
        raise RuntimeError('autoMaskAttenuation: the processed attenuation map has %d elements, the image has %d (the attenuation '
                           'data is not an image).' % (mu.size, N[0] * N[1] * N[2]))
    mu = mu.reshape(N, order='F')
    del wa
    timings['attenuationMap'] = time.time() - tA

    # ---- 2.-4. reference value, threshold, body, holes, margin -----------------------------------------------------
    tM = time.time()
    p999 = float(np.percentile(mu, 99.9))
    sel = mu[mu > 0.02 * p999] if p999 > 0 else np.empty(0, dtype=np.float32)
    if sel.size == 0:
        raise ValueError('autoMaskAttenuation: the attenuation map has no positive values.')
    muRef = float(np.median(sel))
    thr = float(muThreshold) if muThreshold is not None else float(relThreshold) * muRef
    above = mu > thr
    info['muReference'] = muRef
    info['threshold'] = thr
    info['margin'] = margin
    info['emptySlices'] = int(np.count_nonzero(~above.any(axis=(0, 1))))
    body = above
    if fillHoles:
        body = np.empty_like(above)
        for k in range(N[2]):
            body[:, :, k] = ndi.binary_fill_holes(above[:, :, k])
    if not body.any():
        warnings.warn('autoMaskAttenuation: no voxel is above the threshold; returning an all-ones mask.')
        keep = np.ones(N, dtype=bool)
    elif margin > 0:
        keep = ndi.distance_transform_edt(~body, sampling=d) <= margin
    else:
        keep = body
    keep2D = keep.any(axis=2)
    # the volume that the returned maskBP reconstructs (a transaxial mask is extruded over all z)
    keepRec = keep if mask3D else np.broadcast_to(keep2D[:, :, None], N)
    maskBP = np.asfortranarray((keep if mask3D else keep2D).astype(np.uint8))
    bb = []
    for ax in ((1, 2), (0, 2), (0, 1)):
        a = np.flatnonzero(keep.any(axis=ax))
        bb += [int(a[0]), int(a[-1]) + 1] if a.size else [0, 0]
    info['keptFraction'] = float(keepRec.mean())
    info['keptFraction3D'] = float(keep.mean())
    info['keptFraction2D'] = float(keep2D.mean())
    timings['mask'] = time.time() - tM
    _log('mu reference %.5g, threshold %.5g, margin %.1f mm, kept fraction %.4f (3D %.4f, 2D %.4f), empty slices %d'
         % (muRef, thr, margin, info['keptFraction'], info['keptFraction3D'], info['keptFraction2D'], info['emptySlices']))

    # ---- 5. measurement mask with OMEGA's projector ----------------------------------------------------------------
    maskFP = None
    if not computeMaskFP:
        info['maskFPNote'] = 'not requested'
    else:
        ok, note, twoD = _maskFPSupport(options)
        if not ok:
            info['maskFPNote'] = note
            _log('no maskFP: ' + note)
        else:
            tF = time.time()
            work = _privateCopy(options, placeholder)
            _configureEmissionCopy(work, backend)
            work.loadTOF = False        # initProj() would otherwise copy the (broadcast) placeholder to a float32 array of the full data size
            dev = None
            try:
                work.addProjector()
                work.initProj()
                dev = _Dev(work, backend)
                nR, nC, nP = _dim(work.nRowsD), _dim(work.nColsD), _dim(work.nProjections)
                xdev = dev.up(np.ascontiguousarray(keepRec, dtype=np.float32))
                out = work.forwardProject(xdev, 0, 0)
                ls = np.asarray(dev.down(out), dtype=np.float32).ravel()
                del out, xdev
                if ls.size != nR * nC * nP:
                    raise RuntimeError('autoMaskAttenuation: the forward projection has %d elements, expected %d x %d x %d.'
                                       % (ls.size, nR, nC, nP))
                b = (ls > np.float32(1e-6 * float(ls.max()))).reshape((nR, nC, nP), order='F').astype(np.uint8)
                del ls
                b = ndi.maximum_filter(b, size=(3, 3, 1), mode='nearest')
                if twoD:
                    b = b.max(axis=2, keepdims=True)
                    info['maskFPNote'] = '2D mask (%d, %d), union over all %d projections: %s' % (nR, nC, nP, note)
                else:
                    info['maskFPNote'] = 'layout (%d, %d, %d), Fortran order%s' % (nR, nC, nP, '' if isSPECT else ', computed with TOF off')
                maskFP = np.asfortranarray(b)
                if maskFP.shape[2] == 1:
                    maskFP = np.asfortranarray(maskFP[:, :, 0])
                info['keptFractionFP'] = float(maskFP.mean())
                # share of the measured counts that the mask excludes
                sm = options.SinM
                if not isinstance(sm, (list, tuple)):
                    sm = np.asarray(sm)
                    if sm.size % (nR * nC * nP) == 0:
                        sm = sm.reshape((nR, nC, nP, -1), order='F')
                        tot = float(sm.sum(dtype=np.float64))
                        m3 = maskFP if maskFP.ndim == 3 else np.broadcast_to(maskFP[:, :, None], (nR, nC, nP))
                        if isSPECT and getattr(options, 'flipImageZ', False):
                            # addProjector() flips the caller's SinM along axis 1 (proj.py:1294-1300) but maskFP is in the projector layout:
                            # flip the mask the same way so that the counts are compared like with like (maskFP itself is unchanged)
                            m3 = np.flip(m3, 1)
                        excl = float(sm[m3 == 0].sum(dtype=np.float64))
                        info['outsideCountFraction'] = excl / tot if tot > 0 else None
            finally:
                work.SinM = np.empty(0, dtype=np.float32)
                _releaseProjector(work)
                del work
                dev_ = dev
                dev = None
                import gc
                gc.collect()
                if dev_ is not None:
                    dev_.release()
                elif backend == 'cupy':
                    try:
                        import cupy as cp
                        cp.get_default_memory_pool().free_all_blocks()
                    except Exception:
                        pass
            timings['forwardprojection'] = time.time() - tF
    timings['total'] = time.time() - t0
    _log('kept fraction FP %s, outside count fraction %s, timings %s'
         % (info['keptFractionFP'], info['outsideCountFraction'], str(timings)))
    return _cacheStore({'maskBP': maskBP, 'maskFP': maskFP, 'bbox': tuple(bb), 'info': info,
                        'attenuation': np.asfortranarray(mu, dtype=np.float32)}, cacheFile, 'autoMaskAttenuation')


def cropToMask(options, result, pad=4):
    """
    Describes a volume cropped to the bounding box of an autoMaskCT result, enlarged by `pad` voxels on every side
    (clipped to the grid). `options` is not modified. The voxel size is unchanged.

    Returns a dict with Nx, Ny, Nz, FOVa_x, FOVa_y, axial_fov, oOffsetX, oOffsetY, oOffsetZ of the cropped volume
    (assign them to the options to reconstruct only the crop), maskBP (the mask cropped the same way, 2D or 3D as in
    `result`; a transaxial (Nx, Ny) maskBP, e.g. with largeDim, is cropped in x and y, while the grid and the attenuation map are cropped
    in z as well, by the z range of result['bbox']), slices (three slice objects that locate the cropped volume inside the full grid)
    and fullN (the size (Nx, Ny, Nz) of the full grid; uncropImage uses it to pad a reconstruction of the crop back to the full grid).
    If result has an 'attenuation' entry (autoMaskAttenuation, PET and SPECT), also returned are vaimennus (that processed map cropped
    with the same slices, float32, Fortran order, (Nx, Ny, Nz) of the crop) and attenuationOptions, a dict of option values to assign
    together with vaimennus so that OMEGA uses the cropped map as it is: CT_attenuation True (the map is an image, and
    parseInputs/loadCorrections treat it as one), attenuation_correction True, rotateAttImage 0, flipAttImageXY False,
    flipAttImageZ False (the map is already in the orientation of the projector, loadCorrections would rotate or flip it again,
    and np.rot90 needs a square grid, prepass.py:1021-1032), attIncm False (the map is already in 1/mm, prepass.py:1048 would divide
    by 10 again). No resize happens because the map has the size of the cropped grid (prepass.py:1008-1019). If vaimennus is set
    OMEGA does not read a file option (attenuation_datafile, fpathCT, prepass.py:957). For SPECT, addProjector() flips a non-empty
    options.vaimennus along x, y and z if flipImageX, flipImageY and flipImageZ are set (and rotates it by offangle, proj.py:1274-1292);
    vaimennus is therefore returned pre-flipped the same way (axis 1 for flipImageX, axis 0 for flipImageY, axis 2 for flipImageZ), so
    that OMEGA's own flip restores the crop in the orientation of the projector. For SPECT data with offangle other than 0 a ValueError
    is raised when the result has an 'attenuation' entry: the rotation of the cropped map is about the centre of the cropped grid and
    cannot be undone; remove the 'attenuation' entry from the result to get the grid values only. Results without 'attenuation' (CT) return
    exactly what they returned before.
    For SPECT results (options.SPECT) the dict also has ellipseOptions (ellipseRadiusX/Y/Z, ellipseCenterX/Y/Z, ellipseCenterOffsetApplied):
    assign them as well, they keep the ray-clipping box of the full grid (SPECT rays are clipped to it, a cropped grid alone changes the rays).
    For SPECT data with the rotation-based projector (projector_type 6, or a two-digit type with a digit 6) a ValueError is raised for every result:
    reconstructing a cropped volume with it gives wrong images.
    Convention (projector/coordinates.py): the voxel edges along x run from -FOVa_x/2 + oOffsetX to +FOVa_x/2 + oOffsetX
    (likewise y and z), so the offset of the crop is oOffsetX + (0.5 * (ix0 + ix1) - Nx / 2) * dx.
    """
    if getattr(options, 'SPECT', False) and _isRotationProjector(options):
        raise ValueError('cropToMask does not support the rotation-based SPECT projector (projector_type 6): reconstructing a cropped volume with it gives wrong images.')
    N = (_dim(options.Nx), _dim(options.Ny), _dim(options.Nz))
    FOV = (_scalar(options.FOVa_x), _scalar(options.FOVa_y), _scalar(options.axial_fov))
    off = (_scalar(getattr(options, 'oOffsetX', 0.0)), _scalar(getattr(options, 'oOffsetY', 0.0)),
           _scalar(getattr(options, 'oOffsetZ', 0.0)))
    b = result['bbox']
    lo = []
    hi = []
    for i in range(3):
        lo.append(max(0, int(b[2 * i]) - int(pad)))
        hi.append(min(N[i], int(b[2 * i + 1]) + int(pad)))
    sl = tuple(slice(lo[i], hi[i]) for i in range(3))
    d = [FOV[i] / N[i] for i in range(3)]
    Nn = [hi[i] - lo[i] for i in range(3)]
    offNew = [off[i] + (0.5 * (lo[i] + hi[i]) - N[i] / 2.0) * d[i] for i in range(3)]
    mk = result['maskBP']
    maskBP = np.asfortranarray(mk[sl[0], sl[1], sl[2]] if mk.ndim == 3 else mk[sl[0], sl[1]])
    out = {'Nx': Nn[0], 'Ny': Nn[1], 'Nz': Nn[2],
           'FOVa_x': Nn[0] * d[0], 'FOVa_y': Nn[1] * d[1], 'axial_fov': Nn[2] * d[2],
           'oOffsetX': offNew[0], 'oOffsetY': offNew[1], 'oOffsetZ': offNew[2],
           'maskBP': maskBP, 'slices': sl, 'fullN': tuple(int(n) for n in N)}
    att = result.get('attenuation', None)
    if att is not None:
        va = att[sl[0], sl[1], sl[2]]
        if getattr(options, 'SPECT', False):
            # addProjector() rotates (offangle) and flips (flipImageX/Y/Z) a non-empty options.vaimennus (proj.py:1274-1292), but
            # 'attenuation' is already in the orientation of the projector. The flips are undone here by flipping the crop the same
            # way once more (a flip is its own inverse), so that OMEGA's own flip restores the crop in the projector orientation.
            if getattr(options, 'offangle', 0):
                raise ValueError('cropToMask: the cropped attenuation map would be rotated a second time by addProjector() (offangle = %g) '
                                 'about the centre of the cropped grid, which cannot be undone, so the attenuation crop is not supported '
                                 'for SPECT data with offangle other than 0. Remove the attenuation entry from the result to get the '
                                 'grid values only.' % float(np.ravel(options.offangle)[0]))
            if getattr(options, 'flipImageX', False):
                va = np.flip(va, 1)
            if getattr(options, 'flipImageY', False):
                va = np.flip(va, 0)
            if getattr(options, 'flipImageZ', False):
                va = np.flip(va, 2)
        out['vaimennus'] = np.asfortranarray(va, dtype=np.float32)
        out['attenuationOptions'] = {'CT_attenuation': True, 'attenuation_correction': True, 'rotateAttImage': 0,
                                     'flipAttImageXY': False, 'flipAttImageZ': False, 'attIncm': False}
        if getattr(options, 'SPECT', False):
            # SPECT rays are clipped/extended to the box (or ellipse) ellipseCenter +- ellipseRadius, which addProjector derives from the
            # FOV and oOffset when ellipseRadius is 0 (proj.py:1258-1267). The cropped grid must keep the box of the full grid, otherwise
            # the ray set changes (verified: relative L2 about 0.3-0.6 with the default box, 1e-7 with the full-grid box).
            rad = [_scalar(getattr(options, n, 0.0), 0.0) for n in ('ellipseRadiusX', 'ellipseRadiusY', 'ellipseRadiusZ')]
            fov = [FOV[0] / 2.0, FOV[1] / 2.0, FOV[2] / 2.0]
            rad = [r if r > 0 else f for r, f in zip(rad, fov)]
            cen = [_scalar(getattr(options, n, 0.0), 0.0) + o for n, o in zip(('ellipseCenterX', 'ellipseCenterY', 'ellipseCenterZ'), off)]
            out['ellipseOptions'] = {'ellipseRadiusX': rad[0], 'ellipseRadiusY': rad[1], 'ellipseRadiusZ': rad[2],
                                     'ellipseCenterX': cen[0] - offNew[0], 'ellipseCenterY': cen[1] - offNew[1],
                                     'ellipseCenterZ': cen[2] - offNew[2], 'ellipseCenterOffsetApplied': False}
    return out


def uncropImage(image, crop, fillValue=0):
    """
    Pads an image reconstructed on the cropped grid of cropToMask back to the full grid. Returns an array of the size
    crop['fullN'] = (Nx, Ny, Nz) of the full grid, filled with `fillValue` (default 0, which is air for CT), where `image` is
    placed at the index ranges crop['slices']. Pairs with cropToMask: reconstruct the cropped grid, then call
    uncropImage(pz, crop) to get the image on the original grid.

    `image` can be a flat vector (Fortran order) with Nx * Ny * Nz of the crop elements (or a multiple of that, k volumes
    one after another), an array of shape (Nx, Ny, Nz) of the crop, or an array with extra trailing dimensions (Nx, Ny, Nz, k),
    e.g. the output of several iterations or time steps. A flat vector gives a flat vector (Fortran order), otherwise the
    output has the shape (full Nx, Ny, Nz) + image.shape[3:]. The dtype and the Fortran order are kept. A ValueError is
    raised if the size of the image does not match the crop.
    """
    if 'slices' not in crop or 'fullN' not in crop:
        raise ValueError("uncropImage: crop must be the dict returned by cropToMask (fields 'slices' and 'fullN').")
    sl = tuple(crop['slices'])
    full = tuple(int(n) for n in crop['fullN'])
    n = tuple(s.stop - s.start for s in sl)
    image = np.asarray(image)
    nCrop = int(np.prod(n))
    if image.ndim == 1:
        if image.size == 0 or image.size % nCrop != 0:
            raise ValueError('uncropImage: the flat image has %d elements, which is not a multiple of the number of voxels of the '
                             'cropped grid %s = %d.' % (image.size, str(n), nCrop))
        k = image.size // nCrop
        vol = np.reshape(image, n + (k,), order='F')
        flat = True
    elif image.ndim >= 3 and tuple(image.shape[:3]) == n:
        vol = image
        flat = False
    else:
        raise ValueError('uncropImage: the size of the image %s does not match the cropped grid %s (expected a flat vector, '
                         '(Nx, Ny, Nz) or (Nx, Ny, Nz, ...) of the cropped grid).' % (str(tuple(image.shape)), str(n)))
    out = np.full(full + tuple(vol.shape[3:]), fillValue, dtype=image.dtype, order='F')
    out[sl[0], sl[1], sl[2], ...] = vol
    if flat:
        return np.reshape(out, (-1,), order='F')
    return out
