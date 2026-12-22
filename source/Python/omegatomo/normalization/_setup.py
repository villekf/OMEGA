# -*- coding: utf-8 -*-
"""
Setup, sinogram preparation and saving for the PET normalization computation. Ported from the sinogram path of
normalization_coefficients.m (coordinates and attenuation/radius gating L71-185, transaxial region L762-775, sinogram
conversion L384-397, saving L3691-3712).

Private module: the public entry point is omegatomo.normalization.normalizationCoefficients.
"""
from __future__ import annotations

import os
from dataclasses import dataclass

import numpy as np


@dataclass
class _Geometry:
    Ndist: int
    Nang: int                       # options.Nang
    T: int                          # sino_amount = sum(segment_table)
    segmentTable: np.ndarray        # int64 (nseg,), options.segment_table
    rings: int                      # options.rings
    detectorsRing: int              # detectors_ring = options.det_w_pseudo
    detPerRing: int                 # options.det_per_ring (detectorsRing > detPerRing means pseudo detectors)
    cryst_per_block: int            # options.cryst_per_block (+1 if det_w_pseudo > det_per_ring)
    mashing: float                  # 1 unless det_w_pseudo / Nang > 2
    z: np.ndarray                   # (T, 2) float32 cm, MATLAB sinogram_coordinates_3D convention, minus min(z)
    zTrue: np.ndarray               # (rings + 1,) float64 cm (MATLAB z_true)
    x: np.ndarray                   # (Ndist*Nang, 2) float32 cm, minus min(x), Ndist-fastest (as returned by sinogram_coordinates_2D)
    y: np.ndarray                   # (Ndist*Nang, 2) float32 cm, minus min(y), Ndist-fastest
    xCenter: float                  # float32 value max(x(:))/2 (cm): ring center in the min-subtracted coordinates
    yCenter: float                  # float32 value max(y(:))/2 (cm)
    distance: np.ndarray            # (Ndist, Nang) float32 cm, F-order: perpendicular distance of the ring center from every LOR
    detectorsX: np.ndarray          # (detectorsRing,) float32 cm, minus min
    detectorsY: np.ndarray          # (detectorsRing,) float32 cm, minus min
    R: float                        # float32 value diameter/10/2 (cm)
    r: float                        # phantom radius (cm), inf if none
    attenuationCoeff: float | None  # options.normalization_attenuation if given
    useAttenuation: bool            # MATLAB useAttenuation
    startInds: int                  # 0-based first radial bin of the transaxial region (MATLAB start_inds - 1)
    endInds: int                    # 0-based LAST radial bin, inclusive (MATLAB end_inds - 1)
    koko: int                       # options.detectors
    diameter: float                 # options.diameter (mm)
    normalizationOptions: np.ndarray  # int64 (4,), options.normalization_options coerced to int
    scatterCorrection: bool         # options.normalization_scatter_correction
    verbose: int
    cylCenterX: float               # cylinder center (cm): xCenter, or xCenter + dx after the cylinder fit
    cylCenterY: float               # cylinder center (cm): yCenter, or yCenter + dy after the cylinder fit
    blurSigma: float                # sigma (radial bins) of the attenuation / transaxial model blur: 2, or fitted
    blurSz: int                     # half window of that blur: 4, or ceil(3 * fitted sigma)
    fitCylinder: bool               # options.normalization_fit_cylinder and r finite: fit the cylinder geometry from the data


def _asVector(value) -> np.ndarray:
    """MATLAB-like concatenation operand: None and empty arrays give an empty vector, scalars a 1-element vector."""
    if value is None:
        return np.empty(0, dtype=np.float64)
    return np.asarray(value, dtype=np.float64).ravel()


def _firstInt(value, name: str) -> int:
    """First element of a scalar or array option as a Python int (MATLAB options.cryst_per_block(1) pattern)."""
    arr = np.asarray(value).ravel()
    if arr.size == 0:
        raise ValueError('options.' + name + ' is empty! Set it (and call addProjector) before computing the normalization.')
    return int(arr[0])


def _mmToCm(v: np.ndarray) -> np.ndarray:
    """MATLAB single(v./10): the division is done in double (the MATLAB coordinates are double), then rounded to float32."""
    return (np.asarray(v, dtype=np.float64) / 10.).astype(np.float32)


def _distanceMatrix(x: np.ndarray, y: np.ndarray, x0, y0, Ndist: int, Nang: int) -> np.ndarray:
    """Perpendicular distance (cm) of the point (x0, y0) from every LOR, (Ndist, Nang) float32 F-order (x, y are the
    (Ndist*Nang, 2) end points, Ndist-fastest)."""
    x1 = x[:, 0]
    x2 = x[:, 1]
    y1 = y[:, 0]
    y2 = y[:, 1]
    with np.errstate(invalid='ignore', divide='ignore'):
        distance = np.abs((y1 - y2) * x0 - (x1 - x2) * y0 + x1 * y2 - y1 * x2) / np.sqrt((y1 - y2) ** 2 + (x1 - x2) ** 2)
    # distance = reshape(distance, Ndist, Nang)
    return np.asfortranarray(distance.astype(np.float32).reshape((Ndist, Nang), order='F'))


def _regionIndices(distance: np.ndarray, thr, normOpts: np.ndarray, r: float) -> tuple[int, int]:
    """Transaxial region (MATLAB L762-775): first and last radial bin (0-based, inclusive) of the first angle (column 1 of
    the distance matrix) with distance <= thr. (-1, -1) if there is none and the transaxial correction is not requested."""
    inds = np.nonzero(distance[:, 0] <= thr)[0]
    if inds.size > 0:
        return int(inds[0]), int(inds[-1])    # MATLAB start_inds - 1, end_inds - 1
    # MATLAB leaves start_inds/end_inds empty here, which only breaks the transaxial section
    if normOpts[3] == 1:
        raise ValueError('No radial bins within the transaxial correction region were found (phantom radius ' + str(r) + ' cm)!')
    return -1, -1


def _buildGeometry(options) -> _Geometry:
    """
    Builds the geometry used by every normalization section (sinogram path, MATLAB L71-185 and L762-775).

    The coordinate helpers of omegatomo.projector.detcoord are imported here (not at module level) so that importing
    omegatomo.normalization stays light. options has to be a projectorClass on which addProjector has been called (the
    derived values segment_table, det_w_pseudo, detectors, ring_difference and Nang are read from it).
    """
    if options.use_raw_data:
        raise ValueError('The normalization computation supports only sinogram data (options.use_raw_data = False)!')
    if options.span == 1:
        raise ValueError('Normalization correction doesn\'t yet work with span of 1')
    if int(np.asarray(getattr(options, 'nLayers', 1)).ravel()[0]) > 1:
        raise ValueError('The normalization computation does not support multi-layer PET (options.nLayers > 1)!')

    segmentTable = np.asarray(options.segment_table).ravel()
    if segmentTable.size == 0:
        raise ValueError('options.segment_table is empty! Call addProjector(options) (or set the segment table) before computing the normalization coefficients.')
    segmentTable = segmentTable.astype(np.int64)
    det_w_pseudo = int(options.det_w_pseudo)
    det_per_ring = int(options.det_per_ring)
    if det_w_pseudo == 0 or det_per_ring == 0 or int(options.rings) == 0 or int(options.detectors) == 0:
        raise ValueError('options.det_w_pseudo, options.det_per_ring, options.rings or options.detectors is zero! Call addProjector(options) before computing the normalization coefficients.')

    from omegatomo.projector.detcoord import detectorCoordinates, sinogramCoordinates2D, sinogramCoordinates3D

    Ndist = int(options.Ndist)
    Nang = int(options.Nang)
    cryst_per_block = _firstInt(options.cryst_per_block, 'cryst_per_block')
    rings = int(options.rings)

    # MATLAB L80-85: mashing is only detected here (Nang itself is not multiplied)
    mashing = 1.
    if det_w_pseudo / Nang > 2:
        mashing = det_w_pseudo / Nang / 2

    # z = sinogram_coordinates_3D(options): (T, 2), mm, float64
    z = np.array(sinogramCoordinates3D(options), dtype=np.float64)
    T = int(np.sum(segmentTable))
    if z.shape != (T, 2):
        raise ValueError('The axial sinogram coordinates have the shape ' + str(z.shape) + ' but sum(segment_table) = ' + str(T) + ' planes were expected (options.TotSinos = ' + str(options.TotSinos) + ').')
    # NO swap is applied. MATLAB sinogram_coordinates_3D (span > 1) swaps the two columns of every plane whose columns differ,
    # and the Python sinogramCoordinates3D has that swap commented out. Verified against a literal transcription of the
    # MATLAB function (Inveon span 3, ring_difference 79): the Python output without the swap is identical to the MATLAB
    # output with it, because the Python z_ring is reshaped in C order (MATLAB: column-major), which transposes the two
    # columns of the plane means. Inf rows (planes without ring pairs) are [Inf, Inf] in both.

    z_length = rings * options.cr_pz
    z_true = np.linspace(0., z_length, rings + 1) / 10.
    if np.min(z_true) == 0:
        z_true = z_true + ((options.axial_fov - rings * options.cr_pz) / 2 + options.cr_pz / 2) / 10

    # mm --> cm
    z = _mmToCm(z)
    z = z - np.nanmin(z)

    # [~, ~, xp, yp] = detector_coordinates(options): the Python detectorCoordinates returns only the pseudo-inclusive xp, yp
    # (equal to the plain x, y when no pseudo detectors are used), float32 in mm (MATLAB: double). For nLayers == 1 it is
    # the same as the 3rd and 4th MATLAB outputs.
    xp, yp = detectorCoordinates(options)
    xp = np.asarray(xp).ravel()
    yp = np.asarray(yp).ravel()
    if xp.size != det_w_pseudo:
        raise ValueError('The number of detector coordinates (' + str(xp.size) + ') differs from options.det_w_pseudo (' + str(det_w_pseudo) + ')!')
    # [x, y] = sinogram_coordinates_2D(options, xp, yp): (Ndist*Nang, 2) mm, column 1 = detector 1 of the LOR,
    # Ndist-fastest (index i + j*Ndist), identical orientation and ordering to MATLAB (checked); float32 (MATLAB double)
    x, y = sinogramCoordinates2D(options, xp, yp)
    if x.shape != (Ndist * Nang, 2):
        raise ValueError('The transaxial sinogram coordinates have the shape ' + str(x.shape) + ' but ' + str((Ndist * Nang, 2)) + ' was expected!')

    # mm --> cm
    x = _mmToCm(x)
    y = _mmToCm(y)
    x = x - np.min(x)
    y = y - np.min(y)
    # Centre of the detector ring in the min-subtracted coordinates (MATLAB xCenter/yCenter = max(x(:))/2): the crystal end
    # points include the DOI and the block corners, so this is not diameter/20
    xCenter = np.float32(np.max(x) / 2)
    yCenter = np.float32(np.max(y) / 2)

    if det_w_pseudo > det_per_ring:
        cryst_per_block = cryst_per_block + 1

    detectorsX = _mmToCm(xp)
    detectorsY = _mmToCm(yp)
    detectorsX = detectorsX - np.min(detectorsX)
    detectorsY = detectorsY - np.min(detectorsY)

    # Ring radius (single)
    R = float(np.float32(options.diameter / 10 / 2))  # cm

    # normalization_attenuation_correction = [phantom_radius attenuation] (MATLAB L162-179). An empty vector means r = inf.
    # With only one element that element is r (MATLAB behavior, e.g. [[] 0.4] gives r = 0.4 and no attenuation value)
    vec = np.concatenate((_asVector(options.normalization_phantom_radius), _asVector(options.normalization_attenuation)))
    r = float(vec[0]) if vec.size > 0 else float('inf')
    attenuationCoeff = float(vec[1]) if vec.size == 2 else None
    # Sinogram attenuation correction is active only for a finite phantom radius and a nonzero attenuation value
    useAttenuation = bool(r != float('inf') and vec.size == 2 and vec[1] > 0)

    normOpts = np.asarray(options.normalization_options).ravel().astype(np.int64)
    if normOpts.size != 4:
        raise ValueError('options.normalization_options has to have four elements!')

    # Transaxial region (MATLAB L762-775), computed for the first angle (column 1 of the distance matrix)
    koko = int(options.detectors)
    # distance(:,1): Ndist-fastest ordering, so the first Ndist values
    distance = _distanceMatrix(x, y, xCenter, yCenter, Ndist, Nang)
    if r == float('inf'):
        thr = np.float32(options.FOVa_x / 1.75 / 10)
    else:
        thr = np.float32(r)
    startInds, endInds = _regionIndices(distance, thr, normOpts, r)

    # Cylinder fit (normalization_fit_cylinder, default True) is used only for a finite phantom radius
    fitCylinder = bool(getattr(options, 'normalization_fit_cylinder', True)) and r != float('inf')

    return _Geometry(
        Ndist=Ndist,
        Nang=Nang,
        T=T,
        segmentTable=segmentTable,
        rings=rings,
        detectorsRing=det_w_pseudo,
        detPerRing=det_per_ring,
        cryst_per_block=cryst_per_block,
        mashing=float(mashing),
        z=np.asfortranarray(z),
        zTrue=z_true,
        x=x,
        y=y,
        xCenter=float(xCenter),
        yCenter=float(yCenter),
        distance=distance,
        detectorsX=detectorsX,
        detectorsY=detectorsY,
        R=R,
        r=r,
        attenuationCoeff=attenuationCoeff,
        useAttenuation=useAttenuation,
        startInds=startInds,
        endInds=endInds,
        koko=koko,
        diameter=float(options.diameter),
        normalizationOptions=normOpts,
        scatterCorrection=bool(options.normalization_scatter_correction),
        verbose=int(options.verbose),
        cylCenterX=float(xCenter),
        cylCenterY=float(yCenter),
        blurSigma=2.0,
        blurSz=4,
        fitCylinder=fitCylinder,
    )


def _prepareSinogram(options, geom: _Geometry) -> tuple[np.ndarray, np.ndarray]:
    """
    SinDouble = single(options.SinM) and normalization = ones(size(SinM), 'single') (MATLAB L384-397). options.SinM can
    be (Ndist, Nang, T), (Ndist, Nang, T, 1), a single-frame list or a flat vector in Fortran order. Both returned arrays
    are float32, Fortran-ordered, (Ndist, Nang, T); options.SinM is not modified.
    """
    sino = getattr(options, 'SinM', None)
    if isinstance(sino, (list, tuple)):
        if len(sino) != 1:
            raise ValueError('The normalization computation supports only one time frame (options.SinM has ' + str(len(sino)) + ' frames)!')
        sino = sino[0]
    if sino is None or np.size(sino) <= 1:
        raise ValueError('options.SinM has to contain the normalization sinogram data (the sinogram is not loaded from a file)!')
    sino = np.asarray(sino)
    shape = (geom.Ndist, geom.Nang, geom.T)
    if sino.ndim == 4:
        if sino.shape[3] != 1:
            raise ValueError('The normalization computation supports only one time frame (options.SinM has Nt = ' + str(sino.shape[3]) + ')!')
        sino = sino[:, :, :, 0]
    elif sino.ndim == 1 or (sino.ndim == 2 and 1 in sino.shape):
        if sino.size != geom.Ndist * geom.Nang * geom.T:
            raise ValueError('The size of options.SinM (' + str(sino.size) + ') does not match Ndist * Nang * sum(segment_table) = ' + str(geom.Ndist * geom.Nang * geom.T) + '!')
        sino = sino.reshape(shape, order='F')
    if sino.shape != shape:
        raise ValueError('The size of options.SinM ' + str(sino.shape) + ' does not match the expected sinogram size ' + str(shape) + '!')
    SinDouble = np.array(sino, dtype=np.float32, order='F', copy=True)
    normalization = np.ones(shape, dtype=np.float32, order='F')
    return SinDouble, normalization


def _normalizationFolder(options) -> str:
    """
    Folder of the saved normalization file: the mat-files folder of the repository (the same relative location that
    prepass.py searches first), otherwise the folder of options.fpath (the second location of prepass.py).
    """
    matDir = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..', '..', '..', 'mat-files'))
    if os.path.isdir(matDir):
        return matDir
    fpath = getattr(options, 'fpath', '')
    return os.path.dirname(str(fpath)) if fpath else ''


def _saveNormalization(options, normalization: np.ndarray, normComponents) -> str:
    """
    Saves the normalization to <folder>/<machine_name>_normalization_<Ndist>x<Nang>_span<span>.mat (MATLAB L3691-3712) with
    the variables normalization (float32, (Ndist, Nang, TotSinos)) and norm_components (double 1x4). The file is read back by
    prepass.py, which uses options.Ndist and options.Nang (no mashing division, as in MATLAB). Returns the file path.
    """
    from scipy.io import savemat
    if options.verbose:
        print('Saving normalization data')
    name = str(options.machine_name) + '_normalization_' + str(int(options.Ndist)) + 'x' + str(int(options.Nang)) + '_span' + str(int(options.span)) + '.mat'
    folder = _normalizationFolder(options)
    if folder and not os.path.isdir(folder):
        os.makedirs(folder, exist_ok=True)
    normFile = os.path.join(folder, name) if folder else name
    savemat(normFile, {'normalization': np.asarray(normalization, dtype=np.float32),
                       'norm_components': np.asarray(normComponents, dtype=np.float64).reshape(1, -1)},
            do_compression=True)
    if options.verbose:
        print('Normalization matrix saved')
    return normFile
