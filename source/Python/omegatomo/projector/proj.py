# -*- coding: utf-8 -*-
"""
Created on Wed Mar  6 17:40:13 2024

#########################################################################
# Copyright (C) 2024-2026 Ville-Veikko Wettenhovi
#
# This program is free software: you can redistribute it and/or modify
# it under the terms of the GNU General Public License as published by
# the Free Software Foundation, either version 3 of the License, or
# (at your option) any later version.
#
# This program is distributed in the hope that it will be useful,
# but WITHOUT ANY WARRANTY; without even the implied warranty of
# MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
# GNU General Public License for more details.
#
# You should have received a copy of the GNU General Public License
# along with this program. If not, see <https://www.gnu.org/licenses/>.
#########################################################################
"""

# from SimpleITK import GetSpacing
import numpy as np
import numpy.typing as npt
import ctypes
import math
import os
import sys
import warnings
from typing import Optional
from .coordinates import computePixelCenters
from .coordinates import computePixelSize
from .coordinates import computeProjectorScalingValues
from .coordinates import computeVoxelVolumes
from .coordinates import expandLayerParameters
from .indices import indexMaker
from .indices import formSubsetIndices

def _copyValue(value):
    """
    Recursively copies containers: ndarray -> copy (memory order kept), list ->
    new list of copied items, tuple -> tuple of copied items (namedtuples keep
    their type), dict -> dict of copied values. Anything else is returned as-is
    (shared).
    """
    if isinstance(value, np.ndarray):
        return value.copy(order='K')
    if isinstance(value, list):
        return [_copyValue(v) for v in value]
    if isinstance(value, tuple):
        items = [_copyValue(v) for v in value]
        if hasattr(value, '_fields'):
            return type(value)(*items)
        return tuple(items)
    if isinstance(value, dict):
        return {k: _copyValue(v) for k, v in value.items()}
    return value


# Class-level read-only lookup tables that are intentionally shared by all instances
# (never written to, so they are not copied per instance)
_SHARED_CLASS_CONSTANTS = ('_FILTER_WINDOW_TEXT',)

# The models of the collimator response of the on-the-fly CDRF of projector type 6 (option CDRFModel) and the numbers that the native library
# knows them by (cdrfModel6). To add a model, add it here, in the type-6 kernels (cdrfTap in auxKernels.cl) and in the host (psfHelperType6)
CDRF_MODELS = {'gaussian': 0, 'square': 1}

def cdrfModelIndex(model) -> int:
    """Returns the number of the collimator response model `model` ('gaussian' or 'square', case-insensitive) for the native library"""
    if isinstance(model, bytes):
        model = model.decode()
    if not isinstance(model, str) or model.strip().lower() not in CDRF_MODELS:
        raise ValueError("Unknown options.CDRFModel %r. The supported models are: %s" % (model, ", ".join("'%s'" % k for k in CDRF_MODELS)))
    return CDRF_MODELS[model.strip().lower()]

# How the backprojection of projector type 6 rotates a view back into the image (option type6BPRotation) and the numbers that the native library
# knows them by (bpRot6): 'adjoint' is the exact transpose of the bilinear rotation of the forward projection, 'fast' a bilinear gather at the
# position of the inverse rotation (cheaper, but not an exact adjoint)
BP_ROTATIONS = {'adjoint': 0, 'fast': 1}

def bpRotationIndex(mode) -> int:
    """Returns the number of the backprojection rotation `mode` ('adjoint' or 'fast', case-insensitive) for the native library"""
    if isinstance(mode, bytes):
        mode = mode.decode()
    if not isinstance(mode, str) or mode.strip().lower() not in BP_ROTATIONS:
        raise ValueError("Unknown options.type6BPRotation %r. The supported values are: %s" % (mode, ", ".join("'%s'" % k for k in BP_ROTATIONS)))
    return BP_ROTATIONS[mode.strip().lower()]

def _type6_alias(name):
    """Keep earlier projector scripts from silently setting an unused attribute."""
    return property(lambda self: getattr(self, name),
                    lambda self, value: setattr(self, name, value))


class projectorClass:
    # These parameters are either NumPy arrays or variables that are not needed in the C++ code
    x = np.empty(0, dtype = np.float32)
    xFrames = []
    y = np.empty(0, dtype = np.float32)
    z = np.empty(0, dtype = np.float32)
    zFrames = []
    # Reconstruction output defaults to the main volume unless explicitly requested.
    storeMultiResolution = False
    x0 = np.empty(0, dtype = np.float32)
    Nx = 1
    Ny = 1
    Nz = 1
    index = np.empty(0, dtype = np.uint32)
    x_center = np.empty(0, dtype = np.float32)
    y_center = np.empty(0, dtype = np.float32)
    z_center = np.empty(0, dtype = np.float32)
    N = np.empty(0, dtype = np.uint64)
    saveNIter = np.empty(0, dtype = np.uint32)
    dx = np.empty(1, dtype = np.float32)
    dy = np.empty(1, dtype = np.float32)
    dz = np.empty(1, dtype = np.float32)
    dScaleX4 = np.empty(0, dtype = np.float32)
    dScaleY4 = np.empty(0, dtype = np.float32)
    dScaleZ4 = np.empty(0, dtype = np.float32)
    dSizeX = np.empty(0, dtype = np.float32)
    dSizeY = np.empty(0, dtype = np.float32)
    dScaleX = np.empty(0, dtype = np.float32)
    dScaleY = np.empty(0, dtype = np.float32)
    dScaleZ = np.empty(0, dtype = np.float32)
    kerroin = np.empty(0, dtype = np.float32)
    angles: npt.NDArray[np.float32] = np.empty(0, dtype = np.float32)
    blurPlanes: npt.NDArray[np.int32] = np.empty((0, 0), dtype = np.int32)
    blurPlanes2: npt.NDArray[np.int32] = np.empty((0, 0), dtype = np.int32)
    blurPlanes2Linear: npt.NDArray[np.float32] = np.empty((0, 0), dtype = np.float32)
    blurPlanesF: npt.NDArray[np.float32] = np.empty((0, 0), dtype = np.float32) # Sub-voxel PSF depth (main volume, includes collimator length and detector distance)
    blurPlanes2F: npt.NDArray[np.float32] = np.empty((0, 0), dtype = np.float32) # Sub-voxel lateral panel shift (main volume)
    CDRFCoeffs6: npt.NDArray[np.float32] = np.zeros(5, dtype = np.float32) # {Az, Bz, Axy, Bxy, C} for the on-the-fly CDRF
    CDRFOnTheFly: Optional[bool] = None # Compute the CDRF per projection in the native library (None = automatic)
    type6BPRotation: str = 'adjoint' # Projector type 6: how the backprojection rotates a view back into the image, 'adjoint' (default, exact transpose of the forward rotation) or 'fast' (cheaper gather, only an approximate transpose)
    # Python type-6 operators (ArrayFire and PyTorch, including MPS).
    type6AttenuationMode: int = 2  # 0 through whole voxel, 1 to center, 2 averaged over voxel.
    type6RotationCompensation: bool = True  # Correct on-the-fly CDRF for rotation blur.
    # Custom PyTorch type-6 table (gFilter with gFilterSpacing in mm).
    type6PSFRank: float = float('inf')  # Dense by default. Positive integers use NMF on the fine volume.
    type6PSFMode: str = 'dense'  # 'dense', 'crop', or 'rank1'
    type6PSFAxialRadiusMM: float = 59.04
    # Device tensor budget in MiB. None sizes it at first use, zero disables storage.
    type6Cache: Optional[float] = None
    type6UseFFT: bool = True  # CUDA/MPS dense PSFs with large kernels. False keeps spatial convolution.
    type6AutoTune: bool = False  # Benchmark CUDA FFT sizes and view batches with Triton.
    type6UseCuFFT: bool = False  # Allow destructive inverse cuFFT on temporary CUDA products.
    type6UseTriton: bool = False  # Fuse CUDA Fourier products and CT-weighted BP scatter.
    type6UseMetalKernels: bool = False  # MPS equivalent, requires torch.mps.compile_shader.
    type6HalfCT: bool = False  # Store batched transmission factors in FP16 (approximate).
    type6ViewBatch: Optional[int] = None  # None selects automatically. One processes a single view at a time.
    type6MergeSides: bool = True  # Combine compatible dense transverse slabs on the coarse grid.

    # Compatibility aliases for the original PyTorch execution options.
    type6PSFUseFFT = _type6_alias('type6UseFFT')
    type6PSFAutoTune = _type6_alias('type6AutoTune')
    type6PSFUseCuFFT = _type6_alias('type6UseCuFFT')
    type6PSFUseTriton = _type6_alias('type6UseTriton')
    type6PSFUseMetalKernels = _type6_alias('type6UseMetalKernels')
    type6PSFHalfCT = _type6_alias('type6HalfCT')
    type6PSFViewBatch = _type6_alias('type6ViewBatch')
    type6PSFMergeSides = _type6_alias('type6MergeSides')

    CDRFModel: str = 'gaussian' # Projector type 6: the model of the collimator response of the on-the-fly CDRF, 'gaussian' (default) or 'square' (square holes: a triangle convolved with the intrinsic Gaussian)
    cropProjections: Optional[bool] = None # Type-6 SPECT detector-window crop; automatic by default, forced on for an off-center FOV
    radiusPerProj: npt.NDArray[np.float32] = np.empty(0, dtype = np.float32)
    gFilter = np.empty(0, dtype = np.float32)
    # User-supplied ODRT SPECT gFilter sampling pitch in the filter's
    # ray-local (u, v, depth) axes. Empty means no ODRT lookup filter.
    gFilterODRTData: npt.NDArray[np.float32] = np.empty(0, dtype = np.float32)
    gFilterSpacing: npt.NDArray[np.float32] = np.empty(0, dtype = np.float32)
    gFilterCustom = False
    gFilterNu = 0
    gFilterNv = 0
    gFilterNd = 0
    type6TotalLength: npt.NDArray[np.float32] = np.empty(0, dtype = np.float32)
    filterIm = np.empty(0, dtype = np.float32)
    filter0 = np.empty(0, dtype = np.float32)
    filter2 = np.empty(0, dtype = np.float32)
    Ffilter = np.empty(0, dtype = np.float32)
    FWHM = np.zeros(3, dtype = np.float32)
    sourceOffsetCol = np.zeros(1, dtype = np.float32)
    sourceOffsetRow = np.zeros(1, dtype = np.float32)
    bedOffset = np.empty(0, dtype = np.float32)
    detOffsetRow = np.zeros(1, dtype = np.float32)
    detOffsetCol = np.zeros(1, dtype = np.float32)
    pitchRoll = np.empty(0, dtype = np.float32)
    OffsetLimit = np.empty(0, dtype = np.float32)
    uV = np.empty(0, dtype = np.float32)
    TOFCenter = np.empty(0, dtype = np.float32)
    precondTypeImage = np.full((7, 1), False)
    precondTypeMeas = np.full((2, 1), False)
    # PET scatter estimate. Sinogram data: a sinogram (non-TOF sinograms are divided evenly among the TOF bins). List-mode and
    # index-based data (scatter_correction and subtract_scatter): the additive term of each event, one value per event in the order of
    # the events (options.trIndex/axIndex, or the custom coordinates), before the subsets. Unit: measured counts expected for the
    # LOR of the event, in the TOF bin of the event (with TOF data), over the frame; model: ybar = n * (A x) + s, with no division
    # by the normalization, attenuation, TOF bins or the number of LORs in a bin. Randoms can be added into the same vector
    ScatterC = np.empty(0, dtype = np.float32)
    # Main/lower/upper energy windows ([lowerLimit, upperLimit]) for SPECT
    # DEW/TEW scatter correction (see loadCorrections' SPECT scatter branch).
    # Only used when options.ScatterC is a list of 1 (DEW) or 2 (TEW)
    # per-window scatter estimates.
    eWin = np.empty(0, dtype = np.float32)
    eWinL = np.empty(0, dtype = np.float32)
    eWinU = np.empty(0, dtype = np.float32)
    vaimennus = np.empty(0, dtype = np.float32)
    SinM = np.empty(0, dtype = np.float32)
    SinDelayed = np.empty(0, dtype = np.float32)
    corrVector = np.empty(0, dtype = np.float32)
    normalization = np.empty(0, dtype = np.float32)
    # Normalization of the sensitivity image of list-mode data. Index-based data with a sinogram normalization: loadCorrections
    # stores the sinogram here and the lookup tables from the detector/ring pairs to its bins/planes in sensXY and sensZ (see
    # sinogramPairLookup in detcoord.py). Pair table (user input, sensXY empty): one value (a multiplier, like
    # options.normalization) for each ordered pair of the sensitivity image grid, det_per_ring^2 * rings^2 * nLayers^2 elements,
    # where det_per_ring = xSens.size / 2 / nLayers and rings = zSens.size / nLayers if options.xSens and options.zSens are given
    # and the scanner values otherwise. Index = a + b * det_per_ring + (ringA * rings + ringB) * det_per_ring^2 (an array of
    # shape [det_per_ring, det_per_ring, rings, rings] indexed (a, b, ringB, ringA), column-major order; with layers the layer pair (layerA * nLayers +
    # layerB) is the slowest dimension). Only the pairs of one orientation are read (a < b, or a == b and ringA < ringB), the
    # others are ignored. Pairs that must not count (e.g. both detectors on the same panel) are set to zero. A pair table is
    # needed to normalize the sensitivity image with xSens/zSens or custom detector coordinates, options.normalization has to
    # contain one value for each event then. Not supported with dynamic data or the CPU implementation
    normSens = np.empty(0, dtype = np.float32)
    sensXY = np.empty(0, dtype = np.uint32)
    sensZ = np.empty(0, dtype = np.uint32)
    sizeNormSens = 0
    sensBins = 0
    # Set by loadCorrections when the scatter has been normalized (normalize_scatter), so that another call with the same
    # options does not normalize it again
    scatterNormalized = False
    # Sinogram dimensions (Ndist, Nang, NSinos, TotSinos) of index-based data, saved by addProjector before they are collapsed
    _sinoDims = None
    scatter_components = np.array([True, True, False, False])
    normalization_options = np.array([True, True, True, True])
    pseudot = np.empty(0, dtype = np.uint32)
    # Set by addProjector: whether pseudot has been converted from the number of the pseudo rings to the positions of them
    pseudotPositions = False
    weights = np.empty(0, dtype = np.float32)
    weights_huber = np.empty(0, dtype = np.float32)
    tr_offsets = np.empty(0, dtype = np.uint32)
    a_L = np.empty(0, dtype = np.float32)
    fmh_weights = np.empty(0, dtype = np.float32)
    weighted_weights = np.empty(0, dtype = np.float32)
    weights_RDP = np.empty(0, dtype = np.float32)
    weights_quad = np.empty(0, dtype = np.float32)
    segment_table = np.empty(0, dtype = np.float32)
    eFOVIndices = np.empty(0, dtype = np.uint8)
    LL = np.empty(0, dtype = np.uint16)
    lambdaN = np.empty(0, dtype = np.float32)
    lambdaFiltered = np.empty(0, dtype = np.float32)
    lam_drama = np.empty(0, dtype = np.float32)
    alpha_PKMA = np.empty(0, dtype = np.float32)
    alphaPrecond = np.empty(0, dtype = np.float32)
    s = np.empty(0, dtype = np.float32)
    maskFP = np.empty(0, dtype = np.uint8)
    maskBP = np.empty(0, dtype = np.uint8)
    maskPrior = np.empty(0, dtype = np.uint8)
    gaussK = np.empty(0, dtype = np.float32)
    gaussianNLM = np.empty(0, dtype = np.float32)
    xy_index = np.empty(0, dtype=np.uint32)
    z_index = np.empty(0, dtype=np.uint16)
    tauCPFilt = 0.
    sigmaCP = 1.
    tauCP = 0.
    sigma2CP = None # Default (None): sigmaCP, resolved in addProjector
    thetaCP = 1.
    machine_name = ""
    fpath = ""
    filterWindow = "hamming"
    sampling_interpolation_method = "linear"
    arc_interpolation = "linear"
    scatterPath = ""
    DOI = 0.
    cryst_per_block = np.empty(0, dtype = np.uint32)
    cryst_per_block_axial = cryst_per_block
    transaxial_multip = 1
    blocks_per_ring = 1
    diameter = 0.
    flip_image = False
    use_machine = 0
    use_ASCII = False
    use_binary = False
    use_LMF = False
    use_root = False
    only_sinos = False
    only_reconstructions = False
    usingLinearizedData = False
    # As in MATLAB, False skips the algorithm/prior selection checks of reconstructions_main. OMEGAErrorCheck always runs
    # because it also derives values that the reconstruction needs.
    errorChecking = True
    no_data_load = False
    fill_sinogram_gaps = False
    # Gap filling (pseudo detectors) method: 'fillmissing' (interpolation along the radial and angular dimensions, averaged).
    # 'inpaint_nans' (MATLAB File Exchange) and 'fillmissing2' are not available in Python
    gap_filling_method = 'fillmissing'
    # Interpolation method used with fillmissing: 'linear', 'nearest', 'previous', 'next', 'pchip', 'spline' or 'makima'
    interpolation_method_fillmissing = 'linear'
    # Only used by inpaint_nans (not available in Python)
    interpolation_method_inpaint = 0
    ndist_side = 1
    store_raw_data = False
    sampling_raw = 1
    sampling = 1
    oneD_weights = False
    fmh_center_weight = 4.
    ring_difference_raw = None # Default (None): rings - 1 (as in MATLAB setMissingValues), resolved in addProjector
    ring_difference = 0
    obtain_trues = False
    reconstruct_trues = False
    store_scatter = False
    reconstruct_scatter = False
    store_randoms = False
    source = False
    weighted_center_weight = 2.
    offangle = 0.
    binning = 1
    sourceToCRot = 1.
    sourceToDetector = 1.
    nBed = 1
    TOF_FWHM = 0.
    TOF_width = 0.
    TOF_bins_used = 0 # 0 = resolved in addProjector: TOF_bins if TOF_bins > 1, otherwise 1 (same as MATLAB)
    span = 3
    cutoffFrequency = 1.
    normalFilterSigma = 0.25
    useZeroPadding = False
    oOffsetX = 0.
    oOffsetY = 0.
    oOffsetZ = 0.
    FOVa_x = 0.
    FOVa_y = 0.
    axial_fov = 0.
    FOVxOrig = 0.
    FOVyOrig = 0.
    axialFOVOrig = 0.
    tot_time = float("inf")
    start = 0.
    end = tot_time
    compute_normalization = False
    normalization_phantom_radius = float("inf")
    normalization_fit_cylinder = True
    normalization_attenuation = 0.
    normalization_scatter_correction = False
    # PET: if True, the user normalization file is used (options.normalization_datafile, or a file dialog if it is empty) and the
    # default normalization .mat file is not searched. If False, the default normalization .mat file is used and an error is
    # raised if it is not found; no dialog is shown. A prefilled options.normalization is used in either case.
    use_user_normalization = False
    # Path of the user normalization data file (.nrm, .n, .ptd, .mat, .npy or .npz) used when the normalization is not
    # given in options.normalization. Setting it while use_user_normalization is False is an error (SPECT excluded: there the
    # file is used regardless of the flag). If empty and use_user_normalization is True, the user is prompted for the file.
    normalization_datafile = ''
    # Exponent n of the transaxial LOR length factor D^(-n) of the Siemens Biograph Vision normalization
    # (omegatomo.fileio.loadNormalizationBiograph), where D is the transaxial distance between the two detectors of the
    # LOR. The factor is empirical; it was validated against the Siemens reconstruction of measured Vision data. 0 = no
    # length factor. Requires the detector geometry (diameter, DOI, cr_p, blocks_per_ring, cryst_per_block, ...) to be set.
    visionLORLengthExponent = 2.
    arc_correction = False
    corrections_during_reconstruction = True
    ordinaryPoisson = None
    multiResolutionScale = .25
    eFOVSize: np.ndarray = np.zeros(3, dtype=np.float32)
    eFOVShift: np.ndarray = np.zeros(3, dtype=np.float32)
    name = ""
    voxel_radius = 1.
    scatter_variance_reduction = False
    normalize_scatter = False
    scatter_smoothing = False
    variance_reduction = False
    randoms_smoothing = False
    ringGaps = np.empty(0, dtype=np.int32)
    # Optional transaxial gaps (mm) inside a block (PET). 1-D array of cryst_per_block - 1 elements, element j is the
    # extra spacing inserted after crystal j (0-based) of every block, e.g. between coplanar sub-units of a module. The
    # block stays centered on its facet. Empty (default) or all zeros = no gaps. The detector ring is a regular polygon
    # with blocks_per_ring * transaxial_multip facets, with the block faces at diameter / 2 from the center.
    transaxialGaps = np.empty(0, dtype=np.float32)
    # Angle (degrees, counter-clockwise from the +x axis) of the normal of the first block (PET) of the regular-polygon
    # detector ring, i.e. where the first block is located in the image coordinate system. 0 (default) = the first block
    # is centered on the +x axis. Coordinate system: origin at the scanner center, z = scanner axis, +x = direction of
    # the image's first dimension (Nx, row direction), +y = direction of its second dimension (Ny, column direction);
    # angles are counter-clockwise, from +x towards +y. With 0 the center of block 0 is at (x, y) = (diameter / 2, 0)
    # (DOI added to the radius) and its crystals run towards +y. Applied before offangle (which only renumbers/rolls
    # the detectors) and before flip_image, so for a scanner whose first block is at angle A in the image frame
    # (e.g. a GATE model) firstBlockAngle = A and offangle = 0 give the exact detector positions in that frame.
    firstBlockAngle = 0.
    precompute_lor = False
    sigmaZ = -1.
    sigmaXY = -1.
    colL: float = 1. # Legacy uniform collimator hole length; used only to initialize colLxy/colLz
    colLxy: Optional[float] = None # Collimator hole length in the transaxial plane
    colLz: Optional[float] = None # Collimator hole length in the axial plane
    colR: float = 1. # Collimator hole radius
    colD: float = 1. # Distance from collimator hole center to detector surface
    colFxy: float = np.inf # Collimator focal distance, XY plane
    colFz: float = np.inf # Collimator focal distance, Z direction
    iR: float = 1. # Detector intrinsic resolution
    implementation = 2
    rotateAttImage = 0.
    flipAttImageXY = False
    flipAttImageZ = False
    # NSinos is redefined below (to 1); TotSinos is evaluated here against the
    # original NSinos = 0 default, so it is kept at 0 explicitly.
    TotSinos = 0
    V = np.empty(0, dtype = np.float32)
    uu = 0
    ub = 0
    det_w_pseudo = 0
    startAngle = 0.
    nHeads = 1
    angleIncrement = 0.
    flatFieldScaling = 1.
    CT_attenuation = True
    scatter_correction = 0
    subtract_scatter = True
    # Single scatter simulation (SSS) based PET scatter correction (see
    # omegatomo.reconstruction.scatterSSS). computePETScatter enables it in
    # reconstructions_main and the output is always the scatter sinogram, an
    # additive term in counts that is applied by the usual correction
    # machinery (added during the reconstruction or subtracted as a
    # precorrection). subtract_scatter is therefore always used as True and
    # normalize_scatter, scatter_smoothing and scatter_variance_reduction as
    # False with it. The options are checked in _checkSSSOptions().
    computePETScatter = False   # master switch
    nScatterIter = 2            # number of reconstruct -> estimate -> rescale rounds
    scatterScale = 0            # 0 = one global tail least-squares factor, 1 = a separate factor per axial (direct) plane, smoothed
    coarseness_factor = 5       # only every coarseness_factor:th radial bin is simulated
    nbr = 12                    # number of scatter points is at most nbr**3
    ## Lowest attenuation coefficient (1/mm) accepted as scattering material.
    # 0 lets computeRawSSS use its default (1e-3 1/mm: safely below any tissue, well above air).
    mu_limit = 0.
    ## Radius (mm) of the morphological opening that removes thin structures (the patient bed) from the attenuation
    # image used for the scatter-tail MASK only (the scatter simulation keeps the full attenuation image). 0 = off:
    # the tail mask is built from the full attenuation image.
    sssMaskOpening = 6.
    ## Exponent p of the energy-dependent detection efficiency (511/E)**p, relative to 511 keV, that multiplies the
    # energy-window acceptance of every photon in the SSS (the photopeak efficiency rises at lower energy). 0 = off.
    sssDetEffExponent = 0.
    ## Optional attenuation image used only for the scatter-tail mask (e.g. the mu-map without the bed), same number
    # of voxels as vaimennus. Takes precedence over sssMaskOpening.
    sssMaskAttenuation = None
    ## Optional double scatter simulation (Watson, Hu and Zhou, IEEE TRPMS 4(5):570-584, 2020).
    # Adds the second order scatter on top of the single scatter. Off by default: it costs roughly
    # nDSSpairs times the single scatter combine step.
    useDSS = False
    ## Scatter point pair multiplicity M of the double scatter sampling
    nDSSpairs = 8
    ## Place each scatter point at a deterministic pseudo-random position inside its grid cell instead of the
    # cell center (identical in MATLAB and Python). None means on when useDSS is True and off otherwise,
    # True/False overrides. The jitter removes the angular artifact that the regular scatter point grid causes
    # in the double scatter (all point pair directions are lattice vectors).
    scatterPointJitter = None
    ## Scatter point separation (mm) below which the 1/R^2 between the two scatter points is
    # replaced by its analytic radial average (Watson et al. 2020, eqs 3-5)
    DSSRs = 25.
    ## Angle and plane step of the double scatter LOR grid: the double scatter is evaluated on every DSSAngleStep:th
    # angle and every DSSPlaneStep:th plane of each segment and interpolated in between (1 = every angle/plane, the
    # radial dimension is never thinned)
    DSSAngleStep = 4
    DSSPlaneStep = 4
    ## Optional user-given scatter efficiency (see omegatomo.reconstruction.scatterSSS._sssEfficiency). None or empty
    # means the plane-averaged normalization. Otherwise it is used as it is: NSinos values (one per sinogram plane)
    # or at least Ndist*Nang*NSinos values (one per LOR).
    sssEfficiency = None
    ## Optional file for the SSS scatter estimate (a str or a path, .mat or .npz). If not empty, the estimate is saved to
    # this file when it has been computed and loaded from it when the file exists, so that further reconstructions of the
    # same data do not compute it again. The file also stores the sums of the data and the scatter settings, and a file that
    # was computed from other data or with other scatter settings is rejected (see
    # omegatomo.reconstruction.scatterSSS.computePETScatterEstimate). Empty = off.
    sssEstimateFile = ''
    ## Lower energy discriminator level (keV)
    E_LLD = 350.
    ## Upper energy discriminator level (keV)
    E_UHD = 650.
    Delta_E = 0.                # detector energy resolution FWHM (keV); MUST be set by the user
    useCUDA = False
    useCPU = False
    NxFull = 1
    NyFull = 1
    NzFull = 1
    beta_drama = 0.
    alpha_drama = 0.
    beta0_drama = 0.
    beta = 0.
    beta_temporal = 0.
    rho_PKMA = .45
    delta_PKMA = 100.
    delta2_PKMA = 100.
    empty_weight = False
    projector_type = 11
    CT = False
    PET = False
    SPECT = False
    saveSens = True
    use_raw_data = 0
    dPitchX = 0.
    dPitchY = 0.
    subsets = 1
    subsetType = 8
    useMaskFP = False
    useMaskBP = False
    usePriorMask = False
    offsetCorrection = False
    # Apply the square root of the offset redundancy weights on both the forward and the backward projection (so that the operator is
    # sqrt(W) * A instead of A^T W). None (default) = automatic: enabled only for the linearised least-squares algorithms (LSQR, CGLS,
    # FISTA, FISTAL1, PDHG, PDHGL1, PDDY, SART, ASD_POCS, BB), True = force on (also for custom algorithms, in which case the measurement data
    # have to be weighted with applyOffsetSqrtWeights), False = the weights are applied only in the backprojection
    offsetSqrtWeights = None
    # The resolved offsetSqrtWeights, see _resolveOffsetSqrt. Do not set this directly
    offsetSqrt = False
    # Offset-detector FDK (offsetCorrection with FDK): half-width (mm, on the detector) of the transition region of the redundancy weights,
    # which are applied before the filtering together with the conjugate completion of the missing side of the detector. A value smaller than
    # the physical overlap is raised to it. See omegatomo.reconstruction.offsetfdk
    offsetFDKDelta = 30.
    # Internal (testing): the number of detector rows padded on the missing side by the offset FDK preprocessing, None = automatic
    offsetFDKPad = None
    tube_width_z = 0.
    tube_width_xy = 0.
    use_psf = False
    save_iter = False
    deblurring = False
    use_64bit_atomics = False
    use_32bit_atomics = False
    n_rays_transaxial = 1
    n_rays_axial = 1
    RDPIncludeCorners = False
    ## Mean subtraction for projector type 5 (FP and BP, respectively), before computing the
    # summed-area-table (integral) image sampled with hardware (texture) linear interpolation.
    # Depending on the geometry (e.g. detector pixels whose footprint is small compared to a
    # voxel) the limited interpolation precision of GPUs can cause noticeable errors; subtracting
    # the per-slice (FP) or per-projection (BP) mean before the integral image reduces these
    # errors, at a small extra cost. OFF by default.
    meanFP = False
    meanBP = False
    Niter = 4
    filteringIterations = 0
    nLayers = 1
    powerIterations = 20
    deviceNum = 0
    platform = 0
    derivativeType = 0
    enforcePositivity = True
    gradV1 = 0.5
    gradV2 = 2.5
    gradInitIter = None # Default (None): the number of subsets, resolved in addProjector
    gradLastIter = None # Default (None): gradInitIter, resolved in addProjector
    pitch = False
    compute_sensitivity_image = False
    listmode = 0
    nProjections = 1
    nProjectionsPerFrame = np.empty(0, dtype=np.int64)
    Ndist = 400
    Nang = 1
    NSinos = 1
    dL = 0
    epps = 1e-5
    cr_p = 0.
    cr_pz = 0.
    verbose = 1
    partitions = 1
    Nt = 1
    randoms_correction = 0
    additionalCorrection = 0
    attenuation_correction = 0
    normalization_correction = 0
    global_correction_factor = 1.
    attenuation_datafile = ''
    attIncm = False
    # Folder of the CT DICOM series used to form the SPECT attenuation image (dialog if empty and no attenuation_datafile)
    fpathCT = ''
    # Photon energy (keV) used to convert the SPECT CT (HU) to attenuation coefficients
    keV = None
    # SPECT image grid for the CT resampling: dict with ImageSize, XWorldLimits, YWorldLimits and ZWorldLimits (set by loadProSpectaData)
    refSPECT = None
    rings = 0
    linear_multip = 0
    detectors = 0
    NxOrig = 1
    NyOrig = 1
    NzOrig = 1
    NxPrior = 1
    NyPrior = 1
    NzPrior = 1
    det_per_ring = 0
    h_ACOSEM = 2.
    U = 10000.
    Ndx = 1
    Ndy = 1
    Ndz = 1
    mean_type = 4
    TVsmoothing = 1e-2
    temporalTVsmoothing = 1e-2
    TV_use_anatomical = False
    TVtype = 1
    tau = 1e-8 # Tuning parameter of TV and APLS (same default as MATLAB)
    C = 1.
    SATVPhi = None # Default (None): 0 for TV types 4 and 6, 1 otherwise, resolved in addProjector
    FluxType = 1
    DiffusionType = 2
    eta = 1e-5
    APLSsmoothing = 1e-5
    Nlx = 1
    Nly = 1
    Nlz = 1
    TOF = False
    TOF_bins = 1
    NiterAD = 1
    sigma_x = 0
    w_sum = 1.
    RDP_gamma = 1.
    ## Scaling value of the Geman-McClure potential, i.e. the delta of NLGM. Differences much larger
    # than this are ignored by the prior. It also scales the overall strength, as the slope at small
    # differences is 2 / GM_delta^2
    GM_delta = 1.
    NLMsigma = 1.
    NLAdaptiveConstant = 1e-5
    TimeStepAD = 1.
    KAD = 1.
    huber_delta = 1.
    NLM_use_anatomical = False
    NLAdaptive = False
    ## Include the reference voxel itself in the NLM neighborhood with the largest of the weights,
    # as in the original NLM of Buades et al., instead of leaving it out of the sum entirely
    NLMaxWeight = False
    NLTV = False
    NLRD = False
    NLLange = False
    NLGGMRF = False
    ## Use the non-local Geman-McClure prior (NLGM)
    NLGM = False
    NLM_MRP = False
    med_no_norm = False
    alpha0TGV = 0.
    alpha1TGV = 0.
    useL2Ball = True
    useMAD = True
    # None means 'not set by the user'; resolved to a bool in _resolveUseImages (called from addProjector),
    # mirroring MATLAB setMissingValues: False for projector_type 6 (and on macOS), True otherwise
    useImages = None
    useHalf = False # When true, computations are performed with FP16 precision instead of FP32
    useEFOV = False
    useExtrapolation = False
    useInpaint = False  # MATLAB-only, experimental (unofficial) feature; not supported in Python, see CTEFOVCorrection
    # Note: CTAttenuation (no underscore) is NOT a user-facing default here. It is an internal,
    # derived mirror of CT_attenuation (see the `CT_attenuation` default above), set in exactly
    # one place (initProjector, in init.py) once the projector is constructed. Do not set
    # CTAttenuation directly; set CT_attenuation instead.
    flat = 0.
    use2DTGV = False
    hyperbolicDelta = 1.
    relaxationScaling = False
    computeRelaxationParameters = False
    PDAdaptiveType = 0
    # CT only: use the penalized weighted least squares (PWLS) data term 1/2 ||W^(1/2) (A x - l)||^2 with PDHG and PDDY, where
    # l = log(I0 / y) are the linearized data. The weights are the estimated measured counts, w = y^2 / (y + PWLSElectronicNoise),
    # y = I0 * exp(-l), with I0 = options.flat. Needs the diagonal measurement preconditioner (precondTypeMeas[0]) or none
    PWLS = False
    # Electronic noise variance (in squared counts, same units as the raw data) of the PWLS weights. 0 gives w = y
    PWLSElectronicNoise = 0.
    # Number of iterations, after the first one, at whose start the curvature preconditioner (image preconditioner type 6,
    # precondTypeImage[6], or SPS) is recomputed from the current estimate. Affects only CT with the algorithms that use the
    # nonlinear (Beer-Lambert) count model (e.g. PKMA, MBSREM, SPS). 0 means that the preconditioner is computed only once
    # from the initial image. Not used with largeDim or stochastic subsets
    curvatureRefresh = 0
    # Projector type 6: number of entries of the per-view geometry arrays, set in transferData
    geomViews6 = 0
    storeFP = False
    nRowsD = Ndist
    nColsD = Nang
    Nf = 0
    tube_radius = None # Default (None): sqrt(2) * (cr_pz / 2), resolved in addProjector
    OSEM = False
    LSQR = False
    CGLS = False
    SART = False
    FISTA = False
    FISTAL1 = False
    MRAMLA = False
    RAMLA = False
    ROSEM = False
    RBI = False
    DRAMA = False
    COSEM = False
    ECOSEM = False
    ACOSEM = False
    OSL_OSEM = False
    MBSREM = False
    BSREM = False
    ROSEM_MAP = False
    OSL_RBI = False
    OSL_COSEM = 0
    PKMA = False
    SPS = False
    PDHG = False
    PDHGKL = False
    PDHGL1 = False
    PDDY = False
    ASD_POCS = False
    FDK = False
    SAGA = False
    BB = False
    MRP = False
    quad = False
    Huber = False
    L = False
    FMH = False
    weighted_mean = False
    TV = False
    hyperbolic = False
    AD = False
    APLS = False
    TGV = False
    NLM = False
    RDP = False
    GGMRF = False
    ProxTV = False
    temporalTV = False
    temporal_smoothness = False
    MAP = False
    custom = False
    Vmax = 0.
    bmax = 0.
    bmin = 0.
    dSizeZBP = 0.
    dSizeXBP = 0.
    inffi = 0
    headerDir = ''
    deblur_iterations = 0
    g_dim_x = 0
    g_dim_y = 0
    g_dim_z = 0
    global_factor = 1.
    GGMRF_p = 0.
    GGMRF_q = 0.
    GGMRF_c = 0.
    orthTransaxial = False
    orthAxial = False
    referenceImage = ''
    APLS_ref_image = ''
    TV_referenceImage = ''
    NLM_referenceImage = ''
    RDP_referenceImage = ''
    useMultiResolutionVolumes = False
    nMultiVolumes = 0
    extrapLength = None
    # Per-direction override of extrapLength, used by CTEFOVCorrection. None
    # means "not specified", i.e. fall back to extrapLength (and, failing
    # that, the hard-coded default).
    extrapLengthAxial = None
    extrapLengthTransaxial = None
    axialExtrapolation = False
    transaxialExtrapolation = False
    useExtrapolationWeighting = False
    transaxialEFOV = False
    axialEFOV = False
    eFOVLength = None
    # Per-direction override of eFOVLength, used by CTEFOVCorrection. None
    # means "not specified"; the shared eFOVLength remains the fallback for
    # either direction.
    eFOVLengthAxial = None
    eFOVLengthTransaxial = None
    NLM_gauss = 2.
    TOF_noise_FWHM = -1. # Negative = use TOF_FWHM, 0 = no added noise
    TOF_offset = 0.
    gFSize = None
    trans = False
    subset = 0
    timestep = 0
    largeDim = False
    # Number of z-subvolumes. With largeDim the image is streamed in this many subvolumes. Without largeDim a value
    # above 1 divides the forward projection of projector types 1 (with images), 4 and 5 into this many z-slabs (CT without PSF, CUDA, HIP and
    # OpenCL, type 5 not with OpenCL), which can be faster for large volumes with a small change in the results. 0 (default) = not set:
    # 32 subvolumes with largeDim (at most the number of slices), no z-slabs without largeDim. With largeDim the value must otherwise
    # be above 1. Without largeDim 0 and 1 are off
    nChunks = 0
    loadTOF = True
    # True if the randoms/scatter term (SinDelayed) is TOF-resolved, i.e. it has the size and order of the TOF measurements.
    # Set automatically when TOF-resolved scatter data is input with corrections during reconstruction (see loadCorrections)
    randomsTOF = False
    useAF = False
    # Use single precision for the SPECT scatter-window (DEW/TEW) data; the MATLAB default is True
    useSingles = True
    useTorch = False
    # Row-major (C-ordered) operator output, available with PyTorch (CUDA), CuPy and PyOpenCL (not ArrayFire or Metal/MPS).
    # If True, forwardProject/backwardProject (and options * f, options.T() * y) return row-major arrays, the
    # sinogram/projection data as an (nRowsD, nColsD, number of projections[, TOF bins]) array and the image as an
    # (Nx, Ny, Nz) array, indexed y[i, j, k] and f[x, y, z]. Multi-volume images are a list. Row-major is also the format
    # that PyTorch itself uses. Measurements that are not a full sinogram/projection set (list-mode data, subsets > 1
    # with subsetType < 8) stay flat vectors.
    # If False, the output is a flat, Fortran-ordered vector (x/rows varying fastest).
    # None (default) is automatic: True when useTorch is True, False otherwise.
    # Input can always be either such a flat vector or a multidimensional tensor/array
    useRowMajor = None
    useCuPy = False
    useMetal = False
    dualLayerSubmodule = False
    storeResidual = False
    useFDKWeights = True
    # If true, the measurements of the backprojection of projector type 4 (CT) are stored as a 2D layered texture (one layer per
    # projection) instead of a 3D texture. The results are identical, but the backprojection is faster. With projector type 5 the
    # integral image of the projections is stored the same way (one layer per projection); not used with the curved detector of
    # helical CT. Switched off automatically if a subset has more projections than the device supports layers (usually 2048),
    # with Metal and when buffers are used instead of textures. Default is true.
    useLayeredBP = True
    # If true, the integral images of the forward projection of projector type 5 are stored as 2D layered textures (one layer per
    # image slice) instead of 3D textures. The results are identical, but the forward projection is faster. Switched off
    # automatically if the volume has more slices in the x- or y-direction than the device supports layers (usually 2048), with
    # Metal and when buffers are used instead of textures. Default is true.
    useLayeredFP = True
    # Number of detector columns computed by each thread in the forward projection of projector type 5. The footprint of the first
    # column is reused for the others, which makes the forward projection faster. This is exact only when the detector columns are
    # parallel to the z-axis and the detector rows are perpendicular to it, i.e. when the detector panel is not tilted or rotated in
    # its plane. With such panels (for example a non-zero pitchRoll or custom direction vectors) values larger than 1 are
    # approximate: the error is about 0.1 % for rotations of a few milliradians and about 2 % at 10 degrees. Use 1 in such cases,
    # the forward projection is then about 1.6 times slower. A flipped column direction is handled exactly with any value.
    # Default is 8.
    NVOXELSFP = 8
    # Number of voxels in the axial (z) direction computed by each thread in the backprojection of projector type 5. Two of the four
    # integral image values of the previous voxel are reused, which makes the backprojection about two times faster. This is exact when
    # the detector panel is not tilted or rotated in its plane. With such panels (for example a non-zero pitchRoll or custom direction
    # vectors) values larger than 1 are approximate: for rotations of a few milliradians the effect on the reconstruction is below 0.1 %,
    # but the error grows linearly with the rotation and with this value. Use 1 if the panel is rotated by more than about half a degree.
    # The curved detector of helical CT always uses 1. Default is 8.
    NVOXELS5 = 8
    useIndexBasedReconstruction = False
    trIndex = np.empty(0, dtype = np.uint16)
    axIndex = np.empty(0, dtype = np.uint16)
    POCS_alpha = 0.2
    POCS_rMax = 0.95
    POCS_alphaRed = 0.95
    POCSepps = 1e-4
    POCS_NgradIter = 20
    FISTA_acceleration = False
    RDP_use_anatomical = False
    nRays = 1
    flipImageX = False
    flipImageY = False
    flipImageZ = False
    rayShiftsDetector: npt.NDArray[np.float32] = np.empty(0, dtype=np.float32)
    rayShiftsSource: npt.NDArray[np.float32] = np.empty(0, dtype=np.float32)
    DetectorVector: npt.NDArray[np.uint32] = np.empty(0, dtype=np.uint32)
    CORtoDetectorSurface: float = 0 # Detector swivel radius
    swivelAngles: npt.NDArray[np.float32] = np.empty(0, dtype = np.float32)
    coneOfResponseStdCoeffA = -1
    coneOfResponseStdCoeffB = -1
    coneOfResponseStdCoeffC = -1
    ellipseCenterX = 0.
    ellipseCenterY = 0.
    ellipseCenterZ = 0.
    ellipseRadiusX = 0.
    ellipseRadiusY = 0.
    ellipseRadiusZ = 0.
    ellipsePower = np.inf
    ellipseCenterOffsetApplied = False
    ellipseParametersDerived = False
    FISTAType = 0
    normZ = 1
    maskFPZ = 1
    maskBPZ = 1
    stochasticSubsetSelection = False
    useTotLength = True
    TOFIndices = np.empty(0, dtype = np.uint8)
    useParallelBeam = False
    builtin = True
    # None: not set by the user, the measurement data is precorrected when corrections_during_reconstruction is False
    # (as in MATLAB). An explicit False keeps the input data uncorrected (for data that has already been corrected)
    precorrect = None
    seed = -1
    useHelical = False
    helicalRadius = 0.
    useParkerWeights = False
    # When True (default) the built-in reconstruction works on a private copy of the options, so
    # the same options object can be reused for further reconstructions. When False the options
    # object is modified in place: host memory use is lower (replaced input arrays can be freed
    # during the reconstruction) but the object must not be reused for another reconstruction.
    keepOptionsUnchanged = True
    projectorAdded = False
    projectorInitialized = False
    local_size = -1
    # Compute the spatial prior/regularization only every regEveryIter-th (sub)iteration. 1 (or less)
    # computes it every time (default); the first and last iteration are always computed.
    regEveryIter = 1
    # Optimize PDHG/PKMA/MBSREM/BSREM in specific cases by fusing the image-domain update into the
    # backprojection kernel. Only specific configurations are supported (see checkFastPDHG in
    # functions.hpp); set this to False to explicitly disable fastPDHG, mirroring MATLAB/Octave's
    # options.fastPDHG = false.
    fastPDHG = True
    # Detector coordinates of the sensitivity image of list-mode data, for systems that the scanner settings (cylindrical rings)
    # cannot describe. xSens: x and y of all detectors of one transaxial ring (layers one after another, two values per detector,
    # det_per_ring = xSens.size / 2 / nLayers), zSens: axial coordinates (z) of the rings (rings = zSens.size / nLayers).
    # The sensitivity image is computed for all pairs of the product grid (every transaxial detector x every ring) with
    # every other. Pairs that are not measured are removed with options.normSens (the pair table), which is also needed for
    # the normalization correction of the sensitivity image with xSens and zSens
    xSens = np.empty(0, dtype = np.float32)
    zSens = np.empty(0, dtype = np.float32)
    sensitivityViewWeights = np.empty(0, dtype = np.float32)

    def __init__(self):
        # The defaults above are class attributes, i.e. the same ndarray/list/dict objects are
        # shared by every instance until an instance assigns the attribute. An element write such
        # as options.precondTypeMeas[1] = True would then modify the class default and thus leak
        # into every options object created later in the session. Give this instance its own copy
        # of each mutable default (first definition in the MRO wins, like normal attribute lookup).
        seen = set(vars(self))
        for klass in type(self).__mro__:
            if klass is object:
                continue
            for name, value in vars(klass).items():
                if name in seen or name.startswith('__'):
                    continue
                seen.add(name)
                if name not in _SHARED_CLASS_CONSTANTS and isinstance(value, (np.ndarray, list, dict)):
                    setattr(self, name, _copyValue(value))
        # C-struct
        self.param = self.parameters()

    def _isListModeCandidate(self):
        """True when custom [x;y;z] (or [x;y;z;z_det]) event coordinates were supplied whose
        size matches self.SinM, i.e. this call will take the "list-mode with custom
        coordinates" branch in addProjector() (as opposed to index-based reconstruction, which
        is instead signalled directly by self.useIndexBasedReconstruction). Factored out so the
        same detection can be evaluated once early -- to set self.listmode ahead of
        OMEGAErrorCheck(), which needs to know whether list-mode/index-based data is in play to
        correctly exempt it from sinogram-only checks -- and again later, unchanged, at the
        point where Nang/Ndist/NSinos/TotSinos are actually collapsed for list-mode data."""
        xList = isinstance(self.x, list)
        xSize = self.x[0].size if xList else self.x.size
        return (hasattr(self, 'x') or hasattr(self, 'y') or hasattr(self, 'z') or hasattr(self, 'z_det')) and xSize > 0 and \
            ((not isinstance(self.SinM, list) and (xSize / 2 == self.SinM.size or xSize / 6 == self.SinM.size)) or
             (not isinstance(self.SinM, list) and self.SinM.size == 0 and xSize >= 6) or
             (isinstance(self.x, list) and
              (self.x[0].size / 2 == self.SinM[0].size or
               self.x[0].size / 6 == self.SinM[0].size)))

    @staticmethod
    def _listModeValuesPerEvent(x):
        """The number of values per event of custom list-mode coordinates: 2 when x contains only the x-coordinates of the two
        detectors, as (N,2) or (2,N), with the y- and z-coordinates in options.y and options.z, and 6 otherwise (flattened or
        (6,N) [x1; y1; z1; x2; y2; z2])."""
        x = np.asarray(x)
        if x.ndim == 2 and (x.shape[1] == 2 or x.shape[0] == 2):
            return 2
        return 6

    def _listModeFrameCoordinates(self, uu):
        """The custom list-mode coordinates of time frame uu (self.x[uu], self.y[uu], self.z[uu]) as a (6,N) Fortran-ordered array
        [x1; y1; z1; x2; y2; z2]. Coordinates that are already in the 6 values per event layout are returned as such."""
        x = np.asarray(self.x[uu])
        if x.ndim == 2 and x.shape[1] == 2:
            y = np.asarray(self.y[uu])
            z = np.asarray(self.z[uu])
            return np.asfortranarray(np.vstack([x[:, 0], y[:, 0], z[:, 0], x[:, 1], y[:, 1], z[:, 1]]))
        if x.ndim == 2 and x.shape[0] == 2:
            y = np.asarray(self.y[uu])
            z = np.asarray(self.z[uu])
            return np.asfortranarray(np.vstack([x[0, :], y[0, :], z[0, :], x[1, :], y[1, :], z[1, :]]))
        return x

    def _flattenListModeYZ(self):
        """Concatenates per-frame lists of the y- and z-coordinates (custom list-mode coordinates) to arrays."""
        for name in ('y', 'z'):
            value = getattr(self, name)
            if isinstance(value, (list, tuple)):
                if len(value) > 0:
                    setattr(self, name, np.concatenate([np.asarray(t).flatten(order='F') for t in value]))
                else:
                    setattr(self, name, np.empty(0, dtype=np.float32))

    def _concatenateListModeFrames(self):
        """With one subset, per-frame lists of the list-mode coordinates (options.x, or options.trIndex and options.axIndex with
        index-based reconstruction) are concatenated to one array so that the rest of the setup sees arrays. This mirrors what
        formSubsetIndices does with multiple subsets. The number of events of each frame is stored in options.listmodeIndices
        before this is called. The TOF indices are concatenated later, after they have been validated."""
        if not self.listmode or self.subsets != 1:
            return
        if self.useIndexBasedReconstruction:
            for name in ('trIndex', 'axIndex'):
                value = getattr(self, name)
                if isinstance(value, (list, tuple)):
                    setattr(self, name, np.concatenate([np.asarray(t).flatten(order='F') for t in value]))
        elif isinstance(self.x, (list, tuple)):
            self.x = list(self.x)
            for uu in range(len(self.x)):
                self.x[uu] = self._listModeFrameCoordinates(uu)
            self.x = np.concatenate([t.flatten(order='F') for t in self.x])
            self._flattenListModeYZ()

    def _earlyFrameCount(self):
        """The number of timeframes, derived in the same way as self.Nt in addProjector(), for the checks that are done before
        self.Nt is set."""
        if isinstance(self.SinM, list) and self.SinM:
            return len(self.SinM)
        if isinstance(self.partitions, np.ndarray):
            return max(int(self.partitions.size), 1)
        return int(self.partitions)

    def _checkTOFCenter(self):
        """Raise an error if the TOF bin centers (TOFCenter, built here or supplied by the user) do not have the layout the
        exact-TOF GPU kernels require (general_opencl_functions.h, TOFInit): uniform spacing dw = TOFCenter[1] - TOFCenter[0]
        in the center-first order TOFCenter[b] = TOFCenter[0] + k_b * dw with k_b = (b + 1) / 2 for odd b and -b / 2 for even b
        (0-based b, i.e. k = 0, 1, -1, 2, -2, ...). The kernels return NaN for any other layout. Same tolerance as in the kernel."""
        if self.TOF_bins_used != self.TOF_bins or self.TOF_bins <= 1:
            return
        layout = ('TOFCenter must contain TOF_bins (%d) uniformly spaced bin centers (in mm along the LOR) in the center-first order '
                  'TOFCenter[b] = TOFCenter[0] + k_b * dw, b = 0 ... TOF_bins - 1, where dw = TOFCenter[1] - TOFCenter[0] is non-zero, '
                  'k_b = (b + 1) / 2 for odd b and k_b = -b / 2 for even b (k = 0, 1, -1, 2, -2, ...).' % self.TOF_bins)
        tc = np.asarray(self.TOFCenter, dtype=np.float64).ravel()
        if tc.size != self.TOF_bins:
            raise ValueError('TOFCenter has %d elements, but TOF_bins is %d. %s' % (tc.size, self.TOF_bins, layout))
        dw = tc[1] - tc[0]
        b = np.arange(tc.size)
        k = np.where(b % 2 == 1, (b + 1) // 2, -(b // 2))
        bad = np.flatnonzero(~(np.abs(tc - (tc[0] + dw * k)) <= 1e-3 * abs(dw)))
        if dw == 0 or not np.all(np.isfinite(tc)) or bad.size > 0:
            first = '' if bad.size == 0 else ' The first bin that deviates is b = %d (TOFCenter[%d] = %g, expected %g).' % (bad[0], bad[0], tc[bad[0]], tc[0] + dw * k[bad[0]])
            raise ValueError('Invalid TOFCenter.%s %s' % (first, layout))

    def _normalizeDetectorIndices(self, name, value):
        """Validate one set of index-based detector indices (options.trIndex or options.axIndex) of a single timeframe.

        Accepted layouts: a (2, N) array (the two detector indices of each event in the two rows, the layout returned by the
        loaders), a (2, N, Nt) array (dynamic data stacked along the third dimension), or a flat array of even length 2N with
        the layout [det1_ev0, det2_ev0, det1_ev1, det2_ev1, ...], i.e. the (2, N) array flattened in column-major (Fortran)
        order. Anything else, such as an (N, 2) array, is rejected since it would be silently misread as 2N events. The values
        must be integers that fit in uint16 (0 ... 65535); they are returned cast to uint16.

        Returns the validated (uint16) array and the number of events it contains."""
        arr = np.asarray(value)
        if arr.dtype.kind not in 'ui':
            raise ValueError(f'options.{name} must contain integer detector indices, but its data type is {arr.dtype}!')
        if arr.ndim == 1:
            if arr.size % 2 != 0:
                raise ValueError(f'options.{name} is a flat array of {arr.size} elements, but it must contain two detector indices per event '
                                 f'(an even number of elements, layout [det1_ev0, det2_ev0, det1_ev1, ...])! Expected shape is (2, N).')
            nEvents = arr.size // 2
        elif arr.ndim == 2 and arr.shape[0] == 2:
            nEvents = arr.shape[1]
        elif arr.ndim == 3 and arr.shape[0] == 2:
            nEvents = arr.shape[1] * arr.shape[2]
        else:
            raise ValueError(f'options.{name} has the shape {tuple(arr.shape)}, but the expected shape is (2, N), i.e. the two detector indices of '
                             f'each of the N events in the two rows (alternatively a flat array of length 2N with the layout '
                             f'[det1_ev0, det2_ev0, det1_ev1, ...]). Transpose the array if it is (N, 2).')
        if arr.dtype != np.uint16 and arr.size > 0:
            if arr.dtype.kind == 'i' and arr.min() < 0:
                raise ValueError(f'options.{name} contains negative detector indices (minimum {arr.min()})!')
            if arr.max() > np.iinfo(np.uint16).max:
                raise ValueError(f'options.{name} contains detector indices that do not fit in uint16 (maximum {arr.max()}, limit 65535)!')
            arr = arr.astype(np.uint16)
        return arr, nEvents

    def _checkIndexBasedInputs(self):
        """Validate the index-based inputs: the shape, data type and number of events of options.trIndex and options.axIndex
        (and of options.TOFIndices when TOF is used). For dynamic data the indices are lists with one element per timeframe.
        The (possibly uint16-cast) arrays are stored back to options.trIndex and options.axIndex."""
        trList = isinstance(self.trIndex, (list, tuple))
        axList = isinstance(self.axIndex, (list, tuple))
        if trList != axList:
            raise ValueError('options.trIndex and options.axIndex must either both be lists (dynamic data, one element per timeframe) or both be arrays!')
        trFrames = list(self.trIndex) if trList else [self.trIndex]
        axFrames = list(self.axIndex) if axList else [self.axIndex]
        if len(trFrames) != len(axFrames):
            raise ValueError(f'options.trIndex has {len(trFrames)} timeframes, but options.axIndex has {len(axFrames)}!')
        counts = []
        for kk in range(len(trFrames)):
            suffix = f' (timeframe {kk + 1})' if trList else ''
            trFrames[kk], nTr = self._normalizeDetectorIndices('trIndex', trFrames[kk])
            axFrames[kk], nAx = self._normalizeDetectorIndices('axIndex', axFrames[kk])
            if nTr != nAx:
                raise ValueError(f'options.trIndex and options.axIndex must contain the same number of events, but trIndex has {nTr} and axIndex has {nAx}{suffix}!')
            counts.append(nTr)
        if trList:
            self.trIndex = trFrames
            self.axIndex = axFrames
        else:
            self.trIndex = trFrames[0]
            self.axIndex = axFrames[0]
        if self.TOF_bins > 1 and self.projector_type in (1, 11, 2, 22, 12, 21, 23, 32, 24, 42, 3, 33, 13, 31, 4, 14, 41, 44, 34, 43):
            if isinstance(self.TOFIndices, (list, tuple)):
                tofCounts = [np.size(t) for t in self.TOFIndices]
                if len(tofCounts) != len(counts) and len(counts) > 1:
                    raise ValueError(f'options.TOFIndices has {len(tofCounts)} timeframes, but the index-based data has {len(counts)}!')
                if len(counts) == 1:
                    tofCounts = [sum(tofCounts)]
            elif len(counts) > 1:
                raise ValueError('With dynamic index-based data (trIndex/axIndex given as lists, one element per time frame), options.TOFIndices must also be a list with one element per time frame.')
            else:
                tofCounts = [np.size(self.TOFIndices)]
            for kk in range(len(counts)):
                if tofCounts[kk] != counts[kk]:
                    suffix = f' in timeframe {kk + 1}' if len(counts) > 1 else ''
                    raise ValueError(f'The number of TOF indices (options.TOFIndices, {tofCounts[kk]}) does not correspond to the number of events ({counts[kk]}){suffix}!')

    def _checkListModeScatter(self):
        """Validate the scatter (options.ScatterC) of list-mode and index-based PET data with scatter_correction and subtract_scatter,
        which is used as the additive term of each event: one finite, non-negative value per event, in the order of the events
        (options.trIndex/axIndex, or the custom coordinates) before the subsets, in measured counts expected for the LOR of the event
        (in the TOF bin of the event with TOF data). Called once, from OMEGAErrorCheck, after the index-based inputs have been checked."""
        if (not self.listmode or self.CT or self.SPECT or not self.scatter_correction or not self.subtract_scatter
                or self.reconstruct_trues or self.reconstruct_scatter):
            return
        if (self.Nt > 1 or self._earlyFrameCount() > 1 or (isinstance(self.trIndex, (list, tuple)) and len(self.trIndex) > 1)
                or (isinstance(self.SinM, (list, tuple)) and len(self.SinM) > 1)):
            raise ValueError('Scatter correction (options.ScatterC) is not supported with dynamic list-mode and index-based data! '
                             'Use a single time frame or disable the scatter correction.')
        if not self.corrections_during_reconstruction or not (self.corrections_during_reconstruction if self.ordinaryPoisson is None else self.ordinaryPoisson):
            raise ValueError('Scatter correction of list-mode and index-based data is the additive term of each event and needs corrections '
                             'during the reconstruction (options.corrections_during_reconstruction = True and ordinary Poisson algorithm, '
                             'i.e. not PDHG, FISTA, LSQR, CGLS, ...); subtracting the scatter from the events (precorrection) is not possible!')
        if self.largeDim:
            raise ValueError('Scatter correction of list-mode and index-based data is not supported with largeDim!')
        if self.scatter_smoothing:
            raise ValueError('Scatter smoothing is a sinogram operation and cannot be used with list-mode and index-based data! '
                             'Smooth the scatter before inputting it as a value for each event.')
        if self.useIndexBasedReconstruction:
            frames = list(self.trIndex) if isinstance(self.trIndex, (list, tuple)) else [self.trIndex]
            nEvents = sum(np.size(t) // 2 for t in frames)
        else:
            frames = list(self.SinM) if isinstance(self.SinM, (list, tuple)) else [self.SinM]
            nEvents = sum(np.size(t) for t in frames)
        tofBins = self.TOF_bins > 1
        units = ('one value per event, in the order of the events (options.trIndex and options.axIndex, or the custom coordinates), '
                 'as the measured counts expected for the LOR of the event%s over the frame, i.e. the additive term s of the model '
                 'n * (A x) + s, with no division by the normalization, the attenuation%s' %
                 (' in the TOF bin of the event' if tofBins else '', ', the number of TOF bins or the number of LORs in a bin' if tofBins else ' or the number of LORs in a bin'))
        if isinstance(self.ScatterC, (list, tuple)):
            raise ValueError('For list-mode and index-based data options.ScatterC must be a single array of %d elements: %s!' % (nEvents, units))
        scatter = np.asarray(self.ScatterC)
        if scatter.size != nEvents:
            raise ValueError('The scatter (options.ScatterC) has %d elements, but the number of events is %d! It must contain %s!' %
                             (scatter.size, nEvents, units))
        if scatter.dtype.kind not in 'fiu':
            raise ValueError('The scatter (options.ScatterC) must be a numeric array, but its data type is %s!' % scatter.dtype)
        lo = scatter.min()
        hi = scatter.max()
        if not (np.isfinite(lo) and np.isfinite(hi)):
            raise ValueError('The scatter (options.ScatterC) contains NaN or infinite values! It must contain %s!' % units)
        if lo < 0:
            raise ValueError('The scatter (options.ScatterC) contains negative values (minimum %g)! It must contain %s!' % (lo, units))

    def _pairTableUser(self):
        """True when a pair table was input (options.normSens without the lookup tables options.sensXY, which loadCorrections stores
        together with the normalization sinogram of index-based data), i.e. the sensitivity image uses the full pair table mode."""
        return np.size(self.normSens) > 0 and np.size(self.sensXY) == 0

    def _listModeEventCount(self):
        """The number of events of list-mode (custom coordinates) or index-based data, all time frames."""
        if self.useIndexBasedReconstruction:
            frames = list(self.trIndex) if isinstance(self.trIndex, (list, tuple)) else [self.trIndex]
            return sum(np.size(t) // 2 for t in frames)
        frames = list(self.SinM) if isinstance(self.SinM, (list, tuple)) else [self.SinM]
        nEvents = sum(np.size(t) for t in frames)
        if nEvents == 0:
            xFrames = list(self.x) if isinstance(self.x, (list, tuple)) else [self.x]
            nEvents = sum(np.size(t) // 6 for t in xFrames)
        return nEvents

    def _checkNormSensTable(self):
        """Check the normalization of the sensitivity image of list-mode data (called when normalization_correction and
        compute_sensitivity_image are used). The normalization of all detector pairs is either the normalization sinogram of
        index-based data, which is looked up for each pair (loadCorrections), or a pair table, options.normSens: one value (a
        multiplier, like options.normalization) for each ordered pair of the sensitivity image grid, det_per_ring^2 * rings^2 *
        nLayers^2 elements. The counts are taken from options.xSens and options.zSens, if they are given (they replace the scanner
        coordinates, det_per_ring = xSens.size / 2 / nLayers and rings = zSens.size / nLayers), and otherwise from the scanner
        (options.det_per_ring and options.rings). A pair table is needed with custom detector coordinates and with xSens and zSens,
        since the detector pairs of a sinogram are not known then. With a pair table options.normalization has to be one value
        for each event (the table is not used to derive it)."""
        nLayers = int(self.nLayers)
        userCoord = np.size(self.xSens) > 0 and np.size(self.zSens) > 0
        if userCoord:
            nX = np.size(self.xSens)
            nZ = np.size(self.zSens)
            if nX % (2 * nLayers) != 0 or nZ % nLayers != 0:
                raise ValueError('options.xSens (%d elements) has to contain two values (x and y) for each detector of all %d layer(s) and '
                                 'options.zSens (%d elements) one value for each ring of all layers!' % (nX, nLayers, nZ))
            detPerRing = nX // 2 // nLayers
            rings = nZ // nLayers
            origin = 'from options.xSens and options.zSens'
        else:
            detPerRing = int(self.det_per_ring)
            rings = int(self.rings)
            origin = 'of the scanner (set options.xSens and options.zSens for a system that is not described by the scanner settings)'
        expected = detPerRing * detPerRing * rings * rings * nLayers * nLayers
        formula = ('det_per_ring^2 * rings^2 * nLayers^2 = %d^2 * %d^2 * %d^2 = %d elements (%s)' %
                   (detPerRing, rings, nLayers, expected, origin))
        layout = ('with the index a + b * det_per_ring + (ringA * rings + ringB) * det_per_ring^2 for the detectors a, b and the rings ringA, '
                  'ringB (column-major order, i.e. an array [det_per_ring, det_per_ring, rings, rings] indexed (a, b, ringB, ringA); with several layers the layer '
                  'combinations (layerA * nLayers + layerB) follow as the slowest dimension)')
        if not self._pairTableUser():
            if userCoord or not self.useIndexBasedReconstruction:
                raise ValueError('Normalization correction in the sensitivity image of list-mode data with custom detector coordinates or user-input '
                                 'sensitivity image coordinates (options.xSens and options.zSens) needs options.normSens, the normalization of '
                                 'all ordered detector/ring pairs: %s %s. Only the pairs of one orientation are read (detector a < b, or '
                                 'a == b and ringA < ringB). Alternatively disable the normalization correction.' % (formula, layout))
            return
        table = np.asarray(self.normSens)
        if table.dtype.kind not in 'fiu':
            raise ValueError('options.normSens must be a numeric array, but its data type is %s!' % table.dtype)
        if table.size != expected:
            raise ValueError('options.normSens has %d elements, but the pair normalization table must have %s %s!' % (table.size, formula, layout))
        lo = table.min()
        hi = table.max()
        if not (np.isfinite(lo) and np.isfinite(hi)):
            raise ValueError('options.normSens (the pair normalization table) contains NaN or infinite values!')
        if lo < 0:
            raise ValueError('options.normSens (the pair normalization table) contains negative values (minimum %g)!' % lo)
        if np.size(self.normalization) > 0:
            nEvents = self._listModeEventCount()
            if np.size(self.normalization) != nEvents:
                raise ValueError('With a pair normalization table (options.normSens) options.normalization has to contain one value for each '
                                 'event (%d elements), but it has %d elements! The table is used only in the sensitivity image, a sinogram '
                                 'normalization is not converted to the events.' % (nEvents, np.size(self.normalization)))

    def _tileCTNormalization(self):
        """Checks the size of the CT normalization and tiles it to all projections. The CT normalization is a multiplicative
        factor of each measurement: one map of the detector (nRowsD * nColsD elements, used for every projection) or one value
        for each measurement (nRowsD * nColsD * nProjections elements, x fastest). The result is a flat float32 vector with
        one value for each measurement. Any other size (also an empty array) is an error: the CT normalization is not loaded
        from a file."""
        normalization = np.asarray(self.normalization)
        nDet = int(self.nRowsD) * int(self.nColsD)
        nProj = int(self.nProjections)
        if normalization.size <= 1:
            raise ValueError('CT normalization correction is selected (options.normalization_correction = True), but options.normalization '
                             'is empty. The CT normalization is not loaded from a file, input it as an array of the detector size '
                             f'[{self.nRowsD} {self.nColsD}] or the size of all projections [{self.nRowsD} {self.nColsD} {self.nProjections}].')
        if normalization.size == nDet * nProj:
            self.normalization = np.ascontiguousarray(normalization.ravel('F'), dtype=np.float32)
        elif normalization.size == nDet:
            self.normalization = np.ascontiguousarray(np.tile(normalization.ravel('F'), nProj), dtype=np.float32)
        else:
            raise ValueError(f'Incorrect size for the CT normalization (options.normalization)! Must be the size of the detector '
                             f'[{self.nRowsD} {self.nColsD}] (used for every projection) or the size of all projections '
                             f'[{self.nRowsD} {self.nColsD} {self.nProjections}], but it has {normalization.size} elements.')

    def _resolveUseImages(self):
        # MATLAB setMissingValues: useImages defaults to false for projector_type 6 (rotation-based SPECT)
        # and on macOS, true otherwise. A value set by the user is kept as is.
        if self.useImages is None:
            import sys
            self.useImages = not (self.projector_type == 6 or sys.platform == 'darwin')
        else:
            self.useImages = bool(self.useImages)

    def _slabSettingsMessage(self):
        """The settings message about the number of image subvolumes (largeDim) or forward projection z-slabs (nChunks above one),
        or None if nothing is printed. Mirrors the decision in reconstructionAF.h (the C++ library): the slabs are used if and only if
        nChunks is at most half of the number of slices (of the main volume), CT, no PSF, the CUDA, HIP or OpenCL library (not the CPU
        or Metal one) and the forward projector is type 4, type 1 with images, or type 5 without meanFP and not with OpenCL."""
        from .init import FPTYPE_TABLE
        nChunks = int(np.asarray(self.nChunks).reshape(-1)[0])
        nzArray = np.asarray(self.Nz).reshape(-1)
        # With multi-resolution volumes the main volume (volume 0) is the original size. Before setUpCorrections Nz is still the
        # total (scalar) size
        if self.useMultiResolutionVolumes and nzArray.size == 1:
            Nz0 = int(self.NzOrig)
        else:
            Nz0 = int(nzArray[0])
        if self.largeDim:
            nSub = nChunks if nChunks > 1 else min(32, Nz0)
            return f'Using {nSub} image subvolumes (largeDim).'
        if nChunks <= 1:
            return None
        FPType = FPTYPE_TABLE.get(int(self.projector_type), 0)
        # The CUDA library is also used with HIP (ROCm), the OpenCL one otherwise. The CPU (implementation 2 with useCPU, or implementation 4)
        # and Metal libraries have no slabs
        backendOK = self.implementation == 2 and not self.useCPU and not self.useMetal
        if self.useCUDA:
            slabTypeOK = FPType == 4 or (FPType == 1 and bool(self.useImages)) or (FPType == 5 and not self.meanFP)
        else:
            slabTypeOK = FPType == 4 or (FPType == 1 and bool(self.useImages))
        if backendOK and nChunks <= Nz0 // 2 and self.CT and not self.use_psf and slabTypeOK:
            mainOnly = ' (main volume only)' if self.useMultiResolutionVolumes else ''
            return f'Forward projection in {nChunks} z-slabs{mainOnly}.'
        return (f'nChunks = {nChunks} is ignored (z-slabs need CUDA, HIP or OpenCL, CT, projector type 1 (with images), 4 or 5 '
                '(type 5 without meanFP and not with OpenCL), no PSF, and nChunks of at most half of the number of slices).')

    def addProjector(self):
        self.projectorAdded = True
        if self.TOF_bins_used == 0:
            # Same as MATLAB: all TOF bins are used by default
            self.TOF_bins_used = self.TOF_bins if self.TOF_bins > 1 else 1
        self._resolveUseImages()
        # A scalar per-layer parameter (multi-layer PET) is used for all the layers
        expandLayerParameters(self)
        # MATLAB/Octave-style option name aliases, accepted for convenience so scripts written
        # against the MATLAB API also work here. hasattr() is only True when the user actually
        # assigned the MATLAB-named attribute (these names have no Python-side class default),
        # so a canonical Python attribute the user set directly is never clobbered by a default.
        for matlabName, pyName in (('subset_type', 'subsetType'), ('use_CUDA', 'useCUDA'),
                                    ('use_CPU', 'useCPU'), ('use_device', 'deviceNum'),
                                    ('TV_reference_image', 'TV_referenceImage'), ('NLM_reference_image', 'NLM_referenceImage'),
                                    ('RDP_reference_image', 'RDP_referenceImage'), ('APLS_reference_image', 'APLS_ref_image'),
                                    ('h', 'h_ACOSEM')):
            if hasattr(self, matlabName):
                setattr(self, pyName, getattr(self, matlabName))
        # MATLAB's global_correction_factor (empty or <= 0 means 1) is the user-facing name, the native
        # library receives global_factor. Both exist as class attributes, so a user-set value
        # (anything other than the default 1) is copied to global_factor.
        gcf = np.asarray(self.global_correction_factor).ravel()
        if gcf.size > 0 and float(gcf[0]) > 0. and float(gcf[0]) != 1.:
            self.global_factor = float(gcf[0])
        # CT_attenuation is the sole user-facing option (matches MATLAB's options.CT_attenuation).
        # CTAttenuation is an internal, derived mirror consumed by the ctypes struct (field name is
        # fixed by libHeader.h) and by the rest of the Python codebase; it is set here, in exactly
        # one place (addProjector, not initProjector), so that it is available to every code path
        # that builds/uses the projector -- including ones (e.g. the type-6 SPECT rotation-based
        # projector's forward/backward helpers) that call addProjector() directly without going
        # through initProj()/initProjector() -- and so the two names can never disagree.
        self.CTAttenuation = self.CT_attenuation
        if self.OSL_OSEM or self.BSREM or self.MBSREM or self.ROSEM_MAP or self.OSL_RBI or self.OSL_COSEM > 0 or self.PKMA or self.SPS or self.PDHG or self.PDHGKL or self.PDHGL1 or self.PDDY or self.SAGA or self.BB or self.SART or self.ASD_POCS:
            self.MAP = True
        if hasattr(self, 'dPitch') and self.dPitch > 0 and self.dPitchX == 0.:
            self.dPitchX = self.dPitch
        if hasattr(self, 'dPitch') and self.dPitch > 0 and self.dPitchY == 0.:
            self.dPitchY = self.dPitch
        if self.CT:
            from .detcoord import setCTCoordinates
            if hasattr(self,'NSinos') and (not hasattr(self,'nProjections') or self.nProjections == 0):
                self.nProjections = self.NSinos
            else:
                self.NSinos = self.nProjections
            self.NSinos = self.nProjections
            self.TotSinos = self.nProjections
            self.span = 3
            if hasattr(self,'Ndist') and (not hasattr(self,'nRowsD') or self.nRowsD == 0):
                self.nRowsD = self.Ndist
            else:
                self.Ndist = self.nRowsD
            if hasattr(self,'Nang') and (not hasattr(self,'nColsD') or self.nColsD == 0):
                self.nColsD = self.Nang
            else:
                self.Nang = self.nColsD
            self.Ndist = self.nRowsD
            self.Nang = self.nColsD
            self.use_raw_data = 0
            self.attenuation_correction = 0
            # The CT normalization is a per-measurement factor (see loadCorrections), the detector map is tiled to all projections
            if self.normalization_correction:
                self._tileCTNormalization()
            self.compute_normalization = False
            self.rings = self.nColsD * self.nBed
            self.det_per_ring = self.nRowsD * self.nProjections
            self.arc_correction = False
            self.det_w_pseudo = self.det_per_ring
            self.cryst_per_block = self.nColsD * self.nRowsD
            if hasattr(self, 'dPitch') and self.dPitch > 0:
                self.cr_pz = self.dPitch
            elif hasattr(self, 'dPitchY'):
                self.cr_pz = self.dPitchY
            elif hasattr(self, 'cr_pz'):
                self.dPitchY = self.cr_pz
            if hasattr(self, 'dPitch') and self.dPitch > 0:
                self.cr_p = self.dPitch
            elif hasattr(self, 'dPitchX'):
                self.cr_p = self.dPitchX
            elif hasattr(self, 'cr_p'):
                self.dPitchX = self.cr_p
            # Custom detector/source coordinates do not require angles
            # Helical angles are always radians and may span several rotations, so the degree heuristic is not applied
            if self.angles.size > 0 and np.max(np.abs(self.angles.flatten())) > 6. * np.pi and not self.useHelical:
                self.angles = self.angles * (np.pi / 180.)
            if self.angles.size > 0 and self.offangle > 0:
                self.angles = self.angles + self.offangle
            # Fully custom coordinates are used as such; only missing or per-projection (source + detector) coordinates are (re)computed
            if self.x.size == 0 or self.x.size == 2 * self.nProjections or hasattr(self, 'coord'):
                setCTCoordinates(self)
        spect_event_listmode = False
        if self.SPECT:
            # Listmode SPECT stores one vector of events per timeframe rather
            # than a 3-D detector image stack. Detect that layout before the
            # sinogram normalization below inspects shape[2].
            if isinstance(self.SinM, list) and self.SinM and isinstance(self.x, list) and len(self.x) == len(self.SinM):
                spect_event_listmode = all(
                    np.asarray(coords).size % 6 == 0 and
                    np.asarray(coords).size // 6 == np.asarray(events).size
                    for coords, events in zip(self.x, self.SinM)
                )
            elif isinstance(self.SinM, np.ndarray) and self.SinM.size and np.asarray(self.x).size % 6 == 0:
                spect_event_listmode = np.asarray(self.x).size // 6 == self.SinM.size
            if spect_event_listmode:
                self.listmode = 1
                if self.subsets == 1 and self.subsetType not in (0, 1, 3):
                    self.subsetType = 1
                self.Nt = self._earlyFrameCount()
                projection_counts = np.asarray(self.nProjectionsPerFrame).reshape(-1)
                if projection_counts.size == 0:
                    projection_counts = np.asarray(getattr(self, 'nProjectionsPerPartition', [])).reshape(-1)
                if projection_counts.size == 0:
                    projection_counts = np.full(self.Nt, self.nProjections)
                if (projection_counts.size != self.Nt or not np.all(np.isfinite(projection_counts))
                        or np.any(projection_counts < 1) or np.any(projection_counts != np.floor(projection_counts))):
                    raise ValueError('Listmode SPECT needs a positive projection-frame count for every timeframe.')
                projection_counts = projection_counts.astype(np.int64)
                self.nProjectionsPerFrame = projection_counts
                total_projections = int(np.sum(projection_counts))
                if self.angles.size != total_projections or self.radiusPerProj.size != total_projections:
                    raise ValueError('Listmode SPECT angles and radii must contain one value for every projection frame.')
                if self.swivelAngles.size not in (0, total_projections):
                    raise ValueError('Listmode SPECT swivelAngles must contain one value for every projection frame.')
                self.nProjections = int(np.max(projection_counts))
            # Dynamic sinogram SPECT data are represented as one list entry per
            # timeframe. A 4-D input keeps the same temporal ordering.
            if isinstance(self.SinM, np.ndarray) and self.SinM.size > 0:
                if self.SinM.ndim == 4 and not spect_event_listmode:
                    self.SinM = [self.SinM[:, :, :, tt] for tt in range(self.SinM.shape[3])]
                #else:
                #    self.SinM = [self.SinM]
            if isinstance(self.SinM, list) and self.SinM and not spect_event_listmode:
                self.Nt = len(self.SinM)
                self.nProjectionsPerFrame = np.asarray(
                    [np.asarray(frame).shape[2] for frame in self.SinM],
                    dtype=np.int64,
                )
                if np.any(self.nProjectionsPerFrame < 1):
                    raise ValueError('Every dynamic SPECT timeframe must contain at least one projection image.')
                total_projections = int(np.sum(self.nProjectionsPerFrame))
                if self.angles.size != total_projections or self.radiusPerProj.size != total_projections:
                    raise ValueError('Dynamic SPECT angles and radii must contain one value for every projection image across all timeframes.')
                if self.swivelAngles.size not in (0, total_projections):
                    raise ValueError('Dynamic SPECT swivelAngles must contain one value for every projection image across all timeframes.')
                self.nProjections = int(np.max(self.nProjectionsPerFrame))
            elif isinstance(self.SinM, np.ndarray) and self.SinM.size > 0 and not spect_event_listmode:
                self.nProjectionsPerFrame = np.asarray([self.nProjections], dtype=np.int64)
            if self.ellipseRadiusX == 0 or self.ellipseRadiusY == 0 or self.ellipseRadiusZ == 0:
                self.ellipseRadiusX = self.FOVa_x / 2
                self.ellipseRadiusY = self.FOVa_y / 2
                self.ellipseRadiusZ = self.axial_fov / 2
                self.ellipseParametersDerived = True
            if not self.ellipseCenterOffsetApplied:
                self.ellipseCenterX += self.oOffsetX
                self.ellipseCenterY += self.oOffsetY
                self.ellipseCenterZ += self.oOffsetZ
                self.ellipseCenterOffsetApplied = True
            # Type-6 keeps its public detector grid on every custom-operator backend.  Its shared FP/BP helpers transform explicitly between that grid and each volume's image-sized projection grid.
            if self.projector_type in (6, 16, 26, 61, 62, 66):
                self.measurement_nRowsD = int(self.nRowsD)
                self.measurement_nColsD = int(self.nColsD)
            if self.swivelAngles.size == 0:
                self.swivelAngles = self.angles + 180
            if self.offangle != 0:
                self.angles += self.offangle
                self.swivelAngles += self.offangle
            
            if self.vaimennus.size > 0 and not (
                self.useMultiResolutionVolumes and self.SPECT and self.attenuation_correction and
                self.CT_attenuation
            ):
                from ..reconstruction.prepass import _reshape_spect_attenuation
                spatial_shape = tuple(int(np.asarray(v).flat[0]) for v in (self.Nx, self.Ny, self.Nz))
                self.vaimennus = _reshape_spect_attenuation(self.vaimennus, spatial_shape, self._earlyFrameCount())
                if self.offangle != 0:
                    from skimage.transform import rotate
                    if self.vaimennus.ndim == 4:
                        self.vaimennus = np.stack(
                            [rotate(frame, self.offangle) for frame in np.moveaxis(self.vaimennus, -1, 0)],
                            axis=-1,
                        )
                    else:
                        self.vaimennus = rotate(self.vaimennus, self.offangle)
                if self.flipImageX:
                    self.vaimennus = np.flip(self.vaimennus, 1)
                if self.flipImageY:
                    self.vaimennus = np.flip(self.vaimennus, 0)
                if self.flipImageZ:
                    self.vaimennus = np.flip(self.vaimennus, 2)

            if self.flipImageZ:
                # Flip the axial axis of every projection stack; lists are dynamic frames or DEW/TEW scatter windows
                def _flipAxial(data):
                    if isinstance(data, (list, tuple)):
                        return [_flipAxial(d) for d in data]
                    if isinstance(data, np.ndarray) and data.ndim >= 2:
                        return np.flip(data, axis=1)
                    return data
                self.SinM = _flipAxial(self.SinM)
                self.ScatterC = _flipAxial(self.ScatterC)

            if 'n_rays_transaxial' not in self.__dict__:
                self.n_rays_transaxial = int(np.sqrt(self.nRays))
            if 'n_rays_axial' not in self.__dict__:
                self.n_rays_axial = int(np.sqrt(self.nRays))
            self.NSinos = self.nProjections
            self.TotSinos = self.nProjections
            self.det_per_ring = self.nRowsD * self.nProjections
            self.arc_correction = False
            self.det_w_pseudo = self.det_per_ring
            self.cryst_per_block = self.nColsD * self.nRowsD
            self.span = 3
            self.Ndist = self.nRowsD
            self.Nang = self.nColsD
            self.use_raw_data = 0
        
        if (isinstance(self.cryst_per_block_axial, np.ndarray) and self.cryst_per_block_axial.size == 0) and ((isinstance(self.cryst_per_block, np.ndarray) and self.cryst_per_block.size > 0)
                                                                                                          or (not isinstance(self.cryst_per_block, np.ndarray) and self.cryst_per_block > 0)):
            self.cryst_per_block_axial = self.cryst_per_block
        # Multi-layer: the layers are mapped to a common block structure with as many rings as the layer with the most axial crystals has
        cryst_per_block_axial = np.max(self.cryst_per_block_axial) if np.size(self.cryst_per_block_axial) > 0 else 0
        if self.rings == 0 and cryst_per_block_axial >= 1 and self.linear_multip >= 1:
            self.rings = int(cryst_per_block_axial) * int(self.linear_multip)
        if self.dPitchX > 0. and self.dPitchY == 0.:
            self.dPitchY = self.dPitchX
        if self.cr_p > 0. and self.cr_pz == 0.:
            self.cr_pz = self.cr_p
        if self.cr_p == 0. and self.dPitchX > 0.:
            self.cr_p = self.dPitchX
        if self.cr_pz == 0. and self.dPitchY > 0.:
            self.cr_pz = self.dPitchY
        if self.axial_fov == 0. and (self.cr_pz > 0. or self.dPitchY > 0.):
            if self.dPitchY > 0.:
                self.axial_fov = self.dPitchY
            else:
                self.axial_fov = self.cr_pz
        rings = self.rings
        # Multi-layer: the block size of the layer with the most crystals per block
        cryst_per_block = np.max(self.cryst_per_block) if np.size(self.cryst_per_block) > 0 else 0
        if self.det_per_ring == 0 and self.blocks_per_ring >= 1 and cryst_per_block >= 1:
            self.det_per_ring = int(self.blocks_per_ring) * int(cryst_per_block) * int(self.transaxial_multip)
        if self.det_w_pseudo == 0:
            self.det_w_pseudo = self.det_per_ring
        if self.use_raw_data and self.x.size > 1:
            det_per_ring = self.x.size
        else:
            det_per_ring = self.det_per_ring
        if self.detectors == 0:
            self.detectors = self.det_w_pseudo * self.rings
        if self.ring_difference == 0 and self.rings > 0:
            self.ring_difference = self.rings - 1
        if self.segment_table.size == 0 and self.span > 0 and self.rings > 0:
            self.segment_table = np.concatenate((np.array(self.rings*2-1,ndmin=1), np.arange(self.rings*2-1 - (self.span + 1), max(self.rings*2-1 - self.ring_difference*2, self.rings - self.ring_difference) - 1, -self.span*2)))
            self.segment_table = np.insert(np.repeat(self.segment_table[1:], 2), 0, self.segment_table[0])
        if self.Nang == 1 and self.det_per_ring > 1:
            self.Nang = self.det_per_ring // 2
        if self.span == 1:
            # All layer combinations (rings**2 sinograms each) form the sinogram set
            self.TotSinos = self.rings**2 * self.nLayers**2
            self.NSinos = self.TotSinos
        elif self.nLayers > 1 and self.segment_table.size > 0:
            # All layer combinations (the planes of the segment table each) form the sinogram set
            self.TotSinos = int(np.sum(self.segment_table)) * self.nLayers**2
            self.NSinos = self.TotSinos
        elif self.NSinos == 0:
            self.NSinos = np.sum(self.segment_table)
        if self.TotSinos == 0:
            self.TotSinos = self.NSinos
        # Pre-determine (self.listmode only, not NSinos/TotSinos/Nang/Ndist) whether this call
        # will end up being list-mode data -- either custom coordinates (_isListModeCandidate())
        # or index-based reconstruction (self.useIndexBasedReconstruction, already set by the
        # caller before addProjector() runs) -- so that OMEGAErrorCheck()'s sinogram-only checks
        # (e.g. the sinogram angle-count check) can see self.listmode and correctly exempt this
        # case. The full determination, including the Nang/Ndist/NSinos/TotSinos collapse, is
        # repeated unchanged in its original place below (after TOF/mask/Nt/pseudot setup);
        # collapsing NSinos/TotSinos here instead would change what OMEGAErrorCheck's OTHER
        # checks (e.g. span vs. ring_difference, which relies on seeing NSinos still at its
        # pre-list-mode value) observe, so only self.listmode is set early.
        self.listmode = 1 if (spect_event_listmode or self._isListModeCandidate() or self.useIndexBasedReconstruction) else 0
        # ordinaryPoisson is an internal flag that is always derived here (a value cached by an earlier
        # addProjector() call must not survive a change of corrections_during_reconstruction).
        # OMEGAErrorCheck() may set it to False for the algorithms that precorrect the data
        self.ordinaryPoisson = self.corrections_during_reconstruction
        self.OMEGAErrorCheck()
        # Defaults that depend on other options (setMissingValues.m). Resolved here, after cr_pz, dPitchX/Y and
        # the number of subsets are final and before any of the values is read (coordinates, projector
        # initialization, prepass, ctypes struct). The arrays are rebound, never written in place.
        if self.tube_radius is None:
            self.tube_radius = math.sqrt(2.) * (self.cr_pz / 2.)
        if self.ring_difference_raw is None:
            self.ring_difference_raw = self.rings - 1 if self.rings > 0 else 0
        if self.gradInitIter is None:
            self.gradInitIter = self.subsets
        if self.gradLastIter is None:
            self.gradLastIter = self.gradInitIter
        if self.sigma2CP is None:
            self.sigma2CP = _copyValue(self.sigmaCP)
        if self.SATVPhi is None:
            self.SATVPhi = 0. if (self.TV and self.TVtype in (4, 6)) else 1.
        if not np.any(self.FWHM):
            self.FWHM = np.array([self.dPitchX, self.dPitchX, self.dPitchY], dtype=np.float32)
        self.TOF = self.TOF_bins > 1 and self.projector_type in (1, 11, 2, 22, 12, 21, 23, 32, 24, 42, 3, 33, 13, 31, 4, 14, 41, 44, 34, 43)
        if self.TOF:
            if self.TOF_bins_used == 0 and self.TOF_bins > 0:
                self.TOF_bins_used = self.TOF_bins
            if self.TOF_bins_used != self.TOF_bins:
                # self.SinM = np.sum(self.SinM,3)
                self.sigma_x = 0.
                # self.TOF = False
            elif self.TOFCenter.size == 0:
                c = 2.99792458e11 # speed of light in mm/s
                self.sigma_x = (c*self.TOF_FWHM/2.) / (2. * math.sqrt(2. * math.log(2.)))
                edges_user = np.linspace(-self.TOF_width * self.TOF_bins/2, self.TOF_width * self.TOF_bins / 2, self.TOF_bins + 1, dtype=np.float32)
                edges_user = edges_user[0:-1] + self.TOF_width/2. # the most probable value where annihilation occurred
                self.TOFCenter = np.zeros(np.shape(edges_user),dtype = np.float32, order='F')
                # The center bin is the (lower) middle one for an even number of bins, as in MATLAB (ceil(n/2), 1-based)
                iCenter = (np.size(edges_user) + 1) // 2 - 1
                self.TOFCenter[0] = edges_user[iCenter]
                self.TOFCenter[1::2] = edges_user[iCenter + 1:]
                self.TOFCenter[2::2] = edges_user[:iCenter][::-1]
                if self.TOF_offset != 0:
                    self.TOFCenter = self.TOFCenter + self.TOF_offset
                self.TOFCenter = -self.TOFCenter * c / 2.
            else:
                self.TOFCenter = np.float32(self.TOFCenter)
                # User-supplied TOF bin centers: the Gaussian sigma is still needed. As in MATLAB, it is computed
                # from TOF_FWHM when sigma_x was not given (sigma_x <= 0), the user's TOFCenter is kept as is
                if self.sigma_x <= 0:
                    if self.TOF_FWHM <= 0:
                        raise ValueError('TOF with user-supplied TOFCenter requires either a positive TOF_FWHM or sigma_x (TOF Gaussian sigma in mm)!')
                    c = 2.99792458e11 # speed of light in mm/s
                    self.sigma_x = (c*self.TOF_FWHM/2.) / (2. * math.sqrt(2. * math.log(2.)))
            self._checkTOFCenter()
        else:
            self.sigma_x = 0.
        compact_mask_size = self.nRowsD * self.nColsD * self.nHeads if self.SPECT else -1
        valid_projection_mask_sizes = (self.nRowsD * self.nColsD, self.nRowsD * self.nColsD * self.nProjections, compact_mask_size)
        if (self.CT or self.SPECT) and not self.listmode:
            frame_counts = np.asarray(self.nProjectionsPerFrame)
            total_projections = int(frame_counts.sum()) if frame_counts.size else int(self.nProjections) * self._earlyFrameCount()
            valid_projection_mask_sizes += (self.nRowsD * self.nColsD * total_projections,)
        if self.maskFP.size > 1 and ((not(self.maskFP.size in valid_projection_mask_sizes)
                                      and (self.CT == True or self.SPECT == True)) or (not(self.maskFP.size == (self.Nang * self.Ndist)) and not(self.maskFP.size == (self.Nang * self.Ndist * self.NSinos)) and self.CT == False and self.SPECT == False)):
            if self.CT == True or self.SPECT == True:
                raise ValueError('Incorrect size for the forward projection mask! Must be the size of a single projection image [' + str(self.nRowsD) + ' ' + str(self.nColsD) + '], full stack of [' + str(self.nRowsD) + ' ' + str(self.nColsD) + ' ' + str(self.nProjections) + '] or detector-head stack of [' + str(self.nRowsD) + ' ' + str(self.nColsD) + ' ' + str(self.nHeads) + ']')
            else:
                raise ValueError('Incorrect size for the forward projection mask! Must be the size of a single sinogram image [' + str(self.Nang) + ' ' + str(self.Ndist) + '] or 3D stack [' + str(self.Nang) + ' ' + str(self.Ndist) + ' ' + str(self.NSinos) + ']')
        elif self.maskFP.size > 1 and ((self.CT or self.SPECT) and self.maskFP.size in valid_projection_mask_sizes or (not self.CT and not self.SPECT) and (self.maskFP.size == self.Nang * self.Ndist or self.maskFP.size == self.Nang * self.Ndist * self.NSinos)):
            self.useMaskFP = True
            # Number of mask images from the element count, so flat (1D) masks are handled too
            if self.CT or self.SPECT:
                self.maskFPZ = int(self.maskFP.size // (self.nRowsD * self.nColsD))
            else:
                self.maskFPZ = int(self.maskFP.size // (self.Nang * self.Ndist))
            if self.SPECT and self.maskFPZ == self.nHeads and self.maskFP.size != self.nRowsD * self.nColsD * self.nHeads:
                raise ValueError('Detector-indexed forward mask must contain one image for each detector head.')
            # The mask half of the CPU check is here (not in OMEGAErrorCheck) because maskFPZ is only known now
            if self.SPECT and self.implementation == 2 and self.useCPU and self.maskFPZ > 1 and self.maskFPZ == self.nHeads and self.maskFPZ != self.nProjections:
                raise ValueError('Detector-head indexed normalization/forward projection mask (nRowsD x nColsD x '
                                  'nHeads) is not supported by the CPU implementation. Use a GPU implementation (for the '
                                  'normalization, one image per projection also works).')
            self.maskFP = np.asfortranarray(self.maskFP)
        else:
            self.useMaskFP = False
        if self.maskFP.dtype != np.uint8:
            self.maskFP = self.maskFP.astype(np.uint8)
        
        if self.maskBP.size > 1 and not(self.maskBP.size == self.Nx * self.Ny) and not(self.maskBP.size == self.Nx * self.Ny * self.Nz):
            raise ValueError('Incorrect size for the backward projection mask! Must be the size of a single image [' + str(self.Nx) + ' ' + str(self.Ny) + '] or 3D stack [' + str(self.Nx) + ' ' + str(self.Ny) + ' ' + str(self.Nz) + ']')
        elif self.maskBP.size == self.Nx * self.Ny or self.maskBP.size == self.Nx * self.Ny * self.Nz:
            # With usePriorMask the mask is not applied in the backprojection, as in MATLAB (projectorClass.m)
            self.useMaskBP = not self.usePriorMask
            self.maskBPZ = int(self.maskBP.size // (int(np.asarray(self.Nx).flat[0]) * int(np.asarray(self.Ny).flat[0])))
            self.maskBP = np.asfortranarray(self.maskBP)
        else:
            self.useMaskBP = False
            self.usePriorMask = False  # no valid maskBP: nothing to use as a prior mask
        if self.maskBP.dtype != np.uint8:
            self.maskBP = self.maskBP.astype(np.uint8)
        # The CPU projector indexes the forward projection mask only as one detector-plane image and the backprojection mask
        # only as one image slice. The checks are here because maskFPZ/maskBPZ are only known now
        if (self.implementation == 2 and self.useCPU) or self.implementation == 4:
            if self.useMaskFP and self.maskFPZ > 1:
                raise ValueError('3D forward projection masks are not supported with the CPU implementation!')
            if self.useMaskBP and self.maskBPZ > 1:
                raise ValueError('3D backprojection masks are not supported with the CPU implementation!')
        # list_mode_format = False
        
        if self.use_raw_data:
            rings = rings - np.sum(self.pseudot)
            self.rings = rings
            # self.detectors = det_per_ring * rings;
        
        if isinstance(self.SinM, list) and self.SinM:
            self.Nt = len(self.SinM)
        elif isinstance(self.partitions, np.ndarray):
            if self.partitions.size >= 1:
                self.Nt = self.partitions.size
            # else:
            #     self.Nt = self.partitions[0].item()
        else:
            self.Nt = self.partitions
        if (self.SPECT and not self.listmode and self.Nt == 1 and
                np.asarray(self.nProjectionsPerFrame).size == 0 and int(self.nProjections) > 0):
            # File-backed SPECT loads SinM after addProjector(). In that case
            # the usual SinM-shape branch cannot seed the single-frame count.
            self.nProjectionsPerFrame = np.asarray([self.nProjections], dtype=np.int64)
        if self.Nt > 1 and self.subsetType == 3:
            raise ValueError('Subset type 3 is not supported with dynamic data!')
        if self.Nt > 1 and self.stochasticSubsetSelection and self.subsets > 1:
            raise ValueError('Stochastic subset selection (stochasticSubsetSelection) is not supported with dynamic data (more than one time step)!')
        if self.stochasticSubsetSelection and self.subsets > 1:
            # The per-subset sensitivity image of these algorithms is computed only during the first iteration, i.e. only for the subsets that happen
            # to be drawn then, so the other subsets would keep an all-zero sensitivity image and the update diverges. The exception is list-mode data
            # with a precomputed sensitivity image (compute_sensitivity_image without a full-data D), where every subset has its sensitivity image up front.
            sensAlgs = {'OSEM': self.OSEM, 'ECOSEM': self.ECOSEM, 'ROSEM': self.ROSEM, 'RBI': self.RBI, 'OSL_RBI': self.OSL_RBI, 'DRAMA': self.DRAMA,
                        'OSL_OSEM': self.OSL_OSEM, 'ROSEM_MAP': self.ROSEM_MAP, 'SART': self.SART, 'ASD_POCS': self.ASD_POCS}
            sensAlgsOn = [name for name, flag in sensAlgs.items() if flag]
            if sensAlgsOn:
                # Algorithms that compute the full-data sensitivity image D
                computeDAlg = bool(self.RBI or self.OSL_RBI or self.COSEM or self.ACOSEM or self.ECOSEM or self.OSL_COSEM > 0)
                if not (self.listmode > 0 and self.compute_sensitivity_image and not computeDAlg):
                    raise ValueError('Stochastic subset selection (stochasticSubsetSelection) is not supported with the algorithm(s) ' + ', '.join(sensAlgsOn) + ', which need a separate '
                                     'sensitivity image for every subset. Use an algorithm that uses a full-data sensitivity image or preconditioner (e.g. BSREM, MBSREM, PKMA, PDHG) '
                                     'or set stochasticSubsetSelection = False.')
        temp = self.pseudot
        if isinstance(temp, np.ndarray):
            temp = int(temp.reshape(-1)[0].item()) if temp.size > 0 else 0
        elif temp is None:
            temp = 0
        else:
            temp = int(temp)
        if temp > 0:
            self.pseudot = np.zeros(temp, dtype=np.uint32)
            # The pseudo rings are located between the axial blocks, i.e. after every cryst_per_block_axial rings (the
            # largest axial block of the layers in multi-layer scanners)
            axialBlock = int(np.max(np.atleast_1d(self.cryst_per_block_axial)))
            for kk in range(1, temp + 1):
                self.pseudot[kk - 1] = np.uint32(axialBlock + 1) * kk
            self.pseudotPositions = True
        else:
            self.pseudot = np.empty(0, dtype = np.uint32)
            self.pseudotPositions = False
        # Whether list-mode or sinogram/raw data is used. self.listmode was already
        # pre-computed (via _isListModeCandidate()/useIndexBasedReconstruction) ahead of
        # OMEGAErrorCheck() above; this recomputes the same condition (now that self.SinM/
        # self.trIndex are fully final) to also collapse Nang/Ndist/NSinos/TotSinos.
        # SPECT event-list layouts need the separate frame-aware detection above.
        if spect_event_listmode or self._isListModeCandidate():
            if isinstance(self.SinM, list):
                det_per_ring = max(np.asarray(frame).size for frame in self.SinM)
            else:
                det_per_ring = self.SinM.size
            self.Nang = 1
            self.Ndist = 1
            self.NSinos = det_per_ring
            self.TotSinos = self.NSinos
            # list_mode_format = True
            self.listmode = 1
        elif self.useIndexBasedReconstruction:
            if isinstance(self.trIndex, list):
                det_per_ring = self.trIndex[0].size // 2
            else:
                det_per_ring = self.trIndex.size // 2
            # The sinogram dimensions are needed for the sinogram normalization
            self._sinoDims = (int(self.Ndist), int(self.Nang), int(self.NSinos), int(self.TotSinos))
            self.Nang = 1
            self.Ndist = 1
            self.NSinos = det_per_ring
            self.TotSinos = self.NSinos
            # list_mode_format = True
            self.listmode = 1
        else:
            # Compute the indices for the subsets used.
            # For Sinogram data, six different methods to select the subsets are
            # available. For raw data, three methods are available.
            self.listmode = 0
        if (self.CT == False and self.SPECT == False) and (((self.subsetType > 7 or (self.subsetType == 0 and self.listmode == 0)) and self.subsets > 1) or self.subsets == 1):
            self.nProjections = self.NSinos
            self.PET = True
        else:
            self.PET = False
            if not (self.SPECT and self.listmode):
                self.nProjections = self.NSinos
        if self.listmode and self.subsets > 1 and not(self.subsetType == 0)  and not(self.subsetType == 1) and not(self.subsetType == 3):
            print('Only subset types 0, 1, and 3 are supported with list-mode data! Switching to subset type 0.')
            self.subsetType = 0
        if not self.listmode and self.subsets > 1 and self.subsetType == 0:
           print('Subset type 0 is recommended only for list-mode data! The reconstruction will most likely not work!')
        # if self.listmode and self.Nt > 1:
        #     self.loadTOF = False
        if self.listmode and self.Nt > 1:
            self.listmodeIndices = np.zeros(self.Nt, dtype=np.uint64)
            if self.useIndexBasedReconstruction:
                if isinstance(self.trIndex, list):
                    for kk in range(len(self.listmodeIndices)):
                        self.listmodeIndices[kk] = np.uint64(self.trIndex[kk].size // 2)
                else:
                    self.listmodeIndices[:] = np.uint64(self.trIndex.size // 2 // len(self.listmodeIndices))
            else:
                if isinstance(self.x, list):
                    listSize = self._listModeValuesPerEvent(self.x[0])
                    for kk in range(len(self.listmodeIndices)):
                        self.listmodeIndices[kk] = np.uint64(self.x[kk].size // listSize )
                else:
                    listSize = self._listModeValuesPerEvent(self.x)
                    self.listmodeIndices[:] = np.uint64(self.x.size // listSize  // len(self.listmodeIndices))
        # Per-frame lists of list-mode data are concatenated here if there is only one subset (the subset indexing in indexMaker/formSubsetIndices
        # handles the lists with multiple subsets); listmodeIndices above keeps the number of events of each frame
        self._concatenateListModeFrames()
        indexMaker(self)
        if self.listmode and self.Nt > 1 and self.subsets == 1 and np.size(self.nMeasPerFrameSubset) == 1:
            # One subset and several frames: the number of events of each frame is needed
            self.nMeasPerFrameSubset = np.asarray(self.listmodeIndices, dtype=np.int64).reshape((self.Nt, 1))
        self.setUpCorrections()
        self.x0 = self.x0.ravel('F')
        if self.CT and self.projector_type == 11 and not self.useCPU:
            self.projector_type = 4
        
        # Coordinates of the detectors
        if self.projector_type not in (6, 66):
            if self.listmode == False:
                if self.SPECT:
                    from .detcoord import getCoordinatesSPECT
                    x_det, z_det = getCoordinatesSPECT(self)
                    y = 0
                else:
                    from .detcoord import getCoordinates
                    x_det, y, z_det = getCoordinates(self)
            else:
                # Index-based data is validated against the number of events in _checkIndexBasedInputs (OMEGAErrorCheck)
                if self.TOF and not self.useIndexBasedReconstruction:
                    sinList = isinstance(self.SinM, (list, tuple))
                    tofList = isinstance(self.TOFIndices, (list, tuple))
                    if sinList != tofList:
                        raise ValueError('options.SinM and options.TOFIndices must either both be lists (dynamic data, one element per timeframe) or both be arrays!')
                    if sinList:
                        if len(self.SinM) != len(self.TOFIndices):
                            raise ValueError(f'options.TOFIndices has {len(self.TOFIndices)} timeframes, but options.SinM has {len(self.SinM)}!')
                        for kk in range(len(self.SinM)):
                            if np.size(self.TOFIndices[kk]) != np.size(self.SinM[kk]):
                                raise ValueError(f'The number of TOF indices does not correspond to the number of events (timeframe {kk + 1})!')
                    elif np.size(self.TOFIndices) != np.size(self.SinM):
                        raise ValueError('The number of TOF indices does not correspond to the number of events!')
                if self.subsets == 1 and isinstance(self.TOFIndices, (list, tuple)):
                    self.TOFIndices = np.concatenate([np.asarray(t).flatten(order='F') for t in self.TOFIndices])
                if not self.useIndexBasedReconstruction:
                    if isinstance(self.x, list):
                        for uu in range(self.Nt):
                            self.x[uu] = self._listModeFrameCoordinates(uu)
                        # The separate y/z coordinates are not used after this, but arrays are expected
                        self._flattenListModeYZ()
                    else:
                        if self.x.shape[0] == 2:
                            if self.x.flags.f_contiguous:
                                self.x = np.vstack((self.x[0,:], self.y[0,:], self.z[0,:], self.x[1,:], self.y[1,:], self.z[1,:]))
                            else:
                                self.x = np.asfortranarray(np.vstack((self.x[0,:], self.y[0,:], self.z[0,:], self.x[1,:], self.y[1,:], self.z[1,:])))
                        elif self.x.ndim >= 2 and self.x.shape[1] == 2:
                            if self.x.flags.f_contiguous:
                                self.x = np.vstack((self.x[:,0], self.y[:,0], self.z[:,0], self.x[:,1], self.y[:,1], self.z[:,1]))
                            else:
                                self.x = np.asfortranarray(np.vstack((self.x[:,0], self.y[:,0], self.z[:,0], self.x[:,1], self.y[:,1], self.z[:,1])))
                # y = 0
                x_det = 0
                z_det = 0
        else:
            # y = 0
            x_det = 0
            z_det = 0

        # if self.use_raw_data == True:
        #     if list_mode_format == True:
        #         size_x = self.x.size // 6
        #     else:
        #         size_x = x_det.size
        # else:
        #     if list_mode_format == True:
        #         if not self.useIndexBasedReconstruction:
        #             size_x = self.x.size // 6
        #         else:
        #             size_x = self.x.size // 2
        #     else:
        #         size_x = self.Ndist
        #     if self.sampling > 1:
        #         size_x = size_x * self.sampling
        if self.CT == True or self.projector_type in (6, 16, 26, 61, 62, 66):
            size_x = self.nRowsD
            # if self.listmode == True:
            #     size_x = self.x.size // 6
        else:
            if self.SPECT == True:
                self.dPitch = self.dPitchX
                self.dPitchY = self.dPitchY
                self.dPitchX = self.dPitchX
            else:
                self.dPitch = self.cr_p
                self.dPitchY = self.cr_p
                self.dPitchX = self.cr_pz
            if not (self.SPECT and self.listmode):
                self.nProjections = self.NSinos
                self.nRowsD = self.Ndist
                self.nColsD = self.Nang

        # self.size_x = size_x
        # self.totMeas = self.nColsD * self.nRowsD * self.nProjections
        self.nMeasPerFrameSubset = np.asarray(self.nMeasPerFrameSubset, dtype=np.int64)
        self.nMeas = np.insert(np.cumsum(self.nMeasPerFrameSubset.reshape(-1)), 0, 0)
        if not isinstance(self.Nx, np.ndarray):
            self.Nx = np.array(self.Nx, dtype=np.uint32, ndmin=1)
        if not isinstance(self.Ny, np.ndarray):
            self.Ny = np.array(self.Ny, dtype=np.uint32, ndmin=1)
        if not isinstance(self.Nz, np.ndarray):
            self.Nz = np.array(self.Nz, dtype=np.uint32, ndmin=1)
        xx, yy, zz = computePixelSize(self)
        
        if np.size(self.FOVa_x) == 1:  # No eFOV
            FOV = np.array([
                self.FOVa_x,
                self.FOVa_y,
                self.axial_fov
            ], dtype=np.float32)
        elif np.size(self.FOVa_x) == 3:  # Axial eFOV only
            FOV = np.array([
                self.FOVa_x[0],
                self.FOVa_y[0],
                np.sum(self.axial_fov)
            ], dtype=np.float32)
        elif np.size(self.FOVa_x) == 5:  # Transaxial eFOV only
            FOV = np.array([
                self.FOVa_x[0] + self.FOVa_x[1] + self.FOVa_x[2],
                self.FOVa_y[0] + self.FOVa_y[3] + self.FOVa_y[4],
                self.axial_fov[0]
            ], dtype=np.float32)
        elif np.size(self.FOVa_x) == 7:  # Axial + transaxial eFOV
            FOV = np.array([
                self.FOVa_x[0] + self.FOVa_x[3] + self.FOVa_x[4],
                self.FOVa_y[0] + self.FOVa_y[5] + self.FOVa_y[6],
                self.axial_fov[0] + self.axial_fov[1] + self.axial_fov[2]
            ], dtype=np.float32)
        else:
            raise ValueError("Unexpected size for FOVa_x")

        if self.SPECT:
            # One physical normalization region for every resolution volume.
            if self.ellipseParametersDerived:
                self.ellipseRadiusX, self.ellipseRadiusY, self.ellipseRadiusZ = FOV.reshape(-1) / 2
                previous_shift = getattr(self, '_ellipseEFOVShift', np.zeros(3))
                self.ellipseCenterX += self.eFOVShift[0] - previous_shift[0]
                self.ellipseCenterY += self.eFOVShift[1] - previous_shift[1]
                self.ellipseCenterZ += self.eFOVShift[2] - previous_shift[2]
                self._ellipseEFOVShift = np.array(self.eFOVShift, copy=True)
            if self.ellipsePower != 2 and self.ellipsePower != np.inf:
                raise ValueError('ellipsePower must be 2 or positive infinity.')
            if not np.all(np.isfinite([self.ellipseRadiusX, self.ellipseRadiusY, self.ellipseRadiusZ])) or min(self.ellipseRadiusX, self.ellipseRadiusY, self.ellipseRadiusZ) <= 0:
                raise ValueError('Ellipse radii must be finite and positive.')

        formSubsetIndices(self)
        if self.SPECT and self.listmode == 0:
            projection_counts = np.asarray(self.nProjectionsPerFrame, dtype=np.int64).reshape(-1)
            frame_offsets = np.concatenate(([0], np.cumsum(projection_counts, dtype=np.int64)))
            detector_vector = np.asarray(self.DetectorVector, dtype=np.uint32).reshape(-1)
            if detector_vector.size != int(frame_offsets[-1]):
                raise ValueError('DetectorVector does not match the total number of dynamic SPECT projections.')
            self.DetectorVectorFrames = []
            for timestep in range(self.Nt):
                frame_vector = detector_vector[frame_offsets[timestep] : frame_offsets[timestep + 1]]
                frame_index = self.index[timestep] if isinstance(self.index, list) else self.index
                if self.subsetType >= 8 or self.subsets == 1:
                    frame_vector = frame_vector[frame_index]
                self.DetectorVectorFrames.append(np.ascontiguousarray(frame_vector, dtype=np.uint32))
        if ((self.CT or self.PET or self.SPECT) and self.projector_type not in (6, 66)) and self.listmode == 0:
            if ((self.subsetType >= 8 and self.subsets > 1) or (self.SPECT and self.subsets == 1)) and not self.FDK:
                if self.CT:
                    frame_index = self.index[0] if isinstance(self.index, list) and self.Nt == 1 else self.index
                    z_stride = 6 if self.pitch else 1 if self.useHelical else 2
                    x_det = np.reshape(x_det, (-1, self.nProjections, 6))[:, frame_index, :].ravel()
                    z_det = np.reshape(z_det, (-1, self.nProjections, z_stride))[:, frame_index, :].ravel()
                elif self.SPECT:
                    x_det, z_det = self._sliceSPECTFramesByIndex(x_det, z_det, checkFrameCount=True, checkZShape=True)
                else:
                    frame_index = self.index[0] if isinstance(self.index, list) and self.Nt == 1 else self.index
                    z_det = np.reshape(z_det, (self.nProjections, -1))
                    z_det = z_det[frame_index,:]
                    z_det = z_det.ravel('C')
                if self.CT and not self.useHelical:
                    frame_index = self.index[0] if isinstance(self.index, list) and self.Nt == 1 else self.index
                    if self.uV.size:
                        self.uV = self.uV.reshape(-1, self.nProjections, self.uV.shape[-1])[:, frame_index, :].reshape(self.uV.shape)
        if self.SPECT and self.listmode == 0 and self.projector_type not in (6, 66) and (
            not isinstance(getattr(self, 'xFrames', None), list)
            or len(self.xFrames) != self.Nt
        ):
            x_det, z_det = self._sliceSPECTFramesByIndex(x_det, z_det, checkFrameCount=False, checkZShape=False)

        if self.listmode == 0 and self.projector_type not in (6, 66):
            if self.SPECT:
                self.x = x_det.ravel('F')
                self.z = z_det.ravel('F')
            else:
                self.x = x_det
                self.z = z_det
        computePixelCenters(self, xx, yy, zz)
        computeVoxelVolumes(self)
        if self.projector_type in (4, 5, 14, 41, 15, 45, 54, 51, 42, 43, 24, 34, 44, 55):
            computeProjectorScalingValues(self)
        # FDK (largeDim) keeps the geometry and data in the original projection order, so the offset limits are not reordered either
        if self.offsetCorrection and self.subsets > 1 and self.subsetType >= 8 and not self.FDK:
            offsetIndex = self.index[0] if isinstance(self.index, list) else self.index
            self.OffsetLimit = self.OffsetLimit[offsetIndex]
        self.offsetSqrt = self._resolveOffsetSqrt()
        if self.offsetCorrection and self.offsetSqrtWeights and not self.offsetSqrt:
            print('Warning: options.offsetSqrtWeights is enabled, but the square root offset weighting is not supported with the selected configuration. '
                  'Only CT data with FDK disabled, no largeDim, a projector type with backprojector 4 or 5, a single time step and subset types 0 or 8-11 '
                  'are supported. Using the standard offset weighting in the backprojection only.')

        if self.SPECT:
            from .detcoord import SPECTParameters
            SPECTParameters(self)
        if self.projector_type in (6, 16, 26, 61, 62, 66):
            if self.subsets > 1 and (self.subsetType == 8 or self.subsetType == 9 or self.subsetType == 10 or self.subsetType == 11 or self.subsetType == 12):
                geometry_fields = (
                    'angles', 'swivelAngles', 'radiusPerProj',
                    'blurPlanes', 'blurPlanes2', 'blurPlanes2Linear',
                    'blurPlanesF', 'blurPlanes2F',
                    'type6TotalLength',
                )
                if isinstance(self.index, list):
                    projection_counts = np.asarray(self.nProjectionsPerFrame, dtype=np.int64).reshape(-1)
                    frame_offsets = np.concatenate(([0], np.cumsum(projection_counts, dtype=np.int64)))
                    for field in geometry_fields:
                        values = np.asarray(getattr(self, field))
                        reordered = []
                        for timestep in range(self.Nt):
                            if values.ndim == 2:
                                frame_values = values[:, frame_offsets[timestep] : frame_offsets[timestep + 1]]
                                reordered.append(frame_values[:, self.index[timestep]])
                            else:
                                frame_values = values[frame_offsets[timestep] : frame_offsets[timestep + 1]]
                                reordered.append(frame_values[self.index[timestep]])
                        setattr(self, field, np.concatenate(reordered, axis=1 if values.ndim == 2 else 0))
                    self.projectionFrameOffsets = np.concatenate(
                        ([0], np.cumsum(projection_counts, dtype=np.int64))
                    )
                else:
                    for field in geometry_fields:
                        values = np.asarray(getattr(self, field))
                        setattr(self, field, values[:, self.index] if values.ndim == 2 else values[self.index])
            #self.gFilter = self.gFilter.ravel('F').astype(dtype=np.float32)
        ## This part is used when the observation matrix is calculated on-the-fly

        if self.nMeas.size == 1:
            self.nMeas = np.insert(self.nMeas, 0, 0)

        if self.subsets > 1:
            self.subset = 0
        if self.listmode > 0:
            # Listmode measurements already count individual events. Unlike
            # projection-image data, they must not be expanded by detector
            # rows and columns when building per-subset measurement sizes.
            kerroin = 1
        elif self.subsetType >= 8 or self.subsets == 1 or (self.subsetType == 0 and self.listmode == 0):
            # Subset types >= 8 and subset type 0 with sinogram/projection-image data
            # (contiguous blocks of whole sinograms) count their subsets in whole
            # images, so the number of measurements per subset is images * rows * columns
            kerroin = self.nColsD * self.nRowsD
        else:
            kerroin = 1
        self.nMeasSubset = np.zeros((self.Nt, self.subsets), dtype=np.int64)
        self.nProjSubset = np.zeros((self.Nt, self.subsets), dtype=np.int64)
        self.nTotMeas = self.nMeas * kerroin
        self.nMeasSubset[:, :] = self.nMeasPerFrameSubset * kerroin
        self.nProjSubset[:, :] = self.nMeasPerFrameSubset
        if self.listmode == 1:
            self.x = np.asarray(self.x, dtype=np.float32)
            self.z = np.asarray(self.z, dtype=np.float32)
            if self.x.flags.f_contiguous:
                self.x = self.x.ravel('F')
            else:
                self.x = np.asfortranarray(self.x)
        # Compute PSF kernel
        self.PSFKernel()
        self.N = self.Nx.astype(np.uint64) * self.Ny.astype(np.uint64) * self.Nz.astype(np.uint64)
        if not isinstance(self.FOVa_x, np.ndarray):
            self.FOVa_x = np.array(self.FOVa_x, dtype=np.float32, ndmin=1)
        if not isinstance(self.FOVa_y, np.ndarray):
            self.FOVa_y = np.array(self.FOVa_y, dtype=np.float32, ndmin=1)
        if not isinstance(self.axial_fov, np.ndarray):
            self.axial_fov = np.array(self.axial_fov, dtype=np.float32, ndmin=1)
        if self.projector_type in [2, 3, 22, 33, 13, 12, 31, 32, 21, 23, 42, 43, 34, 24, 26, 62]:
            if self.projector_type in [3, 33, 13, 31, 32, 23, 43, 34]:
                self.orthTransaxial = True
                self.orthAxial = True
            elif self.projector_type in [2, 22, 12, 21, 24, 42, 26, 62]:
                self.orthTransaxial = (self.tube_width_xy > 0 or self.SPECT)
                self.orthAxial = (self.tube_width_z > 0 or self.SPECT)
            else:
                self.orthTransaxial = False
                self.orthAxial = False
        if self.use_32bit_atomics and self.use_64bit_atomics:
            self.use_64bit_atomics = False
        self.x0 = self.x0.astype(dtype=np.float32)
        if isinstance(self.x, int):
            self.x = np.zeros(1, dtype=np.float32)
            self.z = np.zeros(1, dtype=np.float32)
        elif isinstance(self.x, list):
            self.x = np.concatenate([np.asarray(value, dtype=np.float32).ravel(order='F') for value in self.x])
            self.z = np.concatenate([np.asarray(value, dtype=np.float32).ravel(order='F') for value in self.z])
        else:
            self.x = self.x.astype(dtype=np.float32)
            self.z = self.z.astype(dtype=np.float32)
        if self.listmode and self.randoms_correction:
            self.randoms_correction = False

    def _resolveOffsetSqrt(self):
        """Resolves options.offsetSqrtWeights (None = automatic) to a bool: whether the square root of the offset redundancy weights is
        applied on both the forward and the backward projection. This makes the projection operator the linear sqrt(W) * A, as needed by the
        linearised least-squares algorithms. The configuration-dependent parts (the backprojector type, the CPU backend, largeDim) are
        checked here, in initProjector (_offsetSqrtActive) and in the native library, any of which can only turn the weighting off."""
        if not self.offsetCorrection or not self.CT or self.FDK or self.largeDim or self.listmode:
            return False
        # The backprojector (last digit of the projector type) has to be 4 or 5
        if self.projector_type % 10 not in (4, 5):
            return False
        # The subsets must be formed from whole projections
        if self.subsets > 1 and not (self.subsetType == 0 or 8 <= self.subsetType <= 11):
            return False
        if self.Nt > 1:
            return False
        if self.offsetSqrtWeights is not None:
            return bool(self.offsetSqrtWeights)
        lsAlgs = ('LSQR', 'CGLS', 'FISTA', 'FISTAL1', 'PDHG', 'PDHGL1', 'PDDY', 'SART', 'ASD_POCS', 'BB')
        otherAlgs = ('OSEM', 'MRAMLA', 'RAMLA', 'RBI', 'ROSEM', 'DRAMA', 'COSEM', 'ECOSEM', 'ACOSEM', 'OSL_OSEM', 'MBSREM', 'BSREM', 'OSL_RBI',
                     'OSL_COSEM', 'ROSEM_MAP', 'PKMA', 'SPS', 'SAGA', 'PDHGKL', 'CV')
        return any(getattr(self, name, False) for name in lsAlgs) and not any(getattr(self, name, False) for name in otherAlgs)

    def _sliceSPECTFramesByIndex(self, x_det, z_det, checkFrameCount, checkZShape):
        # Splits the concatenated (all timeframes) SPECT detector coordinate
        # arrays x_det/z_det into per-timeframe chunks according to
        # nProjectionsPerFrame, applies the (possibly per-frame) subset index
        # to each chunk, and re-concatenates. Stores the per-frame chunks in
        # self.xFrames/self.zFrames and returns the flattened, index-applied
        # x_det/z_det. Used both right after the subset-type >= 8 reordering
        # and as a fallback when that reordering was skipped.
        projection_counts = np.asarray(self.nProjectionsPerFrame, dtype=np.int64).reshape(-1)
        if checkFrameCount and projection_counts.size != self.Nt:
            raise ValueError('nProjectionsPerFrame must contain one value per SPECT timeframe.')
        sizeMismatch = int(np.sum(projection_counts)) != x_det.shape[1]
        if checkZShape:
            sizeMismatch = sizeMismatch or int(np.sum(projection_counts)) != z_det.shape[1]
        if sizeMismatch:
            raise ValueError('Concatenated SPECT geometry does not match nProjectionsPerFrame.')
        self.xFrames = []
        self.zFrames = []
        frame_offsets = np.concatenate(([0], np.cumsum(projection_counts, dtype=np.int64)))
        for timestep in range(self.Nt):
            frame_start = int(frame_offsets[timestep])
            frame_stop = int(frame_offsets[timestep + 1])
            x_frame = x_det[:, frame_start:frame_stop]
            z_frame = z_det[:, frame_start:frame_stop]
            frame_index = self.index[timestep] if isinstance(self.index, list) else self.index
            if self.subsetType >= 8 or self.subsets == 1:
                x_frame = x_frame[:, frame_index]
                z_frame = z_frame[:, frame_index]
            self.xFrames.append(np.asfortranarray(x_frame))
            self.zFrames.append(np.asfortranarray(z_frame))
        x_det = np.concatenate([frame.ravel(order='F') for frame in self.xFrames])
        z_det = np.concatenate([frame.ravel(order='F') for frame in self.zFrames])
        return x_det, z_det

    # Text appended to the filtering-preconditioner status message for each supported window
    _FILTER_WINDOW_TEXT = {
        'hamming': ' with Hamming window.',
        'hann': ' with Hann window.',
        'blackman': ' with Blackman window.',
        'nuttal': ' with Nuttal window.',
        'gaussian': ' with Gaussian window.',
        'shepp-logan': ' with Shepp-Logan window.',
        'cosine': ' with cosine window.',
        'parzen': ' with Parzen window.',
    }

    def _filterWindowMessage(self, prefix):
        return prefix + self._FILTER_WINDOW_TEXT.get(self.filterWindow, ' (no windowing).')

    def _checkAlgorithmSelection(self):
        """
        Port of checkAlgorithmSelection.m: checks that the selected algorithm(s) and prior(s) form an allowed
        combination (a MAP algorithm without a prior sets beta to zero with a warning, a prior without a MAP
        algorithm is disabled with a warning). Called only from reconstructions_main; custom algorithms that use
        the projector as an operator select no algorithm.
        """
        if self.compute_normalization or self.only_sinos:
            return
        mapAlgorithms = ['OSL_OSEM', 'BSREM', 'MBSREM', 'ROSEM_MAP', 'OSL_RBI', 'OSL_COSEM', 'PKMA', 'SPS', 'PDHG', 'PDHGKL',
                         'PDHGL1', 'PDDY', 'SAGA', 'BB', 'SART', 'ASD_POCS']
        nonMapAlgorithms = ['OSEM', 'MRAMLA', 'RAMLA', 'ROSEM', 'RBI', 'DRAMA', 'COSEM', 'ECOSEM', 'ACOSEM', 'LSQR', 'CGLS',
                            'FISTA', 'FISTAL1', 'FDK']
        varPrior = ['MRP','quad','Huber','L','FMH','weighted_mean','TV','hyperbolic','AD','APLS','TGV','NLM','RDP','GGMRF','ProxTV','custom']
        selectedMAP = [name for name in mapAlgorithms if (self.OSL_COSEM > 0 if name == 'OSL_COSEM' else getattr(self, name, False))]
        selectedPriors = [name for name in varPrior if getattr(self, name, False)]
        MAP = len(selectedMAP) > 0
        PRIOR = len(selectedPriors) > 0
        reko = []
        for name in nonMapAlgorithms:
            if getattr(self, name, False):
                reko.append(name)
                break
        for name in mapAlgorithms:
            if name == 'OSL_COSEM':
                if self.OSL_COSEM > 2 or self.OSL_COSEM < 0:
                    raise ValueError('Unsupported COSEM-OSL method selected!')
                if self.OSL_COSEM == 0:
                    continue
                if self.OSL_COSEM == 1 and not PRIOR:
                    raise ValueError('ACOSEM-OSL selected, but no prior has been selected.')
                if self.OSL_COSEM == 2 and not PRIOR:
                    raise ValueError('COSEM-OSL selected, but no prior has been selected.')
                if len(selectedPriors) > 1:
                    raise ValueError('Only one prior can be used at a time with COSEM-OSL')
                reko.append(name)
            elif getattr(self, name, False):
                ch = name.replace('_', '-')
                if not PRIOR:
                    print(f'Warning: {ch} selected, but no prior has been selected.')
                    self.beta = 0
                reko.append(ch)
        if len(reko) == 0:
            raise ValueError('No reconstruction method selected!')
        if MAP:
            if self.GGMRF or (self.NLM and self.NLGGMRF):
                p, q, c = self.GGMRF_p, self.GGMRF_q, self.GGMRF_c
                if not (np.isfinite(p) and np.isfinite(q) and np.isfinite(c)) or p <= 0 or c <= 0 or q < 0:
                    raise ValueError(f'GGMRF/NLGGMRF requires options.GGMRF_p > 0, options.GGMRF_q >= 0 and options.GGMRF_c > 0 (e.g. p = 1.5, q = 1 and c in the units of the image, see the examples), but p = {p}, q = {q} and c = {c}!')
            if not self.NLM:
                nlVariants = [name for name in ['NLTV', 'NLRD', 'NLM_MRP', 'NLLange', 'NLGGMRF', 'NLGM'] if getattr(self, name, False)]
                if len(nlVariants) > 0:
                    print(f'Warning: {", ".join(nlVariants)} selected, but options.NLM is False. These are variants of the NLM prior and are used only when options.NLM = True.')
            if self.TV:
                if self.TV_use_anatomical:
                    if self.TVtype not in (1, 2, 3):
                        raise ValueError('Unsupported TV type selected.')
                elif self.TVtype not in (1, 2, 3, 4):
                    raise ValueError('Unsupported TV type selected.')
            if self.weighted_mean and self.mean_type not in (1, 2, 3, 4, 5, 6):
                raise ValueError('Unsupported mean type selected.')
            if self.AD:
                if self.FluxType not in (1, 2):
                    raise ValueError('FluxType has to be either 1 or 2.')
                if self.DiffusionType not in (1, 2) and self.implementation == 2:
                    raise ValueError('DiffusionType has to be either 1 or 2.')
        else:
            for name in selectedPriors:
                print(f'Warning: {name} selected, but no MAP algorithm has been selected. No MAP reconstruction will be performed.')
                setattr(self, name, False)

    def _afDeviceInfo(self):
        """Return (description, platformName) of the selected ArrayFire device.

        description is the device text shown in the verbose printout and platformName is the device string that
        starts with the OpenCL platform name ('' when the device was not found). The caller handles the
        ImportError/OSError/RuntimeError of importing arrayfire.
        """
        import arrayfire as af
        description = ''
        try:
            if not self.useCUDA and af.get_active_backend() != 'opencl':
                af.set_backend('opencl')
            info = af.device.info_str()
            loc = info.find('[' + str(self.deviceNum) + ']')
            if loc == -1:
                loc = info.find('-' + str(self.deviceNum) + '-')
            loc2 = info[loc:].find('(Compute')
            description = info[loc + 4 : loc + loc2 - 1]
        except Exception:
            af.set_backend(af.BackendType.opencl)
            info = af.info_string()
            loc = info.find('[' + str(self.deviceNum) + ']')
            if loc == -1:
                loc = info.find('-' + str(self.deviceNum) + '-')
            loc2 = info[loc:].find('MB')
            description = info[loc + 4 : loc + loc2 + 2]
        platformName = ''
        if not self.useCUDA and loc != -1:
            platformName = info[loc + 4:]
        return description, platformName

    def _checkSSSOptions(self):
        """
        Checks the options of the single scatter simulation (SSS) based PET scatter correction (self.computePETScatter), see
        omegatomo.reconstruction.scatterSSS. Counterpart of MATLAB's sssCheckOptions.m. Raises a ValueError if the data or the
        options cannot be used with the SSS. Nothing is modified.

        The checks are run by OMEGAErrorCheck() (i.e. addProjector()) when self.computePETScatter is True and, always, by the
        SSS scatter estimation before its first reconstruction: both for the options as they were given and for the
        initialized object. The values that are derived in addProjector() (list-mode data, NSinos and TotSinos) are checked
        as they are at the time of the call.

        The SSS supports static (one time frame) PET sinogram data of single-layer detectors, reconstructed with one image
        of Nx x Ny x Nz voxels (no extended FOV or multi-resolution volumes) from all the sinograms of the data, a GPU
        implementation (OpenCL, CUDA) and image-based attenuation correction. The estimate is an additive term in counts: it
        has to be applied either during the reconstruction or by precorrecting the measurements here.
        """
        def scalar(value):
            # The value as a float if it is a real and finite scalar (a one-element array is accepted), otherwise None
            if value is None or isinstance(value, (str, bytes)):
                return None
            value = np.asarray(value)
            if value.size != 1 or value.dtype.kind not in 'buif':
                return None
            value = float(value.ravel()[0])
            return value if np.isfinite(value) else None

        def positiveInteger(value):
            value = scalar(value)
            return value is not None and value >= 1 and value == np.floor(value)

        def given(value):
            # False for an option that has not been set (None or empty), for which computeRawSSS uses its default value
            return value is not None and np.size(value) > 0

        name = 'options.computePETScatter (SSS scatter correction)'
        # Data type
        if self.CT or self.SPECT:
            raise ValueError(name + ' is only supported with PET data!')
        # self.listmode is derived in addProjector(). Before that the same detection is evaluated here (custom event
        # coordinates), after it the detection cannot be repeated, as self.x then holds the sinogram coordinates
        listmode = bool(self.listmode)
        if not self.projectorAdded:
            try:
                listmode = listmode or bool(self._isListModeCandidate())
            except Exception:
                pass
        if listmode or self.useIndexBasedReconstruction:
            raise ValueError(name + ' is not supported with list-mode data or index-based reconstruction, only with sinogram data!')
        if self.use_raw_data:
            raise ValueError(name + ' is only supported with sinogram data, not with raw (detector pair) data!')
        # Multi-layer data has three z values per sinogram plane (z1, z2 and the layer combination), which the SSS ring pairs and the
        # detector grid cannot represent
        if self.nLayers > 1:
            raise ValueError(name + ' is not supported with multi-layer data (options.nLayers > 1)!')
        # Dynamic data: the simulation is computed for one activity image and one sinogram
        try:
            nFrames = max(int(self.Nt), int(self._earlyFrameCount()))
        except Exception:
            nFrames = int(self.Nt)
        if nFrames > 1:
            raise ValueError(name + ' is only supported with static data (one time frame), not with dynamic data '
                             '(options.partitions > 1 or options.SinM as a list of time frames)!')
        # The simulation needs the activity image and the attenuation image as one image of Nx x Ny x Nz voxels
        if self.useEFOV or self.useMultiResolutionVolumes:
            raise ValueError(name + ' is not supported with extended FOV or multi-resolution reconstruction (options.useEFOV, '
                             'options.useMultiResolutionVolumes): the simulation needs one image of Nx x Ny x Nz voxels!')
        # The ring pairs and the scatter efficiency are formed for all the sinograms of the data
        if int(self.NSinos) > 0 and int(self.TotSinos) > 0 and int(self.NSinos) < int(self.TotSinos):
            raise ValueError(name + ' needs all the sinograms of the data, but options.NSinos (' + str(int(self.NSinos)) +
                             ') is less than options.TotSinos (' + str(int(self.TotSinos)) + ')!')
        # The measured prompts and the reconstruction have to be in the same sinogram geometry
        if self.arc_correction or self.sampling > 1:
            raise ValueError(name + ' is not supported with arc correction (options.arc_correction) or increased sampling '
                             '(options.sampling > 1): they interpolate the measurements to another sinogram geometry!')
        if self.reconstruct_trues or self.reconstruct_scatter:
            raise ValueError(name + ' cannot be used with options.reconstruct_trues or options.reconstruct_scatter: no scatter '
                             'correction is applied to the trues or scatter data!')
        # Implementation and backend
        if self.implementation != 2 or self.useCPU:
            raise ValueError(name + ' needs a GPU implementation (implementation 2 with OpenCL or CUDA), it is not supported '
                             'with the CPU implementation (options.useCPU or implementation 4)!')
        # Attenuation: an attenuation image, either input or loaded from options.attenuation_datafile by the reconstruction
        if not self.attenuation_correction or not (given(self.vaimennus) or len(str(self.attenuation_datafile or '')) > 0):
            raise ValueError(name + ' requires attenuation correction (options.attenuation_correction = True) and an attenuation '
                             'image, either in options.vaimennus or as a file in options.attenuation_datafile!')
        if not self.CT_attenuation:
            raise ValueError(name + ' requires options.CT_attenuation = True: the scatter points are sampled from an attenuation '
                             'IMAGE, an attenuation sinogram cannot be used!')
        # Energy window and detector energy resolution
        Delta_E = scalar(self.Delta_E)
        if Delta_E is None or Delta_E <= 0:
            raise ValueError('options.computePETScatter requires options.Delta_E (detector energy resolution FWHM in keV) to be a '
                             'finite positive scalar!')
        E_LLD = scalar(self.E_LLD)
        if E_LLD is None or E_LLD <= 0:
            raise ValueError('options.E_LLD (lower energy discriminator level in keV) has to be a finite positive scalar!')
        # An unset or non-positive E_UHD means the default of computeRawSSS (650 keV)
        E_UHD = 650.
        if given(self.E_UHD):
            E_UHD = scalar(self.E_UHD)
            if E_UHD is None:
                raise ValueError('options.E_UHD (upper energy discriminator level in keV) has to be a finite positive scalar!')
            if E_UHD <= 0:
                E_UHD = 650.
        if E_UHD <= E_LLD:
            raise ValueError('options.E_UHD (upper energy discriminator level, ' + str(E_UHD) + ' keV) has to be greater than '
                             'options.E_LLD (lower level, ' + str(E_LLD) + ' keV)!')
        # Estimation and simulation parameters
        if not positiveInteger(self.nScatterIter):
            raise ValueError('options.nScatterIter has to be a positive integer!')
        if scalar(self.scatterScale) not in (0., 1.):
            raise ValueError('options.scatterScale has to be 0 (global scaling) or 1 (per-plane scaling)!')
        if not positiveInteger(self.coarseness_factor):
            raise ValueError('options.coarseness_factor has to be a positive integer!')
        if int(self.Ndist) > 0 and scalar(self.coarseness_factor) >= int(self.Ndist):
            raise ValueError('options.coarseness_factor (' + str(int(scalar(self.coarseness_factor))) + ') has to be less than the '
                             'number of radial bins options.Ndist (' + str(int(self.Ndist)) + ')!')
        if not positiveInteger(self.nbr):
            raise ValueError('options.nbr has to be a positive integer (number of scatter points is at most nbr**3)!')
        if given(self.mu_limit) and (scalar(self.mu_limit) is None or scalar(self.mu_limit) < 0):
            raise ValueError('options.mu_limit (lowest attenuation coefficient of the scattering material, 1/mm) has to be a finite '
                             'scalar that is not negative (0 = the default value)!')
        if given(self.sssDetEffExponent) and scalar(self.sssDetEffExponent) is None:
            raise ValueError('options.sssDetEffExponent has to be a finite scalar!')
        # The scatter estimate file: empty (off) or a file name with a supported extension (raises a ValueError otherwise)
        from ..reconstruction.scatterSSS import _estimateFileName
        _estimateFileName(self.sssEstimateFile)
        # Double scatter. An unset value (None) means the default of computeRawSSS
        if given(self.nDSSpairs) and not positiveInteger(self.nDSSpairs):
            raise ValueError('options.nDSSpairs (double scatter pair multiplicity) has to be a positive integer!')
        if given(self.DSSRs) and (scalar(self.DSSRs) is None or scalar(self.DSSRs) < 0):
            raise ValueError('options.DSSRs (double scatter close-pair threshold in mm) has to be a finite scalar that is not negative!')
        if ((given(self.DSSAngleStep) and not positiveInteger(self.DSSAngleStep))
                or (given(self.DSSPlaneStep) and not positiveInteger(self.DSSPlaneStep))):
            raise ValueError('options.DSSAngleStep and options.DSSPlaneStep (double scatter LOR grid steps) have to be positive integers!')
        # The estimate is an additive term in counts. It is applied either during the reconstruction (ordinary Poisson
        # algorithms) or by subtracting it from the measurements (options.precorrect: with
        # options.corrections_during_reconstruction = False, and with the algorithms without an additive term)
        precorrectDisabled = self.precorrect is not None and not self.precorrect
        if not self.corrections_during_reconstruction and precorrectDisabled:
            raise ValueError(name + ' cannot be applied: options.corrections_during_reconstruction is False and '
                             'options.precorrect is False, i.e. the scatter estimate would neither be used during the reconstruction '
                             'nor subtracted from the measurements. Set options.corrections_during_reconstruction = True, or leave '
                             'options.precorrect unset (or True) and input the measurements without precorrections.')
        if (self.corrections_during_reconstruction and precorrectDisabled
                and (self.PDHG or self.PDHGL1 or self.FISTA or self.FISTAL1 or self.LSQR or self.CGLS or self.PDDY)):
            raise ValueError(name + ' cannot be applied with the selected algorithm and options.precorrect = False: PDHG, PDHGL1, '
                             'PDDY, FISTA, FISTAL1, LSQR and CGLS have no additive term, the scatter estimate has to be subtracted '
                             'from the measurements. Leave options.precorrect unset (or True).')
        # The nested reconstructions of the estimation load the normalization as any reconstruction does: a normalization file that
        # is selected with a file dialog would be asked for in every one of them
        if (self.normalization_correction and self.use_user_normalization and not given(self.normalization)
                and len(str(self.normalization_datafile or '')) == 0):
            raise ValueError(name + ' with options.use_user_normalization = True needs the normalization either in '
                             'options.normalization or as a file in options.normalization_datafile (the file is not asked with a '
                             'file dialog)!')

    def OMEGAErrorCheck(self):
        if self.CT and self.normalization_correction:
            # CT normalization: one map of the detector or one value for each measurement (the rest of the CT normalization
            # checks are in loadCorrections)
            self._tileCTNormalization()
        if self.SPECT:
            normalization = np.asarray(self.normalization)
            if self.normalization_correction and normalization.size > 1:
                normZ = normalization.size / (self.nRowsD * self.nColsD)
                if normZ % 1 != 0 or not (int(normZ) == int(self.nProjections) or int(normZ) == int(self.nHeads)):
                    raise ValueError(f'Normalization array has an invalid size. Must contain one image per '
                                      f'projection [{self.nRowsD} {self.nColsD} {self.nProjections}] or one image '
                                      f'per detector head [{self.nRowsD} {self.nColsD} {self.nHeads}].')
                self.normZ = int(normZ)
            # Backward compatibility for callers that only provide the legacy uniform length.
            if self.colLxy is None or self.colLxy <= 0.:
                self.colLxy = self.colL
            if self.colLz is None or self.colLz <= 0.:
                self.colLz = self.colL

            projection_counts = np.asarray(
                getattr(self, 'nProjectionsPerFrame', [self.nProjections]), dtype=np.int64
            ).reshape(-1)
            expected_detector_vector_size = (
                int(np.sum(projection_counts))
                if projection_counts.size == int(self.Nt) else int(self.nProjections)
            )
            if not hasattr(self, 'DetectorVector') or self.DetectorVector is None or np.size(self.DetectorVector) == 0:
                self.DetectorVector = np.zeros(expected_detector_vector_size, dtype=np.uint32)
            else:
                self.DetectorVector = np.ascontiguousarray(np.asarray(self.DetectorVector, dtype=np.uint32).reshape(-1))
                if self.DetectorVector.size != expected_detector_vector_size:
                    print(self.DetectorVector.size)
                    print(expected_detector_vector_size)
                    raise ValueError(f'DetectorVector must contain one detector-head index for each projection ({expected_detector_vector_size} values required).')
            if np.any(self.DetectorVector >= int(self.nHeads)):
                raise ValueError(f'DetectorVector contains an index outside the available detector heads [0, {int(self.nHeads) - 1}].')

            # implementation 2 with useCPU (CPU_matrixfree_lib, built from omega_maincpp.cpp with -DCPU and
            # no GPU backend macro) routes through ProjectorClassCPU.h / projector_functions.h (see
            # functions.hpp's #elif defined(CPU) branch), a separate plain C++ projector with no
            # DetectorVector/per-head indexing at all.
            if self.implementation == 2 and self.useCPU and (
                (self.normalization_correction and self.normZ == self.nHeads and self.normZ != self.nProjections)
            ):
                raise ValueError('Detector-head indexed normalization/forward projection mask (nRowsD x nColsD x '
                                  'nHeads) is not supported by the CPU implementation. Use a GPU implementation (for the '
                                  'normalization, one image per projection also works).')

            if self.projector_type in [1, 11, 12, 2, 21, 22, 3, 13, 23, 33, 31, 32, 16, 26, 61, 62]:
                compact_ray_shift_size = 2 * int(self.n_rays_transaxial) * int(self.n_rays_axial) * int(self.nRowsD) * int(self.nColsD) * int(self.nHeads)
                detector_size = int(np.size(self.rayShiftsDetector))
                source_size = int(np.size(self.rayShiftsSource))
                if detector_size > 0 and detector_size != compact_ray_shift_size:
                    raise ValueError(f'rayShiftsDetector has an invalid size. Expected compact size {compact_ray_shift_size}, got {detector_size}.')
                if source_size > 0 and source_size != compact_ray_shift_size:
                    raise ValueError(f'rayShiftsSource has an invalid size. Expected compact size {compact_ray_shift_size}, got {source_size}.')
                if detector_size > 0 and source_size > 0 and detector_size != source_size:
                    raise ValueError('rayShiftsDetector and rayShiftsSource must have the same compact size.')

                if not (self.ellipsePower == 2 or np.isinf(self.ellipsePower)):
                    raise ValueError('ellipsePower must be 2 (elliptic cylinder) or Inf (box); other '
                                      'superellipse powers are not supported.')
                if self.ellipseRadiusX <= 0 or self.ellipseRadiusY <= 0 or self.ellipseRadiusZ <= 0:
                    raise ValueError('ellipseRadiusX, ellipseRadiusY and ellipseRadiusZ must all be greater than zero.')

        if self.FOVa_x > 0 and self.FOVa_y == 0:
            self.FOVa_y = self.FOVa_x
        if not self.CT and not self.SPECT and (self.FOVa_x >= self.diameter or self.FOVa_y >= self.diameter) and self.diameter > 0:
            print(f"Transaxial FOV is larger than the scanner diameter ({self.diameter})!")
        if not self.CT and not self.SPECT and self.axial_fov < (self.rings * self.cr_pz - self.cr_pz) and self.rings > 0:
            print("Axial FOV is too small, crystal ring(s) on the boundary have no slices!")
        if self.SPECT and math.sqrt(self.nRays) % 1 != 0:
            raise ValueError("With SPECT, options.nRays has to be a square")
        if self.SPECT and self.projector_type in [2, 12, 21, 22, 26, 62] and self.n_rays_transaxial * self.n_rays_axial > 1:
            raise ValueError('Multiple rays are not supported with the orthogonal distance-based projector (projector type 2) in SPECT. Use n_rays_transaxial = n_rays_axial = 1.')
        # Algorithm lists taken exactly from recNames.m's varPreCondIm/varPreCondMeas
        # (case 7/8): {MRAMLA, MBSREM, FISTA, FISTAL1, PKMA, SPS, PDHG, PDHGKL,
        # PDHGL1, PDDY, SAGA} for both image- and measurement-based preconditioning.
        if not(self.PDHG or self.PDHGKL or self.PDHGL1 or self.PDDY or self.PKMA or self.FISTA or self.FISTAL1 or self.MBSREM or self.SPS or self.MRAMLA or self.SAGA) and any(self.precondTypeImage):
            print("Image-based preconditioning selected, but the selected algorithm(s) do not support preconditioning. No preconditioning will be performed.")
            print("Supported algorithms are: MBSREM, MRAMLA, PKMA, SPS, PDHG, PDHGL1, PDHGKL, FISTA, FISTAL1, PDDY, SAGA")
            self.precondTypeImage = np.full((7, 1), False)

        if np.sum(self.precondTypeImage[0:3]) > 1:
            raise ValueError("Only one of the first 3 image-based preconditioners can be selected at a time!")

        if not(self.PDHG or self.PDHGKL or self.PDHGL1 or self.PDDY or self.PKMA or self.FISTA or self.FISTAL1 or self.MBSREM or self.SPS or self.MRAMLA or self.SAGA) and any(self.precondTypeMeas):
            print("Measurement-based preconditioning selected, but the selected algorithm does not support preconditioning. No preconditioning will be performed.")
            print("Supported algorithms are: MBSREM, MRAMLA, PKMA, SPS, PDHG, PDHGL1, PDHGKL, FISTA, FISTAL1, PDDY, SAGA")
            self.precondTypeMeas = np.full((2, 1), False)
        
        if not self.CT and not self.SPECT and self.span > self.ring_difference and self.NSinos > 1 and not self.use_raw_data:
            raise ValueError(f"Span value cannot be larger than ring difference ({self.ring_difference})!")
        
        if not self.CT and not self.SPECT and (self.span % 2 == 0 or self.span <= 0) and not self.use_raw_data:
            raise ValueError("Span value has to be odd and positive!")
        
        if not self.CT and not self.SPECT and self.ring_difference >= self.rings and not self.use_raw_data and self.rings > 0:
            print(f"Ring difference can be at most {self.rings - 1}. Setting it to the maximum possible.")
            self.ring_difference = self.rings - 1
        
        if not self.CT and not self.SPECT and self.ring_difference < 0 and not self.use_raw_data:
            raise ValueError("Ring difference has to be at least 0!")
        
        if not self.CT and not self.SPECT and self.Nang > self.det_w_pseudo / 2 and not self.use_raw_data and self.listmode == 0 and not self.useIndexBasedReconstruction:
            raise ValueError(f"Number of sinogram angles can be at most the number of detectors per ring divided by two ({self.det_w_pseudo / 2})!")

        if not self.CT and not self.SPECT and self.TotSinos < self.NSinos and not self.use_raw_data:
            raise ValueError(f"The numnber of sinograms used ({self.NSinos}) is larger than the total number of sinograms ({self.TotSinos})!")
        
        if not self.CT and not self.SPECT and (self.ndist_side > 1 and self.Ndist % 2 == 0 or self.ndist_side < -1 and self.Ndist % 2 == 0) and not self.use_raw_data:
            raise ValueError("ndist_side can be either 1 or -1!")
        
        if not self.CT and not self.SPECT and self.ndist_side == 0 and self.Ndist % 2 == 0 and not self.use_raw_data:
            raise ValueError("ndist_side cannot be 0 when Ndist is even!")
        # List-mode data (custom coordinates or index-based) can only be divided into subsets with subset types
        # 0 (sequential), 1 (every n-th event) and 3 (random). Other types (e.g. the default 8) are sinogram/projection-based
        # and cannot be used: they are rejected here, before any data is prepared, instead of being silently replaced.
        # (CT/SPECT are excluded: their projection-image subsets are never list-mode, even if a custom x is supplied.)
        if self.listmode and not self.CT and not self.SPECT and self.subsets > 1 and self.subsetType not in (0, 1, 3):
            raise ValueError(f'Subset type {self.subsetType} is not supported with list-mode and index-based data! '
                             'Only subset types 0 (sequential), 1 (every n-th event) and 3 (random) can be used when subsets > 1. '
                             'Set options.subsetType to 0, 1 or 3 (or use options.subsets = 1).')
        # The sinogram plane index of subset types 3, 6 and 7 (z_index) is stored as 16-bit
        if (not self.CT and not self.SPECT and not self.listmode and not self.useIndexBasedReconstruction and not self.use_raw_data
                and self.subsets > 1 and self.subsetType in (3, 6, 7) and self.NSinos > 65536):
            raise ValueError('Subset types 3, 6 and 7 support at most 65536 sinogram planes (the plane index is stored as 16-bit); '
                             'use another subset type, fewer planes (larger span) or a single subset.')
        # Subset type 6 groups n_angles degrees per subset (180 / n_angles subsets for 2D and 360 / n_angles for 3D data)
        if (not self.CT and not self.SPECT and not self.listmode and not self.useIndexBasedReconstruction and not self.use_raw_data
                and self.subsets > 1 and self.subsetType == 6):
            try:
                # Numeric scalars only (same as MATLAB, where [2] is a scalar): None and strings are rejected,
                # a list/tuple is accepted only when it holds exactly one numeric element
                nAngIn = self.n_angles
                if isinstance(nAngIn, (list, tuple)):
                    if len(nAngIn) != 1:
                        raise TypeError('n_angles must have exactly one element')
                    nAngIn = nAngIn[0]
                if not isinstance(nAngIn, (int, float, np.number, np.bool_, np.ndarray)):
                    raise TypeError('n_angles is not numeric')
                nAng = np.asarray(nAngIn, dtype=float)
                nAngOk = nAng.size == 1 and bool(np.isfinite(nAng.item())) and nAng.item() >= 1 and 180 % nAng.item() == 0
            except (TypeError, ValueError, AttributeError):
                nAngOk = False
            if not nAngOk:
                raise ValueError('Subset type 6 requires options.n_angles to be a positive number that divides 180 evenly!')
            if not isinstance(self.n_angles, (int, float)):
                self.n_angles = nAng.item()
        if self.useIndexBasedReconstruction and self.projector_type not in [1, 2, 3, 4, 11, 14, 12, 13, 21, 22, 23, 24, 31, 32, 33, 34, 41, 42, 43, 44]:
            raise ValueError('Index-based reconstruction only supports projector types 1-4!')
        if self.useIndexBasedReconstruction:
            # The indices point to the detector coordinates. Without them the reconstruction
            # cannot work (the library only reports an empty x and returns an all-zero image).
            for name, description in (('trIndex', 'the transaxial detector indices'), ('axIndex', 'the axial detector indices'),
                                      ('x', 'the transaxial detector coordinates (x- and y-coordinates of every detector, 2 x number of detectors)'),
                                      ('z', 'the axial detector coordinates (z-coordinates of the detector rings)')):
                value = getattr(self, name)
                if (all(np.size(v) == 0 for v in value) if isinstance(value, list) else np.size(value) == 0):
                    raise ValueError(f'Index-based reconstruction requires options.{name}, i.e. {description}, but it is empty! '
                                      'The indices of the events are in options.trIndex and options.axIndex (2 x number of events) while '
                                      'options.x and options.z must contain the coordinates of every detector the indices refer to. '
                                      'The coordinates can be obtained with omegatomo.projector.detcoord.getCoordinates (set options.use_raw_data = True '
                                      'temporarily), see e.g. gate_PET.py or Inveon_PET_main_listmode_example.py.')
            self._checkIndexBasedInputs()

        if self.Nt < 1:
            if isinstance(self.partitions, np.ndarray) and self.partitions.size > 0:
                self.Nt = self.partitions.size
            else:
                print("Number of time steps is less than one. Using one time step.")
                self.partitions = 1
                self.Nt = 1
        # self.Nt is only set later in addProjector, so detect dynamic data from SinM/partitions here
        nFrames = max(int(self.Nt), self._earlyFrameCount())
        if nFrames == 1 and (self.temporal_smoothness or self.temporalTV):
            print('Temporal regularization selected, but using static data. No temporal regularization will be done.')
            self.temporal_smoothness = False
            self.temporalTV = False
        elif nFrames > 1 and self.temporal_smoothness and self.temporalTV:
            raise ValueError('Both temporal smoothness prior and temporal TV selected! Select only one!')
        if nFrames > 1 and self.ASD_POCS and (self.temporal_smoothness or self.temporalTV):
            raise ValueError('Temporal priors are not supported with ASD-POCS')
        # The CPU library (CPU_matrixfree_lib) has no per-timestep handling of the measurements, coordinates or corrections
        if nFrames > 1 and self.useCPU:
            raise ValueError('Dynamic (multi-frame) reconstruction is not supported with the CPU implementation!')
        if self.start > self.end:
            raise ValueError("Start time is later than end time!")
        
        if self.start > self.tot_time:
            raise ValueError("Start time is larger than the total time of the measurement!")
        
        if self.Niter < 1:
            print("Number of iterations is less than one! Using one iteration.")
            self.Niter = 1
        if self.subsets < 1:
            print("Number of subsets is less than one! Using one subset.")
            self.subsets = 1

        # Port of setMissingValues.m:370-383: saveNIter is reset when save_iter (save every
        # iteration) is requested, and any entries that are no longer reachable given the
        # (possibly just-clamped) Niter are trimmed off, so it stays consistent with how
        # recomain.py sizes the saved-iteration outputs (options.saveNIter.size).
        if self.save_iter:
            self.saveNIter = np.empty(0, dtype = np.uint32)
        if self.saveNIter.size > 0 and (self.Niter - 1) <= np.max(self.saveNIter):
            loc = int(np.argmax(self.saveNIter >= (self.Niter - 1)))
            if loc > 0:
                self.saveNIter = self.saveNIter[:loc]
            else:
                self.saveNIter = np.empty(0, dtype = np.uint32)
        if self.saveNIter.dtype != np.uint32:
            self.saveNIter = self.saveNIter.astype(np.uint32)

        if self.useMultiResolutionVolumes and not self.useEFOV:
            print("Multi-resolution reconstruction selected, but extended FOV is not selected! Disabling multi-resolution volumes.")
            self.useMultiResolutionVolumes = False
        
        if (self.LSQR or self.CGLS) and self.useMultiResolutionVolumes:
            raise ValueError("Multi-resolution reconstruction is not supported with LSQR or CGLS!")
        if self.FDK and self.storeFP:
            print('Forward projections cannot be stored with FDK/FBP!')
            
        if not self.CT and not self.SPECT and self.det_per_ring == self.det_w_pseudo and self.fill_sinogram_gaps:
            raise ValueError('Gap filling is only supported with pseudo detectors!')
        if not self.largeDim and self.x0.size == 0:
            if not self.CT:
                print('Initial value is an empty array, using the default values (1)')
                self.x0 = np.ones((self.Nx, self.Ny, self.Nz), dtype=np.float32, order='F')
            else:
                print('Initial value is an empty array, using the default values (1e-4)')
                self.x0 = np.ones((self.Nx, self.Ny, self.Nz), dtype=np.float32, order='F') * 1e-4
        if not self.largeDim and self.x0.size < self.Nx * self.Ny * self.Nz and not self.useEFOV:
            raise ValueError(f"Initial value has a matrix size smaller ({np.prod(self.x0.shape)}) than the actual image size ({self.Nx*self.Ny*self.Nz})!")
        if not self.largeDim and self.x0.size > self.Nx * self.Ny * self.Nz and not self.useEFOV:
            print(f"Initial value has a matrix size larger ({np.prod(self.x0.shape)}) than the actual image size ({self.Nx*self.Ny*self.Nz})! Attempting automatic resize.")
            try:
                from skimage.transform import resize #scikit-image
                self.x0 = resize(self.x0, (self.Nx, self.Ny, self.Nz))
            except ModuleNotFoundError:
                print('skimage package not found! Unable to perform automatic resize! Install scikit-image package with "pip install scikit-image".')
        if self.TV_use_anatomical and self.TV and not os.path.exists(self.TV_referenceImage) and self.MAP and not isinstance(self.TV_referenceImage, np.ndarray):
            raise FileNotFoundError('Anatomical reference image for TV was not found on path!')
        if self.NLM_use_anatomical and self.NLM and not os.path.exists(self.NLM_referenceImage) and self.MAP and not isinstance(self.NLM_referenceImage, np.ndarray):
            raise FileNotFoundError('Anatomical reference image for NLM was not found on path!')
        if self.RDP_use_anatomical and self.RDP and self.RDPIncludeCorners and not os.path.exists(self.RDP_referenceImage) and self.MAP and not isinstance(self.RDP_referenceImage, np.ndarray):
            raise FileNotFoundError('Reference image for RDP was not found on path!')
        if self.precondTypeImage[2] and not os.path.exists(self.referenceImage) and not isinstance(self.referenceImage, np.ndarray):
            raise FileNotFoundError('Reference image for precondititiong was not found on path!')
        if self.RDP_use_anatomical and self.RDP and not self.RDPIncludeCorners:
            raise ValueError('Reference image for RDP is only supported with options.RDPIncludeCorners = True')
        if self.implementation == 2 and self.useCPU and self.RDP and self.RDPIncludeCorners:
            raise ValueError('RDP with include corners is supported only on OpenCL and CUDA!')
        if self.hyperbolic and self.implementation != 2:
            raise ValueError('Hyperbolic prior is only available when using implementation 2!')
        elif self.implementation == 2 and self.TV and self.TVtype == 3:
            # Port of the TV type 3 handling in OMEGA_error_check.m: TV type 3 is really the
            # hyperbolic prior when using implementation 2, so switch the
            # active prior over before prepass.py computes any prior weights
            # (TVPrepass/etc., called later from prepassPhase) and before the
            # prior mutual-exclusion check below counts the selected priors.
            self.TV = False
            self.hyperbolic = True
            if self.TV_use_anatomical:
                print('Hyperbolic prior does not support anatomic weighting at the moment when using implementation 2')
                self.TV_use_anatomical = False
        if self.TV and self.TVtype == 2 and not self.TV_use_anatomical:
            print('Using TV type = 2, but no anatomical reference set. Using TV type = 1 instead!')
            self.TVtype = 1
        if self.projector_type not in [1, 2, 3, 4, 5, 6, 11, 14, 12, 13, 16, 21, 22, 23, 24, 26, 31, 32, 33, 34, 41, 42, 43, 44, 45, 51, 15, 54, 55, 61, 62, 66]:
            raise ValueError('The selected projector type is not supported!')
        if (self.attenuation_correction and self.CT_attenuation and self.useMultiResolutionVolumes and self.SPECT):
            if self.projector_type not in (1, 2, 6, 11, 21, 22, 66):
                raise ValueError('Multi-resolution image-domain attenuation requires SPECT projector type 1, 2, or 6 for both forward and backward projection.')
            if self.implementation == 2 and self.useCPU:
                raise ValueError('Multi-resolution image-domain attenuation is not implemented in the native C++ CPU reconstruction path.')
        if self.APLS and self.MAP and not isinstance(self.APLS_ref_image, np.ndarray) and not os.path.exists(self.APLS_ref_image):
            raise FileNotFoundError('APLS selected, but the anatomical reference image was not found on path!')
        if np.size(self.epps) > 1:
            print('Epsilon has to be a scalar value! Using the default value (1e-6).')
            self.epps = 1e-6
        if self.epps <= 0:
            print('Epsilon value is zero or less than zero; must be a positive value. Using the default value (1e-6).')
            self.epps = 1e-6
        if 'sigma' in self.__dict__ and 'NLMsigma' not in self.__dict__:
            # The NLM filter parameter is options.NLMsigma (sigma was used in older examples/MATLAB); use sigma as a fallback
            self.NLMsigma = self.sigma
            if self.NLM:
                print('options.sigma is used as the NLM filter parameter; in the future use options.NLMsigma instead')
        # if self.projector_type in [5, 4, 34, 24, 44, 14, 41, 42, 43, 15, 45, 54, 51, 55] and self.useCPU:
        #     raise ValueError('The selected projector type is not supported with CPU implementation!')
        if getattr(self, 'ProxRDP', False) or getattr(self, 'ProxNLM', False):
            raise ValueError('ProxRDP and ProxNLM have been removed. Use RDP or NLM instead.')
        if np.sum(self.precondTypeImage) == 0 and (self.PKMA or self.MRAMLA or self.MBSREM):
            print('No image-based preconditioner selected with PKMA/MRAMLA/MBSREM. EM preconditioner is highly recommended!')
        elif (self.PKMA or self.MRAMLA or self.MBSREM) and not np.any(np.ravel(self.precondTypeImage)[[i for i in (0, 1, 2, 6) if i < np.size(self.precondTypeImage)]]):
            # Only the momentum-like, gradient-based and/or filtering-based preconditioners (indices 3-5) are selected
            print('Only the momentum-like, gradient-based or filtering-based image preconditioner selected with PKMA/MRAMLA/MBSREM. These do not normalize the step size. Using them together with the EM preconditioner is highly recommended!')
        if not self.CT and not self.SPECT and self.reconstruct_trues and self.reconstruct_scatter:
            print('Both reconstruct trues and scatter selected, reconstructing only trues.')
            self.reconstruct_scatter = False
        if (self.CGLS or self.LSQR) and self.subsets > 1:
            print('CGLS or LSQR do not support subsets! Setting subsets to 1.')
            self.subsets = 1
        if self.subsets <= 0:
            print('Subsets set to 0 or less than 0. Setting subsets to 1.')
            self.subsets = 1
        if self.TOF_bins > 1 and self.TOF_bins_used == 1 and not self.CT and not self.SPECT:
            print('Summing TOF bins.')
            # self.TOF_bins = self.TOF_bins_used
        
        if self.useCPU and self.projector_type not in (1, 11) and self.implementation == 2:
            raise ValueError('Selected projector type is not supported with CPU implementation!')
        # Projector type 2 is rejected also as the forward or backward projector of a combined type (e.g. 12, 21, 23, 24, 42)
        if self.CT and (self.projector_type == 2 or (self.projector_type > 10 and (self.projector_type // 10 == 2 or self.projector_type % 10 == 2))):
            raise ValueError('Projector type 2 (orthogonal distance) is not supported with CT (also as the forward or backward projector of a combined projector type)!')
        
        if self.projector_type in [5, 55, 15, 51, 45, 54] and not self.CT:
            raise ValueError('Projector type 5 is only supported with CT data!')
        
        if self.projector_type in (6, 16, 26, 61, 62, 66) and not self.SPECT:
            raise ValueError('Projector type 6 is only supported with SPECT data!')
            
        if self.projector_type not in (1, 2, 6, 11, 16, 21, 22, 26, 61, 62, 66) and self.SPECT:
            raise ValueError('SPECT only supports projector types 1, 2 and 6, plus supported hybrid variants!')

        if self.SPECT and self.projector_type in (12, 21, 16, 61, 26, 62):
            print('Warning: The forward and backward projector types differ. The backprojector is not the exact adjoint of the forward projector, so gradient-based algorithms will use inexact gradients.')

        if self.projector_type in (6, 16, 26, 61, 62, 66):
            if self.subsets > 1 and self.subsetType < 8:
                raise ValueError('Subset types 0-7 are not supported with projector type 6!')
        elif self.SPECT and self.subsets > 1 and self.subsetType < 8:
            raise ValueError('Subset types 0-7 are not supported with SPECT data. Use subset types 8-11.')

        if self.FDK and (self.Niter > 1 or self.subsets > 1):
            if self.largeDim:
                self.Niter = 1
            else:
                print('When using FDK/FBP, the number of iterations and subsets must be set as 1. Setting both to 1.')
                self.subsets = 1
                self.Niter = 1
        if self.CT and self.offsetCorrection and self.useHelical:
            raise ValueError('Offset correction is not supported with helical CT!')
        if self.offsetSqrtWeights is not None and not isinstance(self.offsetSqrtWeights, (bool, int, np.bool_, np.integer)):
            raise ValueError('options.offsetSqrtWeights must be either None (automatic), True or False!')
        if self.CT and self.offsetCorrection and self.FDK and not (np.isscalar(self.offsetFDKDelta) and self.offsetFDKDelta > 0.):
            raise ValueError('options.offsetFDKDelta must be a positive scalar (mm)!')
        if self.CT and self.offsetCorrection and self.subsets > 1 and self.subsetType > 0 and self.subsetType < 8:
            raise ValueError('Offset correction is not supported with subset types 1-7! Use subset type 0 or the projection-based subset types 8-11.')
        if self.largeDim:
            if not self.PDHG and not self.FDK and not self.PKMA and not self.PDDY and not self.PDHGL1 and not self.PDHGKL:
                raise ValueError('Large dimension support is only available for PDHG, PKMA, and FDK!')
            if self.MRP and self.useCPU:
                raise ValueError('The median root prior with largeDim requires a GPU backend!')
            if self.quad or self.Huber or self.weighted_mean or self.FMH or self.ProxTV or self.TGV or self.L or self.AD or self.APLS:
                raise ValueError('Large dimension support is only available for non-local methods, RDP, GGMRF, hyperbolic prior and TV!')
            if self.projector_type in [45, 15, 5, 55, 54, 51, 2, 3]:
                raise ValueError('Large dimension support is only for projector types 4 and 14!')
            # Anatomical weighting is not supported by largeDim
            if self.RDP and self.RDP_use_anatomical:
                raise ValueError('Anatomical weighting for RDP (RDP_use_anatomical) is not supported with largeDim!')
            if self.TV and self.TV_use_anatomical:
                raise ValueError('Anatomical weighting for TV (TV_use_anatomical) is not supported with largeDim!')
            if self.NLM and self.NLM_use_anatomical:
                raise ValueError('Anatomical weighting for NLM (NLM_use_anatomical) is not supported with largeDims!')
            # Counts the elements, so that a 3D mask given as a vector is rejected too
            if np.asarray(self.maskBP).size > int(np.asarray(self.Nx).flat[0]) * int(np.asarray(self.Ny).flat[0]):
                raise ValueError('A 3D backprojection/prior mask is not supported with largeDim! Use a 2D (transaxial) mask instead.')
            # largeDim always needs at least two subvolumes (0 = not set uses 32)
            if int(np.asarray(self.nChunks).flat[0]) == 1:
                raise ValueError('largeDim needs at least two subvolumes: set options.nChunks above 1, or leave it unset (0) for 32 subvolumes!')
            # The FISTA acceleration stores the previous iterate, but with largeDim the image is processed in chunks
            if self.FISTA_acceleration:
                raise ValueError('FISTA acceleration (FISTA_acceleration) is not supported with largeDim!')
            # The stored prior gradient used between the regEveryIter computations belongs to another image chunk
            if self.regEveryIter > 1:
                raise ValueError('regEveryIter > 1 is not supported with largeDim!')
        # The exact PDDY iteration is implemented for one subset only, without image-based preconditioning or adaptive step sizes
        if self.PDDY:
            if self.subsets > 1 or self.stochasticSubsetSelection or self.largeDim:
                raise ValueError('PDDY is only supported without subsets!')
            if np.any(self.precondTypeImage):
                raise ValueError('Image-based preconditioners are not supported with PDDY!')
            if self.PDAdaptiveType > 0:
                raise ValueError('Adaptive step sizes are not supported with PDDY!')
        if (isinstance(self.curvatureRefresh, (bool, np.bool_)) or not np.isscalar(self.curvatureRefresh)
                or not np.isreal(self.curvatureRefresh) or self.curvatureRefresh < 0
                or self.curvatureRefresh != np.floor(self.curvatureRefresh)):
            raise ValueError('curvatureRefresh must be a non-negative integer!')
        self.curvatureRefresh = int(self.curvatureRefresh)
        if self.PWLS:
            if not self.CT:
                raise ValueError('PWLS is only supported with CT data!')
            pwlsOther = [name for name in ("OSEM", "MRAMLA", "RAMLA", "RBI", "ROSEM", "DRAMA", "COSEM", "ECOSEM", "ACOSEM", "LSQR", "CGLS", "FDK",
                                           "FISTA", "FISTAL1", "OSL_OSEM", "MBSREM", "BSREM", "OSL_RBI", "ROSEM_MAP", "PKMA", "SPS", "SART",
                                           "ASD_POCS", "SAGA", "BB", "PDHGL1", "PDHGKL") if getattr(self, name, False)]
            if not (self.PDHG or self.PDDY) or len(pwlsOther) > 0 or self.OSL_COSEM > 0 or getattr(self, 'ProxTGV', False):
                raise ValueError('PWLS is only supported with PDHG and PDDY!')
            if len(self.precondTypeMeas) > 1 and self.precondTypeMeas[1]:
                raise ValueError('The filtering-based measurement preconditioner (precondTypeMeas[1]) is not supported with PWLS. Use the diagonal one (precondTypeMeas[0]) instead!')
            if self.PDAdaptiveType > 0:
                raise ValueError('Adaptive step sizes (PDAdaptiveType > 0) are not supported with PWLS!')
            if self.largeDim:
                raise ValueError('PWLS is not supported with largeDim!')
            if (self.implementation == 2 and self.useCPU) or self.implementation == 4:
                raise ValueError('PWLS is not supported with the CPU implementation!')
            if self.normalization_correction:
                raise ValueError('PWLS is not supported with CT normalization correction (options.normalization_correction) yet!')
            if nFrames > 1:
                raise ValueError('PWLS is not supported with dynamic (multi-frame) data!')
            if not self.loadTOF:
                raise ValueError('PWLS is not supported when the measurements are not stored on the device (options.loadTOF = False)!')
            if self.PWLSElectronicNoise < 0:
                raise ValueError('PWLSElectronicNoise (electronic noise variance) must be zero or positive!')
        # The FMH neighborhood lines (directions and their weights) are defined for a cubic neighborhood. A single-slice
        # image uses Ndz = 0
        if self.FMH and self.MAP:
            NdzFMH = 0 if np.ravel(self.Nz)[0] == 1 else self.Ndz
            if self.Ndx != self.Ndy or (NdzFMH != 0 and NdzFMH != self.Ndx):
                raise ValueError('FMH requires Ndx == Ndy and Ndz equal to 0 or Ndx!')
        if self.useCUDA and self.useCPU:
            raise ValueError('Both CUDA and CPU selected! Select only one!')
        if self.deviceNum < 0:
            raise ValueError('Device number (options.use_device) has to be zero or positive!')

        if self.TOF_bins_used > 1 and self.use_raw_data and not self.CT and not self.SPECT:
            raise ValueError('TOF data is only available with sinogram data. Disable raw data (options.use_raw_data = False).')

        if self.TOF_bins_used > 1 and (self.projector_type not in [1, 11, 2, 22, 12, 21, 23, 32, 24, 42, 3, 33, 31, 13, 4, 44, 41, 14, 43, 34]) and not self.CT and not self.SPECT:
            raise ValueError('TOF is currently only supported with improved Siddon (projector_type = 1), orthogonal distance-based ray tracer (projector_type = 2), volume of intersection (projector_type = 3) and interpolation-based projector (projector_type = 4)')
        
        if self.TOF_bins_used > 1 and self.TOF_width <= 0 and not self.CT and not self.SPECT:
            raise ValueError('TOF width (self.TOF_width) must be greater than zero.')
        
        if self.TOF_bins_used > 1 and self.TOF_FWHM == 0 and not self.CT and not self.SPECT:
            raise ValueError('TOF enabled, but the TOF FWHM (self.TOF_FWHM) is zero. FWHM must be nonzero.')
        
        if self.corrections_during_reconstruction and (self.scatter_correction or self.randoms_correction) and (self.PDHG or self.PDHGL1 or self.FISTA or self.LSQR or self.CGLS or self.FISTAL1 or self.PDDY):
            if self.precorrect is not None and not self.precorrect:
                raise ValueError('Randoms/scatter correction cannot be applied during the reconstruction with the selected algorithm and the measurement data has to be precorrected! '
                                 'Set precorrect = True (or leave it unset) or disable the randoms/scatter correction.')
            if self.precorrect is None:
                self.precorrect = True
            self.ordinaryPoisson = False
            print('Randoms/scatter correction cannot be applied during the reconstruction with the selected algorithm! The measurement data will be precorrected instead.')
        if self.useIndexBasedReconstruction and (self.randoms_correction or (self.scatter_correction and not self.subtract_scatter)) and self.TOF_bins > 1:
            # Subtracted scatter is the per-event additive term, which is allowed with TOF (the value of the TOF bin of the event)
            raise ValueError('Randoms and/or multiplicative scatter correction cannot be used with index-based reconstruction with TOF data!')
        self._checkListModeScatter()
        if self.maskFP.size > 1 and self.subsetType in (3, 6, 7):
            raise ValueError('Forward projection mask is only available with subset types 1, 2, 4, 5, and >= 8')
        if not self.CT and not self.SPECT:
            if not self.use_raw_data and ((self.sampling % 2 > 0 and self.sampling != 1) or self.sampling < 0):
                raise ValueError('Sampling rate has to be divisible by two and positive or one!')
            if self.use_raw_data and ((self.sampling_raw % 2 > 0 and self.sampling_raw != 1) or self.sampling_raw < 0):
                raise ValueError('Sampling rate has to be divisible by two and positive or one!')
        
        # Single scatter simulation (SSS) based PET scatter correction checks
        if getattr(self, 'computePETScatter', False):
            self._checkSSSOptions()
        if self.precondTypeMeas[1] and (self.subsetType < 8 and not(self.subsetType == 4) and not(self.subsetType == 0)):
            raise ValueError('Filtering-based preconditioner only works with subset types 0, 4 and 8-11!')
        if self.CT and (self.COSEM or self.ECOSEM or self.ACOSEM or self.OSL_COSEM > 0):
            raise ValueError('COSEM, ECOSEM, ACOSEM and OSL-COSEM are not supported with CT data (no transmission tomography formulation).')
        if self.useCPU and self.ECOSEM:
            raise ValueError('ECOSEM is not supported with CPU!')
        if self.NLM_use_anatomical and self.useCPU and self.NLM:
            raise ValueError('Reference image weighting for NLM is not supported with CPU!')
        if self.useIndexBasedReconstruction and self.useCPU:
            raise ValueError('Index-based reconstruction is not supported on CPU!')
        if self.useCPU and self.listmode and self.TOF_bins_used > 1 and not self.CT and not self.SPECT:
            raise ValueError('List-mode TOF reconstruction is not supported with the CPU implementation!')
        if self.useCPU and self.largeDim:
            raise ValueError('Large dimension support is not supported with the CPU implementation!')
        # Raw data (detector pair data, GPU -DRAW) is not supported by the CPU projector. List-mode data (custom coordinates or
        # index-based, self.listmode is already set by addProjector) may also have use_raw_data set, it is not raw data in this sense
        if self.useCPU and self.use_raw_data and not self.listmode and not self.CT and not self.SPECT:
            raise ValueError('Raw data reconstruction is not supported with the CPU implementation!')
        # The CPU projector never applies the CT normalization (GPU: -DNORM). This check is not gated on an algorithm, so that
        # it also covers the projection operator (forwardProject/backwardProject)
        if self.CT and self.normalization_correction and ((self.implementation == 2 and self.useCPU) or self.implementation == 4):
            raise ValueError('CT normalization is not supported with the CPU implementation!')
        # The CPU projector has no per-subset offset for subset type 0
        if ((self.implementation == 2 and self.useCPU) or self.implementation == 4) and self.subsetType == 0 and self.subsets > 1 and not self.listmode:
            raise ValueError('Subset type 0 with more than one subset is not supported with the CPU implementation!')
        if self.useCPU and (self.ProxTV or self.TGV):
            raise ValueError('Proximal TV and TGV are not supported with the CPU implementation!')
        if self.useCPU and self.NLM and (self.NLAdaptive or self.NLMaxWeight):
            raise ValueError('Adaptive NLM and NLM maximum weight are not supported with the CPU implementation!')
        # The sensitivity image of list-mode data has to include the same corrections as the measured events. The normalization
        # is applied to all detector pairs either with the normalization sinogram that is looked up for each pair (index-based
        # data without options.xSens and options.zSens, see loadCorrections) or with a pair table (options.normSens, any list-mode
        # data). Dynamic data has the normalization disabled (loadCorrections).
        if self.listmode and not self.CT and not self.SPECT and self.compute_sensitivity_image:
            if self.normalization_correction and self._earlyFrameCount() <= 1:
                if self.useCPU:
                    raise ValueError('Normalization correction in the sensitivity image of list-mode data is not supported with the CPU implementation! '
                                     'Disable the normalization correction or use GPU.')
                self._checkNormSensTable()
            if self.additionalCorrection or (self.scatter_correction and not self.subtract_scatter):
                raise ValueError('Multiplicative scatter correction (options.scatter_correction with options.subtract_scatter = False) or a '
                                  'correction vector (options.additionalCorrection) is not supported in the sensitivity image of list-mode data! '
                                  'Disable the correction or the sensitivity image.')
        if self.useCPU and self.useMultiResolutionVolumes:
            raise ValueError('Multi-resolution reconstruction is not supported with the CPU implementation')
        if self.useCPU:
            print('CPU functionality is limited and might not work correctly in all cases! Use at your own risk!')
        if self.useHelical and self.projector_type not in (4, 5, 44, 45, 54, 55):
            raise ValueError('Only projector types 4, 5, 44, 45, 54 and 55 are supported with curved helical data!')
        if self.useHelical and self.useParallelBeam:
            raise ValueError('Parallel beam is not supported with curved helical data!')
        if self.CT and self.useParallelBeam and (self.projector_type % 10 == 5 or (self.projector_type >= 10 and self.projector_type // 10 == 5)):
            raise ValueError('Parallel beam is not supported with projector type 5!')
        if (self.projector_type if self.projector_type < 10 else self.projector_type // 10) == 5:
            nColsFP = self.NVOXELSFP
            if isinstance(nColsFP, (float, np.floating)) and np.isfinite(nColsFP) and float(nColsFP).is_integer():
                nColsFP = int(nColsFP)
            if isinstance(nColsFP, (bool, np.bool_)) or not isinstance(nColsFP, (int, np.integer)) or nColsFP < 1:
                raise ValueError('NVOXELSFP must be an integer >= 1 (the number of detector columns computed by each thread in the type 5 forward projection)!')
            self.NVOXELSFP = int(nColsFP)
        # The backprojector is the second digit of a two-digit projector type
        if self.projector_type == 5 or (self.projector_type >= 10 and self.projector_type % 10 == 5):
            nVoxZ5 = self.NVOXELS5
            if isinstance(nVoxZ5, (float, np.floating)) and np.isfinite(nVoxZ5) and float(nVoxZ5).is_integer():
                nVoxZ5 = int(nVoxZ5)
            if isinstance(nVoxZ5, (bool, np.bool_)) or not isinstance(nVoxZ5, (int, np.integer)) or nVoxZ5 < 1:
                raise ValueError('NVOXELS5 must be an integer >= 1 (the number of voxels in the axial direction computed by each thread in the type 5 backprojection)!')
            self.NVOXELS5 = int(nVoxZ5)
        if self.CT and self.useParallelBeam and (self.useCPU or self.implementation == 4):
            raise ValueError('Parallel beam is not supported with the CPU implementation!')
        if self.subsetType == 12 and not self.offsetCorrection:
            raise ValueError('Subset type 12 can only be used with offset correction (options.offsetCorrection = true).')
        if self.useHelical and self.offsetCorrection:
            raise ValueError('Offset correction is not supported with curved helical data!')
        if self.offangle > 0 and self.useHelical:
            print('Rotation is not yet supported with helical CT data')
        if self.useHelical and self.useCPU:
            raise ValueError('Helical CT is not supported with the CPU implementation!')
        if self.useHelical and self.FDK:
            raise ValueError('FDK/FBP is not supported with curved helical CT!')
        if self.CT and self.useHelical and self.helicalRadius <= 0:
            raise ValueError('Helical reconstruction requires options.helicalRadius (the radius of the circle formed by the curved detector array, in mm) to be set!')
            
        varNeg = ['LSQR','CGLS','FDK','SART']
        neg = [name for name in varNeg if getattr(self, name, False)]
        if len(neg) > 0:
            self.enforcePositivity = False
            
        # Only one algorithm and one prior can be selected at a time (also checked when the settings are not printed)
        if not (self.compute_normalization or self.only_sinos):
            algorithms = [
                "OSEM", "MRAMLA", "RAMLA", "RBI", "ROSEM", "DRAMA", "COSEM", "ECOSEM", "ACOSEM", "LSQR", "CGLS", "FDK", "FISTA", "FISTAL1",
                "OSL_OSEM", "MBSREM", "BSREM", "OSL_RBI", "OSL_COSEM", "ROSEM_MAP", "PKMA", "SPS", "SART", "ASD_POCS", "SAGA", "BB",
                "PDHG", "PDHGL1", "PDDY", "PDHGKL" ]

            varPrior = ['MRP','quad','Huber','L','FMH','weighted_mean','TV','hyperbolic','AD','APLS','TGV','NLM','RDP','GGMRF','ProxTV','custom']
            priors = [name for name in varPrior if getattr(self, name, False)]

            enabled_algorithms = [name for name in algorithms if getattr(self, name, False)]

            if len(enabled_algorithms) > 1:
                raise ValueError(f"Multiple reconstruction algorithms selected: {enabled_algorithms}")
            if len(enabled_algorithms) == 0:
                self.builtin = False
            # Without a MAP algorithm the priors are disabled (with a warning) by _checkAlgorithmSelection, as in MATLAB
            if len(priors) > 1 and self.MAP:
                raise ValueError(f"Multiple priors selected: {priors}")

        if self.verbose > 0:
            if self.use_ASCII and self.use_machine == 0:
                dispi = 'Using ASCII data'
            elif self.use_root and self.use_machine == 0:
                dispi = 'Using ROOT data'
            # elif self.use_binary and self.use_machine == 0:
            #     dispi = 'Using BINARY data'
            elif self.use_machine == 1:
                dispi = 'Using data obtained from list-mode file'
            elif self.use_machine == 2:
                dispi = 'Using scanner created sinogram data'
            elif self.use_machine == 3:
                dispi = 'Using 32-bit list-mode data'
            else:
                dispi = 'Using user-input data'
            
            if self.TOF_bins_used > 1 and self.TOF_FWHM > 0:
                dispi = f"{dispi} with TOF ({self.TOF_bins_used} bins)." if dispi else f"With TOF ({self.TOF_bins_used} bins)."
            else:
                dispi = f"{dispi}." if dispi else "."
            
            if dispi != ".":
                print(dispi)
            
            # if self.only_sinos:
            #     print('Loading only data.')
            nxPrint = np.asarray(self.Nx).reshape(-1)
            nyPrint = np.asarray(self.Ny).reshape(-1)
            nzPrint = np.asarray(self.Nz).reshape(-1)
            if self.useMultiResolutionVolumes:
                # The printed size is the total size along each axis: the main
                # volume plus the adjoining low-resolution multi-resolution
                # volumes (low-resolution voxels counted as they are).
                if nxPrint.size > 1:
                    if nxPrint.size == 7:
                        Nx = int(nxPrint[0]) + int(nxPrint[3]) + int(nxPrint[4])
                        Ny = int(nyPrint[0]) + int(nyPrint[5]) + int(nyPrint[6])
                        Nz = int(nzPrint[0]) + int(nzPrint[1]) + int(nzPrint[2])
                    elif nxPrint.size == 5:
                        Nx = int(nxPrint[0]) + int(nxPrint[1]) + int(nxPrint[2])
                        Ny = int(nyPrint[0]) + int(nyPrint[3]) + int(nyPrint[4])
                        Nz = int(nzPrint[0])
                    elif nxPrint.size == 3:
                        Nx = int(nxPrint[0])
                        Ny = int(nyPrint[0])
                        Nz = int(nzPrint[0]) + int(nzPrint[1]) + int(nzPrint[2])
                    else:
                        Nx = int(nxPrint[0])
                        Ny = int(nyPrint[0])
                        Nz = int(nzPrint[0])
                else:
                    # Scalar fallback (before setUpCorrections): reproduces the
                    # rounding of setUpCorrections, i.e. the original size plus
                    # the two side volumes (NxM2 = round(extension / dxM) * 2,
                    # with dxM the low-resolution voxel size).
                    from omegatomo.util.matlabRound import matlabRound

                    def _exactTotal(nOrig, fovOrig, fovExt, scale):
                        # Returns (total, extensionIsTooSmall); total is None
                        # if the FOV values are unusable.
                        try:
                            fo = np.asarray(fovOrig, dtype=np.float64).reshape(-1)
                            fe = np.asarray(fovExt, dtype=np.float64).reshape(-1)
                            if fo.size != 1 or fe.size != 1:
                                return None, False
                            nM = int(matlabRound(float(nOrig) * scale))
                            if fo[0] <= 0 or nM <= 0:
                                return None, False
                            dM = fo[0] / nM
                            nM2 = int(matlabRound((fe[0] - fo[0]) / 2 / dM)) * 2
                            if nM2 <= 0:
                                return int(nOrig), True
                            return int(nOrig) + nM2, False
                        except (TypeError, ValueError):
                            return None, False

                    mrScale = float(self.multiResolutionScale)
                    NxApprox = int(self.NxOrig) + int(matlabRound((int(nxPrint[0]) - int(self.NxOrig)) * mrScale))
                    NyApprox = int(self.NyOrig) + int(matlabRound((int(nyPrint[0]) - int(self.NyOrig)) * mrScale))
                    NzApprox = int(self.NzOrig) + int(matlabRound((int(nzPrint[0]) - int(self.NzOrig)) * mrScale))
                    Nx = int(nxPrint[0])
                    Ny = int(nyPrint[0])
                    Nz = int(nzPrint[0])
                    if self.transaxialEFOV:
                        NxE, smallX = _exactTotal(self.NxOrig, self.FOVxOrig, self.FOVa_x, mrScale)
                        NyE, smallY = _exactTotal(self.NyOrig, self.FOVyOrig, self.FOVa_y, mrScale)
                        if smallX or smallY:
                            # Too small an extension disables transaxial EFOV
                            Nx = int(self.NxOrig)
                            Ny = int(self.NyOrig)
                        else:
                            Nx = NxE if NxE is not None else NxApprox
                            Ny = NyE if NyE is not None else NyApprox
                    if self.axialEFOV:
                        NzE, smallZ = _exactTotal(self.NzOrig, self.axialFOVOrig, self.axial_fov, mrScale)
                        if smallZ:
                            Nz = int(self.NzOrig)
                        else:
                            Nz = NzE if NzE is not None else NzApprox
            else:
                Nx = int(nxPrint[0])
                Ny = int(nyPrint[0])
                Nz = int(nzPrint[0])
            
            if not (self.compute_normalization or self.only_sinos):
                AFinstalled = False
                if self.useAF:
                    try:
                        import arrayfire as af
                        AFinstalled = True
                    except (ImportError, OSError, RuntimeError):
                        print('ArrayFire package not found! ArrayFire features are not supported. You can install ArrayFire package with "pip install arrayfire".')
                        AFinstalled = False
                if AFinstalled and not self.useCPU:
                    dispaus = f"Using implementation {self.implementation} with "
                    description, _platformName = self._afDeviceInfo()
                    dispaus += description
                    print(dispaus)
                elif self.useCPU:
                    print('Using CPU-based reconstruction')
                else:
                    print('Selected device number is ' + str(self.deviceNum))
                    
                # Check how many are True
                if len(enabled_algorithms) == 0:
                    print("No reconstruction method selected! If you are using custom reconstruction, ignore this warning")
                else:
                    print(f"{enabled_algorithms[0]} reconstruction method selected.")
                    
                if len(priors) > 0:
                    if not self.NLM:
                        print(f"{priors[0]} prior selected.")
                    else:
                        if self.NLTV:
                            print(f"{priors[0]} prior selected with NLTV.")
                        elif self.NLRD:
                            print(f"{priors[0]} prior selected with NLRD.")
                        elif self.NLLange:
                            print(f"{priors[0]} prior selected with NL Lange.")
                        elif self.NLGGMRF:
                            print(f"{priors[0]} prior selected with NLGGMRF.")
                        elif self.NLGM:
                            print(f"{priors[0]} prior selected with NL Geman-McClure.")
                        elif self.NLM_MRP:
                            print(f"{priors[0]} prior selected with filtering mode.")
                        else:
                            print(f"{priors[0]} prior selected.")
                        if self.NLAdaptive:
                            print('Using adaptive weighting.')
                    
                
                if self.projector_type == 1 and not self.precompute_lor:
                    if self.implementation == 1:
                        print("Improved Siddon's algorithm selected with 1 ray.")
                    else:
                        ray = 'rays' if self.n_rays_transaxial > 1 else 'ray'
                        aray = 'rays' if self.n_rays_axial > 1 else 'ray'
                        print(f"Improved Siddon's algorithm selected with {self.n_rays_transaxial} transaxial {ray} and {self.n_rays_axial} axial {aray}.")
                elif self.projector_type == 1 or self.projector_type == 11:
                    print("Improved Siddon's algorithm selected with 1 ray.")
                elif self.projector_type == 2 or self.projector_type == 22:
                    dispi = 'Orthogonal distance-based ray tracer selected'
                    if self.tube_width_z > 0:
                        dispi = f"{dispi} in 3D mode." 
                    else: 
                        dispi = f"{dispi} in 2.5D mode."
                    print(dispi)
                elif self.projector_type == 3 or self.projector_type == 33:
                    print('Volume of intersection based ray tracer selected.')
                elif self.projector_type == 4 or self.projector_type == 44:
                    print('Interpolation-based projector selected.')
                elif self.projector_type == 5 or self.projector_type == 55:
                    print('Branchless distance-driven based projector selected.')
                elif self.projector_type == 6:
                    print('Rotation-based projector selected (SPECT).')
                elif self.projector_type > 10:
                    fpType = self.projector_type // 10
                    bpType = self.projector_type - fpType * 10
                    dispi = ""
                    if fpType == 1:
                        dispi += "Improved Siddon's algorithm selected for forward projection, "
                    elif fpType == 2:
                        dispi += "Orthogonal distance-based ray-tracer selected for forward projection, "
                    elif fpType == 3:
                        dispi += "Volume of intersection based ray tracer selected for forward projection, "
                    elif fpType == 4:
                        dispi += "Interpolation-based projector selected for forward projection, "
                    elif fpType == 5:
                        dispi += "Branchless distance-driven projector selected for forward projection, "
                    elif fpType == 6:
                        dispi += "rotation-based projector selected for forward projection, "
                    if bpType == 1:
                        dispi += "improved Siddon's algorithm for backprojection."
                    elif bpType == 2:
                        dispi += "orthogonal distance-based ray-tracer for backprojection."
                    elif bpType == 3:
                        dispi += "volume of intersection based ray tracer for backprojection."
                    elif bpType == 4:
                        dispi += "interpolation-based projector for backprojection."
                    elif bpType == 5:
                        dispi += "branchless distance-driven projector for backprojection."
                    elif bpType == 6:
                        dispi += "rotation-based projector for backprojection."
                    print(dispi)
        
                if self.use_psf:
                    if self.deblurring:
                        print('PSF ON with deblurring phase.')
                    else:
                        print('PSF ON.')
                if self.attenuation_correction and not self.CT:
                    if self.CT_attenuation:
                        print('Attenuation correction (image domain) ON.')
                    else:
                        print('Attenuation correction (measurement domain) ON.')
                
                if self.randoms_correction and not self.CT:
                    dispi = 'Randoms correction ON'
                    if self.variance_reduction:
                        dispi += ' with variance reduction'
                        if self.randoms_smoothing:
                            dispi += ' and smoothing'
                    elif self.randoms_smoothing:
                        dispi += ' with smoothing'
                    dispi += '.'
                    print(dispi)
                
                if self.scatter_correction:
                    dispi = 'Scatter correction ON'
                    if self.scatter_smoothing:
                        dispi += ' with smoothing'
                    dispi += '.'
                    print(dispi)
                
                if any(self.precondTypeImage):
                    if self.precondTypeImage[0]:
                        print('Using image-based preconditioning with diagonal preconditioner.')
                    elif self.precondTypeImage[1]:
                        print('Using image-based preconditioning with EM preconditioner.')
                    elif self.precondTypeImage[2]:
                        print('Using image-based preconditioning with IEM preconditioner.')
                
                    if self.precondTypeImage[3]:
                        print('Using image-based preconditioning with momentum preconditioner.')
                
                    if self.precondTypeImage[4]:
                        print('Using image-based preconditioning with normalized gradient preconditioner.')
                
                    if self.precondTypeImage[5]:
                        print(self._filterWindowMessage('Using image-based preconditioning with filtering preconditioner'))
                if any(self.precondTypeMeas):
                    if self.precondTypeMeas[0]:
                        print('Using measurement-based preconditioning with diagonal preconditioner.')

                    if self.precondTypeMeas[1]:
                        print(self._filterWindowMessage('Using measurement-based preconditioning with filtering preconditioner'))
                
                if self.oOffsetZ != 0 or self.oOffsetX != 0 or self.oOffsetY != 0:
                    print(f'Object offset is [{self.oOffsetX}, {self.oOffsetY}, {self.oOffsetZ}] (XYZ).')
                    
            if self.normalization_correction and self.compute_normalization and not self.CT:
                print('Normalization correction cannot be applied when computing normalization coefficients. Disabling normalization correction.')
                self.normalization_correction = False
            elif self.normalization_correction and not self.CT:
                print('Normalization correction ON.')
            elif self.compute_normalization and not self.CT:
                print('Computing normalization coefficients.')
            if not (self.compute_normalization or self.only_sinos):
                if self.corrections_during_reconstruction and (self.normalization_correction or self.randoms_correction or self.scatter_correction):
                    print('Corrections applied during reconstruction (ordinary Poisson).')
                elif not self.corrections_during_reconstruction and (self.normalization_correction or self.randoms_correction or self.scatter_correction):
                    print('Corrections applied to the measurement data.')
            
                if self.arc_correction and not self.use_raw_data and not self.CT:
                    print('Arc correction ON.')
                # Type of the data: projection images (CT), list-mode events (custom coordinates), index-based list-mode
                # events (detector indices) or sinograms
                if self.CT:
                    dataType = 'projection data'
                elif self.useIndexBasedReconstruction:
                    dataType = 'index-based list-mode data'
                elif self.listmode:
                    dataType = 'list-mode data'
                else:
                    dataType = 'sinogram data'
                # self.Nt is only set from SinM/partitions later in addProjector(), i.e. after this check
                if isinstance(self.SinM, list) and self.SinM:
                    nTimeSteps = len(self.SinM)
                elif isinstance(self.partitions, np.ndarray):
                    nTimeSteps = self.partitions.size if self.partitions.size >= 1 else self.Nt
                else:
                    nTimeSteps = self.partitions
                if nTimeSteps <= 1:
                    dispi = 'Using STATIC ' + dataType
                else:
                    dispi = 'Using DYNAMIC ' + dataType
                
                if self.reconstruct_trues:
                    dispi += ' (trues)'
                elif self.reconstruct_scatter:
                    dispi += ' (scatter)'
                else:
                    dispi += ' (prompts)'
                
                if self.sampling > 1:
                    dispi += f' with {self.sampling}x sampling'
                
                if nTimeSteps > 1:
                    if self.sampling > 1:
                        dispi += f' and {nTimeSteps} time steps'
                    else:
                        dispi += f' with {nTimeSteps} time steps'
                
                dispi += '.'
                print(dispi)
                if self.subsets > 1:
                    if self.subsets % 100 in [11, 12, 13]:
                        abbr = 'th'
                    elif self.subsets % 10 == 1:
                        abbr = 'st'
                    elif self.subsets % 10 == 2:
                        abbr = 'nd'
                    elif self.subsets % 10 == 3:
                        abbr = 'rd'
                    else:
                        abbr = 'th'
                    if self.subsetType == 1:
                        print(f'Every {self.subsets}{abbr} column measurement is taken per subset.')
                    elif self.subsetType == 2:
                        print(f'Every {self.subsets}{abbr} row measurement is taken per subset.')
                    elif self.subsetType == 3:
                        print('Using random subset sampling.')
                    elif self.subsetType == 4:
                        print(f'Every {self.subsets}{abbr} sinogram column is taken per subset.')
                    elif self.subsetType == 5:
                        print(f'Every {self.subsets}{abbr} sinogram row is taken per subset.')
                    elif self.subsetType == 6:
                        print(f'Using angle-based subset sampling with {self.n_angles} angles combined per subset.')
                    elif self.subsetType == 7:
                        print('Using golden angle-based subset sampling.')
                    elif self.subsetType == 8:
                        print(f'Using every {self.subsets}{abbr} sinogram/projection image.')
                    elif self.subsetType == 9:
                        print('Using sinograms/projection images in random order.')
                    elif self.subsetType == 10:
                        print('Using golde angle sampling with sinograms/projections.')
                    elif self.subsetType == 11:
                        print('Using prime factor ordering of projections/sinograms into subsets.')
                    elif self.subsetType == 0:
                        print(f'Dividing data into {self.subsets} segments.')
                
                print(f'Using an image (matrix) size of {Nx}x{Ny}x{Nz}')
                slabMessage = self._slabSettingsMessage()
                if slabMessage:
                    print(slabMessage)
                if len(enabled_algorithms) > 0:
                    print(f'Using {self.Niter} iterations and {self.subsets} subsets.')
            elif self.CT:
                print(f'Using an image (matrix) size of {Nx}x{Ny}x{Nz}')
                slabMessage = self._slabSettingsMessage()
                if slabMessage:
                    print(slabMessage)
                if len(enabled_algorithms) > 0:
                    print(f'Using {self.Niter} iterations and {self.subsets} subsets.')

    
    
    def setUpCorrections(self):
        from omegatomo.util.matlabRound import matlabRound
        from omegatomo.util.multiresolutionpad import sideVoxels, setMultiResPadding, padMultiResVolume
        nx = self.Nx
        ny = self.Ny
        nz = self.Nz
        if self.projector_type in (6, 16, 26, 61, 62, 66):
            # Preserve the unsplit physical field for the type-6 total-ray
            # denominator.  EFOV decomposition below replaces FOVa_x/Nx by
            # per-volume values, which must not redefine that denominator.
            self.type6FullFOVaX = float(np.asarray(self.FOVa_x).reshape(-1)[0])
            self.type6FullNx = int(np.asarray(nx).reshape(-1)[0])
        self.NxFull = nx
        self.NyFull = ny
        self.NzFull = nz
        if self.useMultiResolutionVolumes:
            self.imageAttenuationFineDims = np.asarray([nx, ny, nz], dtype=np.float64)
            self.imageAttenuationFineFOV = np.asarray([
                float(np.asarray(self.FOVa_x).reshape(-1)[0]),
                float(np.asarray(self.FOVa_y).reshape(-1)[0]),
                float(np.asarray(self.axial_fov).reshape(-1)[0]),
            ], dtype=np.float64)
            self.imageAttenuationFineSpacing = self.imageAttenuationFineFOV / self.imageAttenuationFineDims
        if self.useEFOV:
            if self.useMultiResolutionVolumes:
                # Derive the coarse voxel spacing from the rounded coarse-grid
                # dimensions. Keep shifted low/high slabs asymmetric so their
                # shared boundary remains aligned with the centered fine slab.
                legacyEFOV = getattr(self, 'legacyEFOV', False)
                # As in MATLAB's setUpCorrections: projector type 6 and the
                # legacy EFOV give the side volumes exactly the coarse voxel
                # size (one shared coarse lattice; the side lengths are rounded
                # up to whole coarse voxels for type 6 and to the nearest whole
                # number for the legacy EFOV). The other projectors keep the
                # requested side lengths and use the nearest whole number of
                # coarse voxels, so the voxel size of a side volume is its
                # length divided by that number.
                type6MultiRes = self.projector_type == 6
                coarseSlabSpacing = type6MultiRes or legacyEFOV
                def slab_voxels(length, spacing):
                    if legacyEFOV or not coarseSlabSpacing:
                        return int(matlabRound(length / spacing))
                    return sideVoxels(length, spacing)
                NxM = max(1, int(matlabRound(self.NxOrig * self.multiResolutionScale)))
                NyM = max(1, int(matlabRound(self.NyOrig * self.multiResolutionScale)))
                NzM = max(1, int(matlabRound(self.NzOrig * self.multiResolutionScale)))
                dxM = self.FOVxOrig / NxM
                dyM = self.FOVyOrig / NyM
                dzM = self.axialFOVOrig / NzM
                sideLowFOV = np.zeros(3, dtype=np.float64)
                sideHighFOV = np.zeros(3, dtype=np.float64)
                requestedSideLow = np.zeros(3, dtype=np.float64)
                requestedSideHigh = np.zeros(3, dtype=np.float64)

                if self.axialEFOV:
                    zLowFOV = (self.axial_fov - self.axialFOVOrig) / 2 - self.eFOVShift[2]
                    zHighFOV = (self.axial_fov - self.axialFOVOrig) / 2 + self.eFOVShift[2]
                    requestedSideLow[2], requestedSideHigh[2] = zLowFOV, zHighFOV
                    zSideCounts = [slab_voxels(zLowFOV, dzM), slab_voxels(zHighFOV, dzM)]
                    if min(zSideCounts) <= 0:
                        warnings.warn('Axial extended FOV is smaller than one multi-resolution voxel on a shifted side; disabling axial EFOV.')
                        requestedSideLow[2] = requestedSideHigh[2] = 0.
                        self.axialEFOV = False
                        self.axial_fov = self.axialFOVOrig
                        self.Nz = self.NzOrig
                    else:
                        if coarseSlabSpacing:
                            zLowFOV, zHighFOV = (count * dzM for count in zSideCounts)
                        sideLowFOV[2], sideHighFOV[2] = zLowFOV, zHighFOV
                if self.transaxialEFOV:
                    xLowFOV = (self.FOVa_x - self.FOVxOrig) / 2 - self.eFOVShift[0]
                    xHighFOV = (self.FOVa_x - self.FOVxOrig) / 2 + self.eFOVShift[0]
                    yLowFOV = (self.FOVa_y - self.FOVyOrig) / 2 - self.eFOVShift[1]
                    yHighFOV = (self.FOVa_y - self.FOVyOrig) / 2 + self.eFOVShift[1]
                    requestedSideLow[:2] = (xLowFOV, yLowFOV)
                    requestedSideHigh[:2] = (xHighFOV, yHighFOV)
                    sideCounts = [slab_voxels(v, d) for v, d in
                                  ((xLowFOV, dxM), (xHighFOV, dxM),
                                   (yLowFOV, dyM), (yHighFOV, dyM))]
                    if min(sideCounts) <= 0:
                        warnings.warn('Transaxial extended FOV is smaller than one multi-resolution voxel on a shifted side; disabling transaxial EFOV.')
                        requestedSideLow[:2] = requestedSideHigh[:2] = 0.
                        self.transaxialEFOV = False
                        self.Nx = self.NxOrig
                        self.Ny = self.NyOrig
                        self.FOVa_x = self.FOVxOrig
                        self.FOVa_y = self.FOVyOrig
                    else:
                        if coarseSlabSpacing:
                            xLowFOV, xHighFOV, yLowFOV, yHighFOV = (
                                sideCounts[0] * dxM, sideCounts[1] * dxM,
                                sideCounts[2] * dyM, sideCounts[3] * dyM,
                            )
                        sideLowFOV[:2] = (xLowFOV, yLowFOV)
                        sideHighFOV[:2] = (xHighFOV, yHighFOV)

                if type6MultiRes and not legacyEFOV and (self.axialEFOV or self.transaxialEFOV):
                    # Extend each requested outer edge only by the amount
                    # needed to finish a coarse voxel; retain the independent
                    # low/high SPECT shifts in the packed volume origins.
                    requestedFOV = np.asarray([self.FOVa_x, self.FOVa_y, self.axial_fov], dtype=np.float64)
                    mainSpacing = np.asarray([
                        self.FOVxOrig / self.NxOrig,
                        self.FOVyOrig / self.NyOrig,
                        self.axialFOVOrig / self.NzOrig,
                    ], dtype=np.float64)
                    coarseSpacing = np.asarray([dxM, dyM, dzM], dtype=np.float64)
                    setMultiResPadding(
                        self,
                        sideLowFOV - requestedSideLow,
                        sideHighFOV - requestedSideHigh,
                        requestedFOV,
                        mainSpacing,
                        coarseSpacing,
                    )

                if not self.axialEFOV and not self.transaxialEFOV:
                    # No usable extension remains, so retain the original
                    # centered image grid and bypass volume packing.
                    self.useMultiResolutionVolumes = False
                    self.useEFOV = False
                    self.nMultiVolumes = 0
                    self.Nx = self.NxOrig
                    self.Ny = self.NyOrig
                    self.Nz = self.NzOrig
                    self.FOVa_x = self.FOVxOrig
                    self.FOVa_y = self.FOVyOrig
                    self.axial_fov = self.axialFOVOrig
                    original_shape = np.array((self.Nx, self.Ny, self.Nz), dtype=np.intp)
                    full_shape = np.array((nx, ny, nz), dtype=np.intp)
                    added = full_shape - original_shape
                    first = matlabRound(added / 2. - np.asarray(self.eFOVShift) / self.imageAttenuationFineSpacing)
                    first = np.clip(first, 0, added).astype(np.intp)
                    if self.x0.size == np.prod(full_shape):
                        initial_image = self.x0.reshape(full_shape, order='F')
                        self.x0 = initial_image[tuple(slice(start, start + size)
                                                      for start, size in zip(first, original_shape))]
                    self.NxFull, self.NyFull, self.NzFull = self.Nx, self.Ny, self.Nz
                    self.eFOVShift = [0, 0, 0]
                    self.eFOVShift_Nx = self.eFOVShift_Ny = self.eFOVShift_Nz = 0
                    self.eFOVIndices = np.ones((int(self.Nz), 1), dtype=np.uint8)
                    self.maskPrior = np.ones((int(self.Nx), int(self.Ny)), dtype=np.uint8)
                    if self.useMaskBP and self.maskBP.size > 1:
                        self.maskPrior += 1 - self.maskBP
                    # Plain ints (the C struct fields are uint32). Nx/Ny/Nz may still be Python
                    # ints here (they are converted to arrays later in addProjector) or already
                    # arrays (repeated calls), so take the first element in either case.
                    self.NxPrior = int(np.asarray(self.Nx).ravel()[0])
                    self.NyPrior = int(np.asarray(self.Ny).ravel()[0])
                    self.NzPrior = int(np.asarray(self.Nz).ravel()[0])
                else:
                    FOVxM0, FOVyM0, FOVzM0 = self.FOVxOrig, self.FOVyOrig, self.axialFOVOrig
                    NxM0, NyM0, NzM0 = self.NxOrig, self.NyOrig, self.NzOrig
                    if self.axialEFOV:
                        FOVzM1, FOVzM2 = zLowFOV, zHighFOV
                        NzM1 = int(matlabRound(FOVzM1 / dzM))
                        NzM2 = int(matlabRound(FOVzM2 / dzM))
                        FOVxM1 = FOVxM2 = self.FOVxOrig
                        FOVyM1 = FOVyM2 = self.FOVyOrig
                        NxM1 = NxM2 = NxM
                        NyM1 = NyM2 = NyM
                    if self.transaxialEFOV:
                        FOVxM3, FOVxM4 = xLowFOV, xHighFOV
                        NxM3, NxM4 = sideCounts[0], sideCounts[1]
                        FOVxM5 = FOVxM6 = self.FOVxOrig
                        NxM5 = NxM6 = NxM
                        # With the coarse lattice the full-y transaxial slabs
                        # are the union of the coarse central slab and the two
                        # shifted side slabs, as in MATLAB. Rounding
                        # FOVa_y/dyM directly can lose one voxel when the
                        # shifted sides each round up. Otherwise they span the
                        # requested y FOV, as in MATLAB.
                        if coarseSlabSpacing:
                            NyM3 = NyM4 = NyM + sideCounts[2] + sideCounts[3]
                            FOVyM3 = FOVyM4 = NyM3 * dyM
                        else:
                            FOVyM3 = FOVyM4 = self.FOVa_y
                            NyM3 = NyM4 = int(matlabRound(FOVyM3 / dyM))
                        FOVyM5, FOVyM6 = yLowFOV, yHighFOV
                        NyM5, NyM6 = sideCounts[2], sideCounts[3]

                    if self.axialEFOV and self.transaxialEFOV:
                        self.nMultiVolumes = 6
                        self.FOVa_x = np.asarray([FOVxM0, FOVxM1, FOVxM2,
                                                  FOVxM3, FOVxM4, FOVxM5, FOVxM6], dtype=np.float32)
                        self.Nx = np.asarray([NxM0, NxM1, NxM2,
                                              NxM3, NxM4, NxM5, NxM6], dtype=np.uint32)
                        self.FOVa_y = np.asarray([FOVyM0, FOVyM1, FOVyM2,
                                                  FOVyM3, FOVyM4, FOVyM5, FOVyM6], dtype=np.float32)
                        self.Ny = np.asarray([NyM0, NyM1, NyM2,
                                              NyM3, NyM4, NyM5, NyM6], dtype=np.uint32)
                        if coarseSlabSpacing:
                            self.axial_fov = np.asarray([FOVzM0, FOVzM1, FOVzM2] + [self.axialFOVOrig + FOVzM1 + FOVzM2] * 4, dtype=np.float32)
                            # The four transverse slabs cover the complete axial FOV.
                            self.axial_fov[3:] = np.float32(self.axial_fov[0] + self.axial_fov[1] + self.axial_fov[2])
                            NzMFull = int(matlabRound(self.axial_fov[3] / dzM))
                        else:
                            # As in MATLAB: the four transverse slabs span the
                            # requested axial FOV.
                            FOVzMFull = float(np.asarray(self.axial_fov).reshape(-1)[0])
                            NzMFull = int(matlabRound(FOVzMFull / dzM))
                            self.axial_fov = np.asarray([FOVzM0, FOVzM1, FOVzM2] + [FOVzMFull] * 4, dtype=np.float32)
                        self.Nz = np.asarray([NzM0, NzM1, NzM2] + [NzMFull] * 4, dtype=np.uint32)
                    elif self.transaxialEFOV:
                        self.nMultiVolumes = 4
                        self.FOVa_x = np.asarray([FOVxM0, FOVxM3, FOVxM4, FOVxM5, FOVxM6], dtype=np.float32)
                        self.Nx = np.asarray([NxM0, NxM3, NxM4, NxM5, NxM6], dtype=np.uint32)
                        self.FOVa_y = np.asarray([FOVyM0, FOVyM3, FOVyM4, FOVyM5, FOVyM6], dtype=np.float32)
                        self.Ny = np.asarray([NyM0, NyM3, NyM4, NyM5, NyM6], dtype=np.uint32)
                        self.axial_fov = np.full(5, self.axialFOVOrig, dtype=np.float32)
                        self.Nz = np.asarray([NzM0] + [NzM] * 4, dtype=np.uint32)
                    else:
                        self.nMultiVolumes = 2
                        self.FOVa_x = np.full(3, self.FOVxOrig, dtype=np.float32)
                        self.FOVa_y = np.full(3, self.FOVyOrig, dtype=np.float32)
                        self.axial_fov = np.asarray([self.axialFOVOrig, FOVzM1, FOVzM2], dtype=np.float32)
                        self.Nx = np.asarray([NxM0, NxM, NxM], dtype=np.uint32)
                        self.Ny = np.asarray([NyM0, NyM, NyM], dtype=np.uint32)
                        self.Nz = np.asarray([NzM0, NzM1, NzM2], dtype=np.uint32)

                    axialExtension = (np.sum(self.axial_fov[:3]) / self.axialFOVOrig * 100
                                      if self.axialEFOV else 100.)
                    if self.transaxialEFOV:
                        xSides, ySides = ((3, 4), (5, 6)) if self.nMultiVolumes == 6 else ((1, 2), (3, 4))
                        transaxialExtensionX = np.sum(self.FOVa_x[[0, *xSides]]) / self.FOVxOrig * 100
                        transaxialExtensionY = np.sum(self.FOVa_y[[0, *ySides]]) / self.FOVyOrig * 100
                    else:
                        transaxialExtensionX = transaxialExtensionY = 100.
                    print(f"Axial FOV extension is {axialExtension:.2f} % (z) of the original")
                    print(f"Transaxial FOV extension is {transaxialExtensionX:.2f} % (x), "
                          f"{transaxialExtensionY:.2f} % (y) of the original")

                    from omegatomo.util.multiresolution import pack_multiresolution
                    x0 = np.asarray(self.x0)
                    if x0.size == int(self.Nx[0]) * int(self.Ny[0]) * int(self.Nz[0]):
                        side_count = sum(int(x) * int(y) * int(z) for x, y, z in zip(self.Nx[1:], self.Ny[1:], self.Nz[1:]))
                        self.x0 = np.concatenate((x0.ravel(order='F'), np.full(side_count, x0.min(), dtype=x0.dtype)))
                    else:
                        self.x0 = pack_multiresolution(x0, self)
                    if self.useMaskBP and self.maskBP.size > 1:
                        self.maskBP = pack_multiresolution(self.maskBP, self, mask=True)
                        self.maskBPZ = int(np.max(self.Nz))
                    self.NxPrior = self.Nx[0].item()
                    self.NyPrior = self.Ny[0].item()
                    self.NzPrior = self.Nz[0].item()
            else:
                # The regularization is not computed in the extended region: the prior region starts at eFOVCropStart
                # (the shifted crop) and spans the original NxOrig/NyOrig/NzOrig voxels, as in MATLAB setUpCorrections.m
                NxE = int(np.asarray(self.Nx).ravel()[0])
                NyE = int(np.asarray(self.Ny).ravel()[0])
                NzE = int(np.asarray(self.Nz).ravel()[0])
                full_shape = np.array((NxE, NyE, NzE))
                spacing = np.array((self.FOVa_x, self.FOVa_y, self.axial_fov)) / full_shape
                added = full_shape - (self.NxOrig, self.NyOrig, self.NzOrig)
                first = matlabRound(added / 2. - np.asarray(self.eFOVShift) / spacing)
                self.eFOVCropStart = np.clip(first, 0, added).astype(np.intp)
                startX, startY, startZ = self.eFOVCropStart
                if self.eFOVIndices.size < 1:
                    self.eFOVIndices = np.zeros((NzE,1), dtype=np.uint8)
                    self.eFOVIndices[startZ : startZ + int(self.NzOrig)] = 1
                self.NzPrior = np.sum(self.eFOVIndices, dtype=np.uint32)
                self.maskPrior = np.zeros((NxE, NyE), dtype=np.uint8)
                self.maskPrior[startX : startX + int(self.NxOrig), startY : startY + int(self.NyOrig)] = 1
                self.NxPrior = self.NxOrig
                self.NyPrior = self.NyOrig
                if self.useMaskBP or self.usePriorMask:
                    # MATLAB: maskPrior - uint8(~maskBP), saturating at 0. A 3D maskBP expands the 2D maskPrior along z
                    maskBPE = np.asarray(self.maskBP)
                    if maskBPE.ndim < 2:
                        maskBPE = maskBPE.reshape((NxE, NyE) if maskBPE.size == NxE * NyE else (NxE, NyE, NzE), order='F')
                    notMaskBP = (maskBPE == 0).astype(np.int32)
                    maskPriorE = self.maskPrior.astype(np.int32)
                    if notMaskBP.ndim == 3:
                        maskPriorE = maskPriorE[:, :, None]
                    self.maskPrior = np.asfortranarray(np.clip(maskPriorE - notMaskBP, 0, 1).astype(np.uint8))
        else:
            self.eFOVShift = [0, 0, 0]
            # C struct fields require plain ints, including when dimensions are arrays.
            self.NxPrior = int(np.asarray(self.Nx).ravel()[0])
            self.NyPrior = int(np.asarray(self.Ny).ravel()[0])
            self.NzPrior = int(np.asarray(self.Nz).ravel()[0])
        if self.offsetCorrection:
            nP = int(self.nProjections)
            xx = np.asarray(self.x, dtype=np.float64).reshape(-1, 6)[:nP]
            zz = np.asarray(self.z, dtype=np.float64).reshape(nP, -1)
            if zz.shape[1] < 2:
                raise ValueError('Offset correction requires the detector row direction vectors (options.z) for each projection!')
            s, d, u = xx[:, 0:2], xx[:, 3:5], zz[:, 0:2]
            # Position t (in detector pixels, from the detector center along the row direction u) at which the line from the source s
            # to d + t * u passes through the rotation axis (0,0). The central ray is thus computed exactly instead of searched on a grid.
            t = (s[:, 1] * d[:, 0] - s[:, 0] * d[:, 1]) / (s[:, 0] * u[:, 1] - s[:, 1] * u[:, 0])
            koko = float(self.nRowsD) * float(self.dPitchX)
            # Distance (mm) of the central ray from the row-0 edge of the detector
            T = (t + float(self.nRowsD) / 2.) * float(self.dPitchX)
            if np.any((T <= 0.) | (T >= koko)):
                print('Warning: Offset correction: the central ray is outside the detector for some projections, clamping the offset limit.')
            eps = 1e-3 * float(self.dPitchX)
            self.OffsetLimit = np.clip(T, eps, koko - eps).astype(np.float32).reshape(-1, 1)
            
            
    def PSFKernel(self):
        def gaussianKernel(x, y, z, sigma_x, sigma_y, sigma_z = 0.):
            if sigma_z == 0.:
                gaussK = np.exp(-(x**2 / (2. * sigma_x**2) + y**2 / (2. * sigma_y**2)))
            else:
                gaussK = np.exp(-(x**2 / (2. * sigma_x**2) + y**2 / (2. * sigma_y**2) + z**2 / (2. * sigma_z**2)))
            gaussK = gaussK / np.sum(gaussK)
            gaussK = gaussK.astype(dtype=np.float32)
            return gaussK
        if self.use_psf:
            g_pituus_z = 0
            g_pituus_x = math.ceil(2. * (self.FWHM[0].item() / (2. * math.sqrt(2. * math.log(2.)))) / self.dx[0].item())
            g_pituus_y = math.ceil(2. * (self.FWHM[1].item() / (2. * math.sqrt(2. * math.log(2.)))) / self.dy[0].item())
            if len(self.FWHM) >= 3:
                g_pituus_z = math.ceil(2. * (self.FWHM[2].item() / (2. * math.sqrt(2. * math.log(2.)))) / self.dz[0].item())
            g_x = np.reshape(np.linspace(-g_pituus_x * self.dx[0].item(), g_pituus_x * self.dx[0].item(), 2 * g_pituus_x + 1, dtype=np.float32), (-1, 1, 1), order='F')
            g_y = np.reshape(np.linspace(-g_pituus_y * self.dy[0].item(), g_pituus_y * self.dy[0].item(), 2 * g_pituus_y + 1, dtype=np.float32), (1, -1, 1), order='F')
            if len(self.FWHM) >= 3:
                g_z = np.zeros((1,1,g_pituus_z * 2 + 1), dtype=np.float32, order='F')
                g_z[0,0,:] = np.reshape(np.linspace(-g_pituus_z * self.dz[0], g_pituus_z * self.dz[0], 2*g_pituus_z + 1, dtype=np.float32), (1,1,-1), order='F')
                self.gaussK = gaussianKernel(g_x, g_y, g_z, self.FWHM[0].item() / (2. * math.sqrt(2. * math.log(2.))), self.FWHM[1].item() / (2. * math.sqrt(2. * math.log(2.))), self.FWHM[2].item() / (2. * math.sqrt(2. * math.log(2.))))
            else:
                self.gaussK = gaussianKernel(g_x, g_y, 0, self.FWHM[0].item() / (2. * math.sqrt(2. * math.log(2.))), self.FWHM[1].item() / (2. * math.sqrt(2. * math.log(2.))))
            self.gaussK = np.asfortranarray(self.gaussK)
            self.g_dim_x = g_pituus_x
            self.g_dim_y = g_pituus_y
            self.g_dim_z = g_pituus_z

    def _checkOperatorBackend(self):
        """The operator interface (initProj, forwardProject, backwardProject, A * x) only has PyOpenCL, CuPy, PyTorch, ArrayFire
        and Metal paths; it never calls the CPU library (CPU_matrixfree_lib), which is reached only through reconstructions_main.
        With useCPU it would silently run on an OpenCL device instead."""
        if self.useCPU:
            raise ValueError('The projector operators (forwardProject/backwardProject) are not supported with the CPU implementation (useCPU)! '
                             'Use implementation 2 GPU or reconstructions_main.')

    def initProj(self):
        self._checkOperatorBackend()
        if not(self.projectorAdded):
            self.addProjector()
        from omegatomo.projector.init import initProjector
        initProjector(self)
                
    def computeConvolution(self, f, ii = 0):
        from omegatomo.projector.projfunctions import conv3D
        return conv3D(self, f, ii)
        
    def forwardProject(self, f, subset: int = -1, timestep: int = -1):
        self._checkOperatorBackend()
        if not(self.projectorInitialized):
            self.initProj()
        from omegatomo.projector.projfunctions import forwardProjection
        return forwardProjection(self, f, subset, timestep)

    def applyOffsetSqrtWeights(self, y, subset: int = -1):
        """Multiplies the measurement data y (of the given subset) by the square root of the offset redundancy weights. This is needed
        with the custom algorithms when the square root offset weighting is used (offsetSqrtWeights = True), since the forward
        projection is then weighted as well. Returns the weighted data (y itself is not modified); y is returned as is if the square root
        offset weighting is not in use."""
        if not(self.projectorInitialized):
            self.initProj()
        from omegatomo.projector.projfunctions import _applyOffsetSqrtFP
        if subset == -1:
            subset = self.subset
        return _applyOffsetSqrtFP(self, y, int(subset))
        
    def backwardProject(self, y, subset: int = -1, timestep: int = -1):
        self._checkOperatorBackend()
        if not(self.projectorInitialized):
            self.initProj()
        from omegatomo.projector.projfunctions import backwardProjection
        return backwardProjection(self, y, subset, timestep)

    def releaseTextureCache(self):
        """Releases the device memory that forwardProject and backwardProject keep between calls: the CUDA arrays and texture
        objects (CuPy/PyTorch) or OpenCL images of their inputs, i.e. one image-sized array per volume for the forward
        projection with textures (two integral images per volume for projector type 5) and the projections of the latest subset
        for the CT backprojection of projector types 4 and 5. Only the data is copied into them on each call. They are released
        automatically when the projector object is deleted or re-initialized; they are created again on the next call."""
        from omegatomo.projector.projfunctions import _release_texture_cache
        _release_texture_cache(self)

    def fixedInput(self, f):
        """Context manager for projecting the same image repeatedly, e.g. for all subsets:

            with A.fixedInput(x):
                for s in range(A.subsets):
                    y[s] = A.forwardProject(x, s)

        Within the block, forward projections of this same object f (identity; for multi-resolution volumes the same list
        elements) copy f into the texture only once and skip the copy afterwards, together with the PSF convolution and, with
        projector type 5, the integral images. f must not be modified within the block: a change is not detected. Other inputs
        are projected normally. Applies to the forward projection with textures (useImages) of projector types 1-5 with
        CuPy/PyTorch and 1-4 with PyOpenCL/ArrayFire; other cases copy as usual. Blocks cannot be nested."""
        from omegatomo.projector.projfunctions import _FixedInput
        return _FixedInput(self, f)

    def T(self):
        self.trans = True
        return self

    @property
    def _TVweight(self):
        # Anatomical TV weight options.T. The class-level T is the transpose (backprojection) operator method,
        # so only a numeric value set on the instance (as in the main files) is used; 0.01 otherwise (same as MATLAB)
        T = self.__dict__.get('T', 0.01)
        return 0.01 if callable(T) else T
        
    
    def __imul__(self, B):
            return self.__mul__(B)
    
    def __mul__(self, B):
        self._checkOperatorBackend()
        if self.trans:
            from omegatomo.projector.projfunctions import backwardProjection
            self.trans = False
            return backwardProjection(self, B, self.subset)
        else:
            from omegatomo.projector.projfunctions import forwardProjection
            return forwardProjection(self, B, self.subset)
        
    def __rmul__(self, B):
        return self
    
    def __truediv__(self, B):
        return self
        
    class parameters(ctypes.Structure):
        #_pack_  = 1
        _fields_ = [
            ('use_raw_data', ctypes.c_uint8),
            ('listmode', ctypes.c_uint8),
            ('verbose', ctypes.c_int8),
            ('n_rays_transaxial', ctypes.c_uint16),
            ('n_rays_axial', ctypes.c_uint16),
            ('projector_type', ctypes.c_uint32),
            ('attenuation_correction', ctypes.c_uint32),
            ('additionalCorrection', ctypes.c_uint32),
            ('normalization_correction', ctypes.c_uint32),
            ('randoms_correction', ctypes.c_uint32),
            ('nColsD', ctypes.c_uint32),
            ('nRowsD', ctypes.c_uint32),
            ('nHeads', ctypes.c_uint32),
            ('Nang', ctypes.c_uint32),
            ('Ndist', ctypes.c_uint32),
            ('subsets', ctypes.c_uint32),
            ('det_per_ring', ctypes.c_uint32),
            ('rings', ctypes.c_uint32),
            ('NxOrig', ctypes.c_uint32),
            ('NyOrig', ctypes.c_uint32),
            ('NzOrig', ctypes.c_uint32),
            ('NxPrior', ctypes.c_uint32),
            ('NyPrior', ctypes.c_uint32),
            ('NzPrior', ctypes.c_uint32),
            ('Niter', ctypes.c_uint32),
            ('Nt', ctypes.c_uint32),
            ('subsetType', ctypes.c_uint32),
            ('nMultiVolumes', ctypes.c_uint32),
            ('nLayers', ctypes.c_uint32),
            ('PDAdaptiveType', ctypes.c_uint32),
            ('powerIterations', ctypes.c_uint32),
            ('deblur_iterations', ctypes.c_uint32),
            ('gradInitIter', ctypes.c_uint32),
            ('gradLastIter', ctypes.c_uint32),
            ('filteringIterations', ctypes.c_uint32),
            ('mean_type', ctypes.c_uint32),
            ('Ndx', ctypes.c_uint32),
            ('Ndy', ctypes.c_uint32),
            ('Ndz', ctypes.c_uint32),
            ('Nlx', ctypes.c_uint32),
            ('Nly', ctypes.c_uint32),
            ('Nlz', ctypes.c_uint32),
            ('g_dim_x', ctypes.c_uint32),
            ('g_dim_y', ctypes.c_uint32),
            ('g_dim_z', ctypes.c_uint32),
            ('localSizeX', ctypes.c_int32),
            ('localSizeY', ctypes.c_int32),
            ('localSizeZ', ctypes.c_int32),
            ('regEveryIter', ctypes.c_int32),
            ('NiterAD', ctypes.c_uint32),
            ('inffi', ctypes.c_uint32),
            ('Nf', ctypes.c_uint32),
            ('deviceNum', ctypes.c_uint32),
            ('platform', ctypes.c_uint32),
            ('derivativeType', ctypes.c_uint32),
            ('TVtype', ctypes.c_uint32),
            ('FluxType', ctypes.c_uint32),
            ('DiffusionType', ctypes.c_uint32),
            ('POCS_NgradIter', ctypes.c_uint32),
            ('normZ', ctypes.c_uint32),
            ('maskFPZ', ctypes.c_uint32),
            ('maskBPZ', ctypes.c_uint32),
            ('FISTAType', ctypes.c_uint32),
            ('nProjections', ctypes.c_int64),
            ('TOF_bins', ctypes.c_int64),
            ('tau', ctypes.c_float),
            ('helicalRadius', ctypes.c_float),
            ('tube_radius', ctypes.c_float),
            ('epps', ctypes.c_float),
            ('sigma_x', ctypes.c_float),
            ('tube_width_z', ctypes.c_float),
            ('tube_width_xy', ctypes.c_float),
            ('bmin', ctypes.c_float),
            ('bmax', ctypes.c_float),
            ('Vmax', ctypes.c_float),
            ('global_factor', ctypes.c_float),
            ('dL', ctypes.c_float),
            ('flat', ctypes.c_float),
            ('U', ctypes.c_float),
            ('h_ACOSEM', ctypes.c_float),
            ('dPitchX', ctypes.c_float),
            ('dPitchY', ctypes.c_float),
            ('cr_p', ctypes.c_float),
            ('cr_pz', ctypes.c_float),
            ('NLMsigma', ctypes.c_float),
            ('NLAdaptiveConstant', ctypes.c_float),
            ('w_sum', ctypes.c_float),
            ('KAD', ctypes.c_float),
            ('TimeStepAD', ctypes.c_float),
            ('RDP_gamma', ctypes.c_float),
            ('GM_delta', ctypes.c_float),
            ('huber_delta', ctypes.c_float),
            ('gradV1', ctypes.c_float),
            ('gradV2', ctypes.c_float),
            ('alpha0TGV', ctypes.c_float),
            ('alpha1TGV', ctypes.c_float),
            ('GGMRF_p', ctypes.c_float),
            ('GGMRF_q', ctypes.c_float),
            ('GGMRF_c', ctypes.c_float),
            ('beta', ctypes.c_float),
            ('beta_temporal', ctypes.c_float),
            ('T', ctypes.c_float),
            ('dSizeXBP', ctypes.c_float),
            ('dSizeZBP', ctypes.c_float),
            ('TVsmoothing', ctypes.c_float),
            ('temporalTVsmoothing', ctypes.c_float),
            ('C', ctypes.c_float),
            ('SATVPhi', ctypes.c_float),
            ('eta', ctypes.c_float),
            ('APLSsmoothing', ctypes.c_float),
            ('hyperbolicDelta', ctypes.c_float),
            ('sourceToCRot', ctypes.c_float),
            ('POCS_alpha', ctypes.c_float),
            ('POCS_rMax', ctypes.c_float),
            ('POCS_alphaRed', ctypes.c_float),
            ('POCSepps', ctypes.c_float),
            ('use_psf', ctypes.c_bool),
            ('TOF', ctypes.c_bool),
            ('pitch', ctypes.c_bool),
            ('SPECT', ctypes.c_bool),
            ('PET', ctypes.c_bool),
            ('CT', ctypes.c_bool),
            ('largeDim', ctypes.c_bool),
            ('nChunks', ctypes.c_uint32),
            ('usingLinearizedData', ctypes.c_bool),
            ('loadTOF', ctypes.c_bool),
            ('randomsTOF', ctypes.c_bool),
            ('storeResidual', ctypes.c_bool),
            ('FISTA_acceleration', ctypes.c_bool),
            ('meanFP', ctypes.c_bool),
            ('meanBP', ctypes.c_bool),
            ('useMaskFP', ctypes.c_bool),
            ('useMaskBP', ctypes.c_bool),
            ('usePriorMask', ctypes.c_bool),
            ('orthTransaxial', ctypes.c_bool),
            ('orthAxial', ctypes.c_bool),
            ('enforcePositivity', ctypes.c_bool),
            ('useMultiResolutionVolumes', ctypes.c_bool),
            ('storeMultiResolution', ctypes.c_bool),
            ('save_iter', ctypes.c_bool),
            ('deblurring', ctypes.c_bool),
            ('useMAD', ctypes.c_bool),
            ('useImages', ctypes.c_bool),
            ('useHalf', ctypes.c_bool),
            ('useEFOV', ctypes.c_bool),
            ('CTAttenuation', ctypes.c_bool),
            ('offsetCorrection', ctypes.c_bool),
            ('offsetSqrt', ctypes.c_bool),
            ('relaxationScaling', ctypes.c_bool),
            ('computeRelaxationParameters', ctypes.c_bool),
            ('storeFP', ctypes.c_bool),
            ('use2DTGV', ctypes.c_bool),
            ('med_no_norm', ctypes.c_bool),
            ('NLM_MRP', ctypes.c_bool),
            ('NLTV', ctypes.c_bool),
            ('NLRD', ctypes.c_bool),
            ('NLLange', ctypes.c_bool),
            ('NLGGMRF', ctypes.c_bool),
            ('NLGM', ctypes.c_bool),
            ('NLM_use_anatomical', ctypes.c_bool),
            ('NLAdaptive', ctypes.c_bool),
            ('NLMaxWeight', ctypes.c_bool),
            ('TV_use_anatomical', ctypes.c_bool),
            ('RDPIncludeCorners', ctypes.c_bool),
            ('RDP_use_anatomical', ctypes.c_bool),
            ('useL2Ball', ctypes.c_bool),
            ('fastPDHG', ctypes.c_bool),
            ('saveSens', ctypes.c_bool),
            ('use_64bit_atomics', ctypes.c_bool),
            ('use_32bit_atomics', ctypes.c_bool),
            ('compute_sensitivity_image', ctypes.c_bool),
            ('useFDKWeights', ctypes.c_bool),
            ('useLayeredBP', ctypes.c_bool),
            ('useLayeredFP', ctypes.c_bool),
            ('NVOXELSFP', ctypes.c_uint32),
            ('NVOXELS5', ctypes.c_uint32),
            ('useIndexBasedReconstruction', ctypes.c_bool),
            ('stochasticSubsetSelection', ctypes.c_bool),
            ('useTotLength', ctypes.c_bool),
            ('useParallelBeam', ctypes.c_bool),
            ('useHelical', ctypes.c_bool),
            ('OSEM', ctypes.c_bool),
            ('LSQR', ctypes.c_bool),
            ('CGLS', ctypes.c_bool),
            ('SART', ctypes.c_bool),
            ('FISTA', ctypes.c_bool),
            ('FISTAL1', ctypes.c_bool),
            ('MRAMLA', ctypes.c_bool),
            ('RAMLA', ctypes.c_bool),
            ('ROSEM', ctypes.c_bool),
            ('RBI', ctypes.c_bool),
            ('DRAMA', ctypes.c_bool),
            ('COSEM', ctypes.c_bool),
            ('ECOSEM', ctypes.c_bool),
            ('ACOSEM', ctypes.c_bool),
            ('OSL_OSEM', ctypes.c_bool),
            ('MBSREM', ctypes.c_bool),
            ('BSREM', ctypes.c_bool),
            ('ROSEM_MAP', ctypes.c_bool),
            ('OSL_RBI', ctypes.c_bool),
            ('OSL_COSEM', ctypes.c_uint32),
            ('PKMA', ctypes.c_bool),
            ('SPS', ctypes.c_bool),
            ('PDHG', ctypes.c_bool),
            ('PDHGKL', ctypes.c_bool),
            ('PDHGL1', ctypes.c_bool),
            ('PDDY', ctypes.c_bool),
            ('POCS', ctypes.c_bool),
            ('FDK', ctypes.c_bool),
            ('SAGA', ctypes.c_bool),
            ('BB', ctypes.c_bool),
            ('MRP', ctypes.c_bool),
            ('quad', ctypes.c_bool),
            ('Huber', ctypes.c_bool),
            ('L', ctypes.c_bool),
            ('FMH', ctypes.c_bool),
            ('weighted_mean', ctypes.c_bool),
            ('TV', ctypes.c_bool),
            ('hyperbolic', ctypes.c_bool),
            ('AD', ctypes.c_bool),
            ('APLS', ctypes.c_bool),
            ('TGV', ctypes.c_bool),
            ('NLM', ctypes.c_bool),
            ('RDP', ctypes.c_bool),
            ('GGMRF', ctypes.c_bool),
            ('ProxTV', ctypes.c_bool),
            ('temporalTV', ctypes.c_bool),
            ('temporal_smoothness', ctypes.c_bool),
            ('MAP', ctypes.c_bool),
            ('custom', ctypes.c_bool),
            ('mDim', ctypes.c_uint64),
            ('nIterSaved', ctypes.c_uint64),
            ('sizeScat', ctypes.c_uint64),
            ('sizeRandoms', ctypes.c_uint64),
            ('eFOV', ctypes.c_uint64),
            ('sizeX', ctypes.c_uint64),
            ('sizeZ', ctypes.c_uint64),
            ('sizeAtten', ctypes.c_uint64),
            ('sizeNorm', ctypes.c_uint64),
            ('sizePSF', ctypes.c_uint64),
            ('sizeXYind', ctypes.c_uint64),
            ('sizeZind', ctypes.c_uint64),
            ('xCenterSize', ctypes.c_uint64),
            ('yCenterSize', ctypes.c_uint64),
            ('zCenterSize', ctypes.c_uint64),
            ('sizeV', ctypes.c_uint64),
            ('measElem', ctypes.c_uint64),
            ('seed', ctypes.c_int64),
            ('x', ctypes.POINTER(ctypes.c_float)),
            ('z', ctypes.POINTER(ctypes.c_float)),
            ('uV', ctypes.POINTER(ctypes.c_float)),
            ('dx', ctypes.POINTER(ctypes.c_float)),
            ('dy', ctypes.POINTER(ctypes.c_float)),
            ('dz', ctypes.POINTER(ctypes.c_float)),
            ('bx', ctypes.POINTER(ctypes.c_float)),
            ('by', ctypes.POINTER(ctypes.c_float)),
            ('bz', ctypes.POINTER(ctypes.c_float)),
            ('atten', ctypes.POINTER(ctypes.c_float)),
            ('norm', ctypes.POINTER(ctypes.c_float)),
            ('pituus', ctypes.POINTER(ctypes.c_int64)),
            ('xy_index', ctypes.POINTER(ctypes.c_uint32)),
            ('z_index', ctypes.POINTER(ctypes.c_uint16)),
            ('x_center', ctypes.POINTER(ctypes.c_float)),
            ('y_center', ctypes.POINTER(ctypes.c_float)),
            ('z_center', ctypes.POINTER(ctypes.c_float)),
            ('V', ctypes.POINTER(ctypes.c_float)),
            ('gaussPSF', ctypes.POINTER(ctypes.c_float)),
            ('gaussianNLM', ctypes.POINTER(ctypes.c_float)),
            ('saveNiter', ctypes.POINTER(ctypes.c_uint32)),
            ('Nx', ctypes.POINTER(ctypes.c_uint32)),
            ('Ny', ctypes.POINTER(ctypes.c_uint32)),
            ('Nz', ctypes.POINTER(ctypes.c_uint32)),
            ('randoms', ctypes.POINTER(ctypes.c_float)),
            ('corrVector', ctypes.POINTER(ctypes.c_float)),
            ('x0', ctypes.POINTER(ctypes.c_float)),
            ('offsetVal', ctypes.POINTER(ctypes.c_float)),
            ('dScaleX4', ctypes.POINTER(ctypes.c_float)),
            ('dScaleY4', ctypes.POINTER(ctypes.c_float)),
            ('dScaleZ4', ctypes.POINTER(ctypes.c_float)),
            ('dSizeX', ctypes.POINTER(ctypes.c_float)),
            ('dSizeY', ctypes.POINTER(ctypes.c_float)),
            ('dScaleX', ctypes.POINTER(ctypes.c_float)),
            ('dScaleY', ctypes.POINTER(ctypes.c_float)),
            ('dScaleZ', ctypes.POINTER(ctypes.c_float)),
            ('kerroin4', ctypes.POINTER(ctypes.c_float)),
            ('lam_drama', ctypes.POINTER(ctypes.c_float)),
            ('maskFP', ctypes.POINTER(ctypes.c_uint8)),
            ('maskBP', ctypes.POINTER(ctypes.c_uint8)),
            ('eFOVIndices', ctypes.POINTER(ctypes.c_uint8)),
            ('maskPrior', ctypes.POINTER(ctypes.c_uint8)),
            ('TOFIndices', ctypes.POINTER(ctypes.c_uint8)),
            ('angles', ctypes.POINTER(ctypes.c_float)),
            ('swivelAngles', ctypes.POINTER(ctypes.c_float)),
            ('blurPlanes', ctypes.POINTER(ctypes.c_int32)),
            ('blurPlanes2', ctypes.POINTER(ctypes.c_int32)),
            ('gFilter', ctypes.POINTER(ctypes.c_float)),
            ('gFSize', ctypes.POINTER(ctypes.c_uint64)),
            ('gFilterODRT', ctypes.POINTER(ctypes.c_float)),
            ('gFilterODRTNu', ctypes.c_uint32),
            ('gFilterODRTNv', ctypes.c_uint32),
            ('gFilterODRTNd', ctypes.c_uint32),
            ('gFilterODRTDu', ctypes.c_float),
            ('gFilterODRTDv', ctypes.c_float),
            ('gFilterODRTDd', ctypes.c_float),
            ('gFilterODRTCustom', ctypes.c_uint32),
            ('precondTypeImage', ctypes.POINTER(ctypes.c_bool)),
            ('precondTypeMeas', ctypes.POINTER(ctypes.c_bool)),
            ('referenceImage', ctypes.POINTER(ctypes.c_float)),
            ('filterIm', ctypes.POINTER(ctypes.c_float)),
            ('filter', ctypes.POINTER(ctypes.c_float)),
            ('filter2', ctypes.POINTER(ctypes.c_float)),
            ('Ffilter', ctypes.POINTER(ctypes.c_float)),
            ('s', ctypes.POINTER(ctypes.c_float)),
            ('weights_quad', ctypes.POINTER(ctypes.c_float)),
            ('weights_huber', ctypes.POINTER(ctypes.c_float)),
            ('weighted_weights', ctypes.POINTER(ctypes.c_float)),
            ('APLS_ref_image', ctypes.POINTER(ctypes.c_float)),
            ('lambdaN', ctypes.POINTER(ctypes.c_float)),
            ('lambdaFiltered', ctypes.POINTER(ctypes.c_float)),
            ('alpha_PKMA', ctypes.POINTER(ctypes.c_float)),
            ('alphaPrecond', ctypes.POINTER(ctypes.c_float)),
            ('tauCP', ctypes.POINTER(ctypes.c_float)),
            ('tauCPFilt', ctypes.POINTER(ctypes.c_float)),
            ('sigmaCP', ctypes.POINTER(ctypes.c_float)),
            ('sigma2CP', ctypes.POINTER(ctypes.c_float)),
            ('thetaCP', ctypes.POINTER(ctypes.c_float)),
            ('TOFCenter', ctypes.POINTER(ctypes.c_float)),
            ('TV_ref', ctypes.POINTER(ctypes.c_float)),
            ('trIndices', ctypes.POINTER(ctypes.c_uint16)),
            ('axIndices', ctypes.POINTER(ctypes.c_uint16)),
            ('rayShiftsDetector',ctypes.POINTER(ctypes.c_float)),
            ('rayShiftsSource',ctypes.POINTER(ctypes.c_float)),
            ('detectorVector',ctypes.POINTER(ctypes.c_uint32)),
            ('coneOfResponseStdCoeffA',ctypes.c_float),
            ('coneOfResponseStdCoeffB',ctypes.c_float),
            ('coneOfResponseStdCoeffC',ctypes.c_float),
            ('ellipseCenterX',ctypes.c_float),
            ('ellipseCenterY',ctypes.c_float),
            ('ellipseCenterZ',ctypes.c_float),
            ('ellipseRadiusX',ctypes.c_float),
            ('ellipseRadiusY',ctypes.c_float),
            ('ellipseRadiusZ',ctypes.c_float),
            ('ellipsePower',ctypes.c_float),
            ('NLM_ref', ctypes.POINTER(ctypes.c_float)),
            ('RDP_ref', ctypes.POINTER(ctypes.c_float)),
            ('zSens', ctypes.POINTER(ctypes.c_float)),
            ('sizeZSens', ctypes.c_uint64),
            ('sizeDetectorVector', ctypes.c_uint64),
            ('sensitivityViewWeights', ctypes.POINTER(ctypes.c_float)),
            ('sizeSensitivityViewWeights', ctypes.c_uint64),
            ('imageAttenuationGridDims', ctypes.c_uint32 * 6),
            ('imageAttenuationGridSpacing', ctypes.c_float * 6),
            ('imageAttenuationGridOrigin', ctypes.c_float * 6),
            ('tr_offsets', ctypes.POINTER(ctypes.c_uint32)),
            ('a_L', ctypes.POINTER(ctypes.c_float)),
            ('fmh_weights', ctypes.POINTER(ctypes.c_float)),
            # Keep this sequence in sync with scalarStruct in libHeader.h.
            ('blurPlanesF', ctypes.POINTER(ctypes.c_float)),
            ('blurPlanes2F', ctypes.POINTER(ctypes.c_float)),
            ('CDRFCoeffs6', ctypes.POINTER(ctypes.c_float)),
            ('CDRFOnTheFly', ctypes.c_bool),
            ('type6Cache', ctypes.c_float),
            ('type6AttenuationMode', ctypes.c_int32),
            ('type6RotationCompensation', ctypes.c_bool),
            ('cdrfModel6', ctypes.c_uint32),
            ('bpRot6', ctypes.c_uint32),
            ('radiusPerProj', ctypes.POINTER(ctypes.c_float)),
            ('CORtoDetectorSurface', ctypes.c_float),
            ('normSens', ctypes.POINTER(ctypes.c_float)),
            ('sensXY', ctypes.POINTER(ctypes.c_uint32)),
            ('sensZ', ctypes.POINTER(ctypes.c_uint32)),
            ('sizeNormSens', ctypes.c_uint64),
            ('sensBins', ctypes.c_uint32),
            ('PWLS', ctypes.c_bool),
            ('PWLSElectronicNoise', ctypes.c_float),
            ('curvatureRefresh', ctypes.c_uint32),
            ('sizeMaskBP', ctypes.c_uint64),
            ('geomViews6', ctypes.c_int64),
        ]
