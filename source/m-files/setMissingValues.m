function options = setMissingValues(options)
%SETMISSINGVALUES Sets default values for variables that are missing
%   Utility function

if ~isfield(options, 'CT')
    options.CT = false;
end
if ~isfield(options, 'use_CPU')
    options.use_CPU = false;
end
if ~isfield(options, 'projector_type')
    if options.CT && ~options.use_CPU
        options.projector_type = 4;
    else
        options.projector_type = 11;
    end
end
if ~isfield(options, 'PET')
    options.PET = false;
end
if ~isfield(options, 'SPECT')
    options.SPECT = false;
end
if ~isfield(options, 'useSingles')
    options.useSingles = true;
end
if ~isfield(options, 'largeDim')
    options.largeDim = false;
end
% Number of z-subvolumes. With largeDim the image is streamed in this many
% subvolumes (32, at most the number of slices, if not set; otherwise the
% value must be above 1). Without largeDim a value above 1
% divides the forward projection of projector types 1 (with images), 4 and 5
% into this many z-slabs (CT without PSF, CUDA, HIP and OpenCL, type 5 not
% with OpenCL), which can be faster for large volumes with a small change in
% the results. 0 (default) = not set: 32 subvolumes with largeDim, no z-slabs
% without largeDim. Without largeDim 0 and 1 are off
if ~isfield(options, 'nChunks')
    options.nChunks = 0;
end
if ~isfield(options, 'loadTOF')
    options.loadTOF = true;
end
% True if the randoms/scatter term (options.SinDelayed) is TOF-resolved, i.e. it has the same size and order as the TOF measurements.
% Set automatically by loadCorrections when TOF-resolved scatter data is input with corrections during reconstruction
if ~isfield(options, 'randomsTOF')
    options.randomsTOF = false;
end
if ~isfield(options, 'saveSens')
    options.saveSens = true;
end
if ~isfield(options, 'storeResidual')
    options.storeResidual = false;
end
% By default, use fastPDHG that computes the whole image-domain part in one go
% Applies only to PDHG (L1 and KL as well), PKMA, MBSREM and BSREM
if ~isfield(options, 'fastPDHG')
    options.fastPDHG = true;
end
if ~isfield(options, 'sourceToCRot')
    options.sourceToCRot = 1;
end
if ~isfield(options, 'sourceToDetector')
    options.sourceToDetector = 1;
end
if ~isfield(options,'use_raw_data')
    options.use_raw_data = false;
end
if ~isfield(options,'attenuation_phase')
    options.attenuation_phase = false;
end
if ~isfield(options,'rotateAttImage')
    options.rotateAttImage = 0;
end
if ~isfield(options, 'store_raw_data')
    options.store_raw_data = options.use_raw_data;
end
if ~isfield(options,'cryst_per_block')
    options.cryst_per_block = 0;
end
if ~isfield(options,'linear_multip')
    options.linear_multip = 1;
end
if ~isfield(options, 'dPitch')
    options.dPitch = 0;
end
if ~isfield(options, 'dPitchX') && isfield(options, 'dPitch')
    options.dPitchX = options.dPitch;
end
if ~isfield(options, 'dPitchY') && isfield(options, 'dPitch')
    options.dPitchY = options.dPitch;
end
if ~isfield(options, 'dPitchX')
    options.dPitchX = 0;
end
if ~isfield(options, 'dPitchY')
    if options.dPitchX > 0
        options.dPitchY = options.dPitchX;
    else
        options.dPitchY = 0;
    end
end
if ~isfield(options, 'cr_p')
    if options.dPitchX > 0
        options.cr_p = options.dPitchX;
    else
        options.cr_p = 0;
    end
end
if ~isfield(options, 'cr_pz')
    if options.dPitchY > 0
        options.cr_pz = options.dPitchY;
    else
        if options.cr_p > 0
            options.cr_pz = options.cr_p;
        else
            options.cr_pz = 0;
        end
    end
end
if ~isfield(options, 'axial_fov')
    if options.dPitchY > 0
        options.axial_fov = options.dPitchY;
    else
        options.axial_fov = options.cr_pz;
    end
end
if ~isfield(options, 'custom')
    options.custom = false;
end
if ~isfield(options, 'usingLinearizedData')
    options.usingLinearizedData = false;
end
% Number of iterations (after the first) at the start of which the curvature preconditioner (type 6 / SPS) of the CT count
% model is recomputed with the current estimate as the reference image. 0 = computed only once from the initial image
if ~isfield(options, 'curvatureRefresh')
    options.curvatureRefresh = 0;
end
if ~isfield(options, 'no_data_load')
    options.no_data_load = false;
end
if ~isfield(options, 'TOF_bins') || options.TOF_bins == 0
    options.TOF_bins = 1;
end
if ~isfield(options, 'TOF_bins_used') || options.TOF_bins_used == 0
    if options.TOF_bins > 1
        options.TOF_bins_used = options.TOF_bins;
    else
        options.TOF_bins_used = 1;
    end
end
if ~isfield(options, 'TOF_FWHM')
    options.TOF_FWHM = 0;
end
if ~isfield(options, 'TOF_noise_FWHM')
    options.TOF_noise_FWHM = -1; % Negative = use TOF_FWHM, 0 = no added noise
end
if ~isfield(options,'TOF_width')
    options.TOF_width = 0;
end
if ~isfield(options, 'cryst_per_block_axial')
    options.cryst_per_block_axial = options.cryst_per_block;
end
if ~isfield(options, 'transaxial_multip')
    options.transaxial_multip = 1;
end
if ~isfield(options,'use_machine')
    options.use_machine = 0;
end
if ~isfield(options,'machine_name')
    options.machine_name = '';
end
if ~isfield(options,'use_LMF')
    options.use_LMF = false;
end
if ~isfield(options, 'use_ASCII')
    options = set_GATE_variables(options);
end
if ~isfield(options, 'only_sinos')
    options.only_sinos = false;
end
if ~isfield(options, 'only_reconstructions')
    options.only_reconstructions = false;
end
if ~isfield(options, 'custom')
    options.custom = false;
end
recA = recNames(0);
for kk = 1 : numel(recA)
    if ~isfield(options, recA{kk})
        options.(recA{kk}) = false;
    end
end
recP = recNames(1);
for kk = 1 : numel(recP)
    if ~isfield(options, recP{kk})
        options.(recP{kk}) = false;
    end
end
if isfield(options, 'verticalOffset')
    options.sourceOffsetCol = options.verticalOffset;
end
if ~isfield(options, 'sourceOffsetCol')
    options.sourceOffsetCol = 0;
end
if isfield(options, 'horizontalOffset')
    options.sourceOffsetRow = options.horizontalOffset;
end
if ~isfield(options, 'sourceOffsetRow')
    options.sourceOffsetRow = 0;
end
if ~isfield(options, 'horizontalOffset')
    options.horizontalOffset = options.sourceOffsetRow;
end
if ~isfield(options, 'verticalOffset')
    options.verticalOffset = options.sourceOffsetCol;
end
if ~isfield(options, 'subsets')
    options.subsets = 1;
end
if ~isfield(options, 'subset_type')
    if isfield(options, 'subsetType')
        options.subset_type = options.subsetType;
    else
        options.subset_type = 8;
    end
end
if ~isfield(options, 'useMaskFP')
    options.useMaskFP = false;
end
if ~isfield(options, 'useMaskBP')
    options.useMaskBP = false;
end
if ~isfield(options, 'usePriorMask')
    options.usePriorMask = false;
end
if ~isfield(options, 'offsetCorrection')
    options.offsetCorrection = false;
end
if ~isfield(options, 'offsetSqrtWeights')
    options.offsetSqrtWeights = [];
end
if ~isfield(options, 'offsetFDKDelta')
    options.offsetFDKDelta = 30;
end
if ~isfield(options, 'offsetFDKPad')
    options.offsetFDKPad = [];
end
if ~isfield(options,'bedOffset')
    if ~options.SPECT
        options.bedOffset = [];
    else
        options.bedOffset = 0;
    end
end
if isfield(options,'uCenter')
    options.detOffsetRow = options.uCenter;
end
if isfield(options,'vCenter')
    options.detOffsetCol = options.vCenter;
end
if ~isfield(options,'detOffsetRow')
    options.detOffsetRow = [];
end
if ~isfield(options,'detOffsetCol')
    options.detOffsetCol = [];
end
if ~isfield(options,'uCenter')
    options.detOffsetRow = options.detOffsetRow;
end
if ~isfield(options,'vCenter')
    options.detOffsetCol = options.detOffsetCol;
end
if ~isfield(options, 'pitchRoll')
    options.pitchRoll = [];
end
if ~isfield(options,'nBed')
    options.nBed = 1;
end
if ~isfield(options,'flip_image')
    options.flip_image = false;
end
if ~isfield(options, 'flipImageX')
    options.flipImageX = false;
end
if ~isfield(options, 'flipImageY')
    options.flipImageY = false;
end
if ~isfield(options, 'flipImageZ')
    options.flipImageZ = false;
end
if ~isfield(options,'offangle')
    options.offangle = 0;
end
if ~isfield(options, 'oOffsetX')
    options.oOffsetX = 0;
end
if ~isfield(options, 'oOffsetY')
    options.oOffsetY = 0;
end
if ~isfield(options, 'oOffsetZ')
    options.oOffsetZ = 0;
end
if ~isfield(options, 'ellipseCenterX')
    options.ellipseCenterX = 0;
end
if ~isfield(options, 'ellipseCenterY')
    options.ellipseCenterY = 0;
end
if ~isfield(options, 'ellipseCenterZ')
    options.ellipseCenterZ = 0;
end
if ~isfield(options, 'ellipseRadiusX') || ~isfield(options, 'ellipseRadiusY') || ~isfield(options, 'ellipseRadiusZ')
    options.ellipseRadiusX = options.FOVa_x / 2;
    options.ellipseRadiusY = options.FOVa_y / 2;
    options.ellipseRadiusZ = options.axial_fov / 2;
    options.ellipseParametersDerived = true;
end
if ~isfield(options, 'ellipsePower')
    options.ellipsePower = Inf;
end
if ~isfield(options, 'ellipseCenterOffsetApplied') || ~options.ellipseCenterOffsetApplied
    options.ellipseCenterX = options.ellipseCenterX + options.oOffsetX;
    options.ellipseCenterY = options.ellipseCenterY + options.oOffsetY;
    options.ellipseCenterZ = options.ellipseCenterZ + options.oOffsetZ;
    options.ellipseCenterOffsetApplied = true;
end
if ~isfield(options, 'tube_width_z')
    options.tube_width_z = 0;
end
if ~isfield(options, 'tube_width_xy')
    options.tube_width_xy = 0;
end
if ~isfield(options, 'use_psf')
    options.use_psf = false;
end
if ~isfield(options, 'FWHM')
    options.FWHM = [options.dPitchX options.dPitchX options.dPitchY];
end
if ~isfield(options, 'save_iter')
    options.save_iter = false;
end
if ~isfield(options, 'apply_acceleration')
    options.apply_acceleration = false;
end
if ~isfield(options, 'deblurring')
    options.deblurring = false;
end
if ~isfield(options,'use_device')
    options.use_device = uint32(0);
end
if ~isfield(options,'implementation')
    options.implementation = 2;
end
if ~isfield(options,'platform')
    options.platform = 0;
end
if ~isfield(options, 'use_64bit_atomics')
    options.use_64bit_atomics = false;
end
if ~isfield(options, 'use_CUDA')
    if ismac
        options.use_CUDA = false;
    else
        options.use_CUDA = checkCUDA(options.use_device);
    end
end
if ~isfield(options, 'nRays')
    options.nRays = 1;
end
if ~isfield(options, 'n_rays_transaxial')
    if options.SPECT
        options.n_rays_transaxial = sqrt(options.nRays);
    else
        options.n_rays_transaxial = 1;
    end
end
if ~isfield(options, 'n_rays_axial')
    if options.SPECT
        options.n_rays_axial = sqrt(options.nRays);
    else
        options.n_rays_axial = 1;
    end
end
if ~isfield(options, 'cpu_to_gpu_factor')
    options.cpu_to_gpu_factor = 1;
end
if ~isfield(options,'meanFP')
    options.meanFP = false;
end
if ~isfield(options,'meanBP')
    options.meanBP = false;
end
if ~isfield(options,'useFDKWeights')
    options.useFDKWeights = true;
end
% If true, the measurements of the backprojection of projector type 4 (CT) are stored as a 2D layered texture (one layer per
% projection) instead of a 3D texture. The results are identical, but the backprojection is faster. With projector type 5 the
% integral image of the projections is stored the same way (one layer per projection); not used with the curved detector of
% helical CT. Switched off automatically if a subset has more projections than the device supports layers (usually 2048),
% with Metal and when buffers are used instead of textures. Default is true.
if ~isfield(options,'useLayeredBP')
    options.useLayeredBP = true;
end
% If true, the integral images of the forward projection of projector type 5 are stored as 2D layered textures (one layer per
% image slice) instead of 3D textures. The results are identical, but the forward projection is faster. Switched off
% automatically if the volume has more slices in the x- or y-direction than the device supports layers (usually 2048), with
% Metal and when buffers are used instead of textures. Default is true.
if ~isfield(options,'useLayeredFP')
    options.useLayeredFP = true;
end
% Number of detector columns computed by each thread in the forward projection of projector type 5. The footprint of the first
% column is reused for the others, which makes the forward projection faster. This is exact only when the detector columns are
% parallel to the z-axis and the detector rows are perpendicular to it, i.e. when the detector panel is not tilted or rotated in
% its plane. With such panels (for example a non-zero pitchRoll or custom direction vectors) values larger than 1 are
% approximate: the error is about 0.1 % for rotations of a few milliradians and about 2 % at 10 degrees. Use 1 in such cases,
% the forward projection is then about 1.6 times slower. A flipped column direction is handled exactly with any value.
% Default is 8.
if ~isfield(options,'NVOXELSFP')
    options.NVOXELSFP = 8;
end
% Number of voxels in the axial (z) direction computed by each thread in the backprojection of projector type 5. Two of the four
% integral image values of the previous voxel are reused, which makes the backprojection about two times faster. This is exact when
% the detector panel is not tilted or rotated in its plane. With such panels (for example a non-zero pitchRoll or custom direction
% vectors) values larger than 1 are approximate: for rotations of a few milliradians the effect on the reconstruction is below 0.1 %,
% but the error grows linearly with the rotation and with this value. Use 1 if the panel is rotated by more than about half a degree.
% The curved detector of helical CT always uses 1. Default is 8.
if ~isfield(options,'NVOXELS5')
    options.NVOXELS5 = 8;
end
if ~isfield(options, 'Niter')
    options.Niter = 4;
end
if ~isfield(options, 'filteringIterations') || isempty(options.filteringIterations)
    options.filteringIterations = 0;
end
if ~isfield(options, 'saveNIter') || options.save_iter
    options.saveNIter = uint32([]);
end
if options.Niter - 1 <= max(options.saveNIter(:))
    loc = find(options.saveNIter >= options.Niter - 1, 1, 'first');
    if loc > 1
        options.saveNIter = options.saveNIter(1 : loc - 1);
    else
        options.saveNIter = uint32([]);
    end
end
if ~isa(options.saveNIter,'uint32')
    options.saveNIter = uint32(options.saveNIter);
end
if ~isfield(options,'multiResolutionScale')
    options.multiResolutionScale = .25;
end
if ~isfield(options,'nLayers')
    options.nLayers = 1;
end
% Per-layer parameters of multi-layer scanners: a scalar value is used for all the layers
if options.nLayers > 1
    layerParams = {'cryst_per_block', 'cryst_per_block_axial', 'crystH'};
    for ll = 1 : numel(layerParams)
        if isfield(options, layerParams{ll}) && ~isempty(options.(layerParams{ll}))
            if isscalar(options.(layerParams{ll}))
                options.(layerParams{ll}) = repmat(options.(layerParams{ll}), 1, options.nLayers);
            elseif numel(options.(layerParams{ll})) < options.nLayers
                error(['options.' layerParams{ll} ' has ' num2str(numel(options.(layerParams{ll}))) ' elements, but options.nLayers = ' num2str(options.nLayers) '. Input either a scalar (the same value for all the layers) or one value for each layer.'])
            end
        end
    end
    % The pseudo rings (number of pseudo rings or the positions of them) are inserted with a common axial block size
    if isfield(options, 'pseudot') && ~isempty(options.pseudot) && sum(options.pseudot(:)) > 0 && ...
            isfield(options, 'cryst_per_block_axial') && numel(unique(options.cryst_per_block_axial)) > 1
        error('Pseudo rings are not supported with layers that have a different number of axial crystals (cryst_per_block_axial).')
    end
end
if ~isfield(options,'tauCP') || (isfield(options,'tauCP') && isempty(options.tauCP))
    options.tauCP = 0;
end
if ~isfield(options,'thetaCP') || (isfield(options,'thetaCP') && isempty(options.thetaCP))
    options.thetaCP = 1;
end
if ~isfield(options,'sigmaCP') || (isfield(options,'sigmaCP') && isempty(options.sigmaCP))
    options.sigmaCP = 1;
end
if ~isfield(options, 'sigma2CP')
    options.sigma2CP = options.sigmaCP;
end
if ~isfield(options, 'tauCPFilt') || isempty(options.tauCPFilt)
    options.tauCPFilt = 0;
end
if ~isfield(options,'powerIterations') || (isfield(options,'powerIterations') && isempty(options.powerIterations))
    options.powerIterations = 20;
end
if ~isfield(options,'derivativeType')
    options.derivativeType = 0;
end
if ~isfield(options,'enforcePositivity')
    options.enforcePositivity = true;
end
if ~isfield(options,'precondTypeImage')
    options.precondTypeImage = [false;false;false;false;false;false;false];
end
if numel(options.precondTypeImage) < 7
    if size(options.precondTypeImage, 1) > 1
        options.precondTypeImage = [options.precondTypeImage;false(7-numel(options.precondTypeImage),1)];
    else
        options.precondTypeImage = [options.precondTypeImage,false(7-numel(options.precondTypeImage),1)'];
    end
end
if ~isfield(options,'precondTypeMeas')
    options.precondTypeMeas = [false;false];
end
if numel(options.precondTypeMeas) < 2
    options.precondTypeMeas = [options.precondTypeMeas;false(2-numel(options.precondTypeMeas),1)];
end
if ~isfield(options, 'gradV1')
    options.gradV1 = 0.5;
end
if ~isfield(options, 'gradV2')
    options.gradV2 = 2.5;
end
if ~isfield(options, 'gradInitIter')
    options.gradInitIter = options.subsets;
end
if ~isfield(options, 'gradLastIter')
    options.gradLastIter = options.gradInitIter;
end
if ~isfield(options, 'filterWindow')
    options.filterWindow = 'hamming';
end
if ~isfield(options, 'cutoffFrequency')
    options.cutoffFrequency = 1;
end
if ~isfield(options, 'normalFilterSigma')
    options.normalFilterSigma = 0.25;
end
if ~isfield(options, 'useZeroPadding')
    options.useZeroPadding = false;
end
if ~isfield(options, 'use_binary')
    options.use_binary = false;
end
if ~isfield(options, 'pitch')
    options.pitch = false;
end
if ~isfield(options,'TOF_bins')
    options.TOF_bins = 1;
end
if ~isfield(options,'TOF_width')
    options.TOF_width = 0;
end
if ~isfield(options,'compute_sensitivity_image')
    options.compute_sensitivity_image = false;
end
% Optional (not set here) options of the sensitivity image of list-mode data:
% options.xSens, options.zSens = detector coordinates for systems that the scanner settings (cylindrical rings) cannot
%   describe. xSens: x and y of all detectors of one transaxial ring, two values for each detector (layers one after another,
%   det_per_ring = numel(xSens) / 2 / nLayers). zSens: axial coordinates (z) of the rings (rings = numel(zSens) / nLayers). The
%   sensitivity image is computed for all pairs of the product grid (every transaxial detector x every ring) with every other.
%   Pairs that are not measured are removed with options.normSens (see below), which the normalization correction needs here.
% options.normSens = pair normalization table of the sensitivity image: one value (a multiplier, like options.normalization)
%   for each ordered pair of the sensitivity image grid, det_per_ring^2 * rings^2 * nLayers^2 elements, where det_per_ring and
%   rings are from xSens and zSens if they are given and the scanner values otherwise. Index = a + b * det_per_ring +
%   (ringA * rings + ringB) * det_per_ring^2 (an array of size [det_per_ring, det_per_ring, rings, rings] indexed (a, b, ringB, ringA); with layers the
%   layer pair (layerA * nLayers + layerB) is the slowest dimension). Only the pairs of one orientation are read (a < b, or
%   a == b and ringA < ringB), the others are ignored. Pairs that must not count (e.g. both detectors on the same panel) are set
%   to zero. Needed to normalize the sensitivity image with xSens/zSens or custom detector coordinates, options.normalization
%   has to contain one value for each event then. Not supported with dynamic data or the CPU implementation. Index-based data
%   with a sinogram normalization and without xSens/zSens does not need it (loadCorrections stores the sinogram and the lookup
%   tables in options.normSens, options.sensXY, options.sensZ and options.sensBins).
if ~isfield(options,'listmode')
    options.listmode = false;
end
if ~isfield(options,'useIndexBasedReconstruction')
    options.useIndexBasedReconstruction = false;
end
if ~isfield(options,'sampling_raw')
    options.sampling_raw = 1;
end
if ~isfield(options,'nProjections')
    options.nProjections = 1;
end
if ~isfield(options,'oOffsetX')
    options.oOffsetX = 0;
end
if ~isfield(options,'oOffsetY')
    options.oOffsetY = 0;
end
if ~isfield(options,'oOffsetZ')
    options.oOffsetZ = 0;
end
if ~isfield(options, 'FOVa_y')
    if isfield(options, 'FOVa_x')
        options.FOVa_y = options.FOVa_x;
    else
        options.FOVa_y = 0;
    end
end
if ~isfield(options, 'FOVa_x')
    options.FOVa_x = 0;
end
if ~isfield(options, 'Nz')
    options.Nz = 1;
end
if ~isfield(options, 'x0')
    if options.CT
        options.x0 = ones(options.Nx, options.Ny, options.Nz) * 1e-4;
    else
        options.x0 = ones(options.Nx, options.Ny, options.Nz);
    end
end
if ~isfield(options, 'dL')
    options.dL = 0;
end
if ~isfield(options, 'epps')
    options.epps = 1e-5;
end
if ~isfield(options, 'use_Shuffle')
    options.use_Shuffle = false;
end
if ~isfield(options, 'use_fsparse')
    options.use_fsparse = false;
end
if ~isfield(options, 'med_no_norm')
    options.med_no_norm = false;
end
if ~isfield(options, 'errorChecking')
    % Set to false to skip the error checking (OMEGA_error_check)
    options.errorChecking = true;
end
if ~isfield(options, 'blocks_per_ring')
    options.blocks_per_ring = 1;
end
if ~isfield(options, 'diameter')
    options.diameter = 1;
end
if ~isfield(options, 'span')
    options.span = 3;
end
if ~isfield(options, 'binning')
    options.binning = 1;
end
if ~isfield(options, 'tube_radius')
    options.tube_radius = sqrt(2) * (options.cr_pz / 2);
end
if ~isfield(options, 'voxel_radius')
    options.voxel_radius = 1;
end
if ~isfield(options, 'use_32bit_atomics')
    options.use_32bit_atomics = false;
end
if ~isfield(options, 'precompute')
    options.precompute = false;
end
if ~isfield(options, 'precompute_obs_matrix')
    options.precompute_obs_matrix = false;
end
if ~isfield(options, 'precompute_lor')
    options.precompute_lor = false;
end
if ~isfield(options, 'precompute_all')
    options.precompute_all = false;
end
if ~isfield(options, 'verbose')
    options.verbose = 1;
end
if ~isfield(options, 'tot_time')
    options.tot_time = inf;
end
if ~isfield(options, 'partitions')
    options.partitions = 1;
end
if ~isfield(options, 'Nt')
    options.Nt = 1;
end
if ~isfield(options, 'start')
    options.start = 0;
end
if ~isfield(options, 'end')
    options.end = options.tot_time;
end
if ~isfield(options, 'randoms_correction')
    options.randoms_correction = false;
end
if ~isfield(options, 'variance_reduction')
    options.variance_reduction = false;
end
if ~isfield(options, 'randoms_smoothing')
    options.randoms_smoothing = false;
end
if ~isfield(options, 'scatter_correction')
    options.scatter_correction = false;
end
if ~isfield(options, 'scatter_variance_reduction')
    options.scatter_variance_reduction = false;
end
if ~isfield(options, 'normalize_scatter')
    options.normalize_scatter = false;
end
if ~isfield(options, 'scatter_smoothing')
    options.scatter_smoothing = false;
end
if ~isfield(options, 'subtract_scatter')
    options.subtract_scatter = true;
end
if ~isfield(options, 'scatter')
    options.scatter = false;
end
if ~isfield(options, 'additionalCorrection')
    options.additionalCorrection = false;
end
% PET scatter estimate. Sinogram data: a sinogram (non-TOF sinograms are divided evenly among the TOF bins). List-mode and index-based
% data (scatter_correction and subtract_scatter): the additive term of each event, one value per event in the order of the events
% (options.trIndex/axIndex, or the custom coordinates), before the subsets. Unit: measured counts expected for the LOR of the event,
% in the TOF bin of the event (with TOF data), over the frame; model: ybar = n * (A x) + s, with no division by the normalization,
% attenuation, TOF bins or the number of LORs in a bin. Randoms can be added into the same vector
if ~isfield(options, 'ScatterC')
    options.ScatterC = [];
end
% Single scatter simulation (SSS) based PET scatter correction
% Master switch: compute the scatter estimate with the built-in SSS algorithm
if ~isfield(options, 'computePETScatter')
    options.computePETScatter = false;
end
% Number of outer scatter-estimation iterations (reconstruct -> estimate
% scatter -> rescale, repeated). Each iteration recomputes the scatter from
% the latest reconstructed image
if ~isfield(options, 'nScatterIter')
    options.nScatterIter = 2;
end
% Scatter tail scaling method: 0 = one global tail least-squares factor, 1 = a separate
% factor per axial (direct) plane, smoothed
if ~isfield(options, 'scatterScale')
    options.scatterScale = 0;
end
% LOR sampling factor for the SSS (only every coarseness_factor:th LOR is
% simulated, the rest are interpolated)
if ~isfield(options, 'coarseness_factor')
    options.coarseness_factor = 5;
end
% Number of scatter points is at most nbr^3
if ~isfield(options, 'nbr')
    options.nbr = 12;
end
% Lowest attenuation coefficient (1/mm) accepted as scattering material. An empty
% value lets computeRawSSS use its default (1e-3 1/mm: safely below any tissue, well above
% air). Set this explicitly if the attenuation map has dense inserts or noise.
if ~isfield(options, 'mu_limit')
    options.mu_limit = [];
end
% The scatter-tail mask is built from the attenuation image restricted to the morphological opening of mu > mu_limit, which
% removes thin structures such as the patient bed (they would push the tail beyond the bed, where the single scatter is
% negligible, and the tail fit would over-scale the scatter). sssMaskOpening is the radius (mm) of the opening, 0 = off (the tail
% mask is built from the full attenuation image). The scatter simulation itself always uses the full attenuation image.
if ~isfield(options, 'sssMaskOpening')
    options.sssMaskOpening = 6;
end
% Exponent p of the energy-dependent detection efficiency (511/E)^p, relative to 511 keV, that multiplies the energy-window
% acceptance of every photon in the SSS (the photopeak efficiency rises at lower energy). 0 = off.
if ~isfield(options, 'sssDetEffExponent')
    options.sssDetEffExponent = 0;
end
% Optional attenuation image used only for the tail mask (e.g. the mu-map without the bed), same number of voxels as
% options.vaimennus. Empty = derived from options.vaimennus with sssMaskOpening; if given, it takes precedence.
if ~isfield(options, 'sssMaskAttenuation')
    options.sssMaskAttenuation = [];
end
% Optional double scatter simulation (Watson, Hu and Zhou, IEEE TRPMS 4(5):570-584, 2020).
% Adds the second order scatter on top of the single scatter; costs roughly nDSSpairs times
% the single scatter combine step, so it is off by default.
if ~isfield(options, 'useDSS')
    options.useDSS = false;
end
% Scatter point pair multiplicity M: how many partners each scatter point is paired with
if ~isfield(options, 'nDSSpairs')
    options.nDSSpairs = 8;
end
% Place each scatter point at a deterministic pseudo-random position inside its grid cell instead of the
% cell center (identical in MATLAB and Python). An empty value means on when useDSS is true and off otherwise;
% true/false overrides. The jitter removes the angular artifact that the regular scatter point grid causes in
% the double scatter (all point pair directions are lattice vectors).
if ~isfield(options, 'scatterPointJitter')
    options.scatterPointJitter = [];
end
% Scatter point separation (mm) below which the 1/R^2 between the two scatter points is
% replaced by its analytic radial average (Watson et al. 2020, eqs 3-5)
if ~isfield(options, 'DSSRs')
    options.DSSRs = 25;
end
% Angle and plane step of the double scatter LOR grid: the double scatter is evaluated on every DSSAngleStep:th angle and every
% DSSPlaneStep:th plane of each segment and interpolated in between (1 = every angle/plane; the radial dimension is never thinned)
if ~isfield(options, 'DSSAngleStep')
    options.DSSAngleStep = 4;
end
if ~isfield(options, 'DSSPlaneStep')
    options.DSSPlaneStep = 4;
end
% Optional user-given scatter efficiency (see SSSEFFICIENCY). Empty = the plane-averaged normalization. Otherwise
% used as it is: NSinos values (one per sinogram plane) or at least Ndist*Nang*NSinos values (one per LOR).
if ~isfield(options, 'sssEfficiency')
    options.sssEfficiency = [];
end
% Optional mat-file for the SSS scatter estimate. If not empty, the estimate is saved to it when it has been computed and loaded from
% it when it exists (the sums of the data and the scatter settings are stored with it and checked on loading, see
% COMPUTEPETSCATTERESTIMATE). Empty = the estimate is always computed and never saved.
if ~isfield(options, 'sssEstimateFile')
    options.sssEstimateFile = '';
end
% Lower energy discriminator level (keV)
if ~isfield(options, 'E_LLD')
    options.E_LLD = 350;
end
% Upper energy discriminator level (keV)
if ~isfield(options, 'E_UHD')
    options.E_UHD = 650;
end
% Energy resolution FWHM (keV) of the detectors. This has no sensible default
% and MUST be provided by the user when computePETScatter is enabled; a value
% of 0 triggers an error in sssCheckOptions (run by OMEGA_error_check and always by reconstructions_main)
if ~isfield(options, 'Delta_E')
    options.Delta_E = 0;
end
if ~isfield(options, 'attenuation_correction')
    options.attenuation_correction = false;
end
if ~isfield(options, 'CT_attenuation')
    options.CT_attenuation = true;
end
if ~isfield(options, 'attIncm')
    options.attIncm = false;
end
if ~isfield(options, 'dualLayerSubmodule')
    options.dualLayerSubmodule = false;
end
if ~isfield(options, 'attenuation_datafile')
    options.attenuation_datafile = '';
end
if ~isfield(options, 'vaimennus')
    if options.useSingles
        options.vaimennus = single([]);
    else
        options.vaimennus = [];
    end
end
if ~isfield(options, 'SinM')
    options.SinM = [];
end
if ~isfield(options, 'SinDelayed')
    options.SinDelayed = [];
end
if ~isfield(options, 'compute_normalization')
    options.compute_normalization = false;
end
if ~isfield(options, 'normalization_options')
    options.normalization_options = [1 1 1 1];
end
if ~isfield(options, 'normalization_phantom_radius')
    options.normalization_phantom_radius = inf;
end
if ~isfield(options, 'normalization_fit_cylinder')
    options.normalization_fit_cylinder = true;
end
if ~isfield(options, 'normalization_attenuation')
    options.normalization_attenuation = [];
end
if ~isfield(options, 'normalization_scatter_correction')
    options.normalization_scatter_correction = false;
end
if ~isfield(options, 'normalization_correction')
    options.normalization_correction = false;
end
if ~isfield(options, 'use_user_normalization')
    options.use_user_normalization = false;
end
if ~isfield(options, 'normalization_datafile')
    options.normalization_datafile = '';
end
if ~isfield(options, 'normalization')
    if options.useSingles
        options.normalization = single([]);
    else
        options.normalization = [];
    end
end
if ~isfield(options, 'arc_correction')
    options.arc_correction = false;
end
if ~isfield(options, 'arc_interpolation')
    options.arc_interpolation = 'linear';
end
if ~isfield(options, 'global_correction_factor')
    options.global_correction_factor = [];
end
if ~isfield(options, 'corrections_during_reconstruction')
    options.corrections_during_reconstruction = true;
end
if ~isfield(options, 'ordinaryPoisson')
    options.ordinaryPoisson = options.corrections_during_reconstruction;
end
if ~isfield(options, 'ndist_side')
    options.ndist_side = 1;
end
if ~isfield(options, 'sampling')
    options.sampling = 1;
end
if ~isfield(options, 'sampling_interpolation_method')
    options.sampling_interpolation_method = 'linear';
end
if ~isfield(options, 'fill_sinogram_gaps')
    options.fill_sinogram_gaps = false;
end
if ~isfield(options, 'obtain_trues')
    options.obtain_trues = false;
end
if ~isfield(options, 'reconstruct_trues')
    options.reconstruct_trues = false;
end
if ~isfield(options, 'store_scatter')
    options.store_scatter = false;
end
if ~isfield(options, 'scatter_components')
    options.scatter_components = [1 1 0 0];
end
if ~isfield(options, 'reconstruct_scatter')
    options.reconstruct_scatter = false;
end
if ~isfield(options, 'store_randoms')
    options.store_randoms = false;
end
if ~isfield(options, 'source')
    options.source = false;
end
if ~isfield(options, 'pseudot')
    options.pseudot = [];
end
if ~isfield(options,'Ndist')
    options.Ndist = 400;
end
if ~isfield(options, 'rings')
    if isfield(options, 'cryst_per_block')
        % The number of rings is the number of axial crystals per block (of the layer with the most of them in multi-layer
        % scanners, i.e. the common block structure) times the number of axial blocks
        if isfield(options, 'linear_multip') && isfield(options, 'cryst_per_block')
            options.rings = options.linear_multip * max(options.cryst_per_block_axial);
        elseif isfield(options, 'cryst_per_block')
            options.rings = max(options.cryst_per_block_axial);
        end
    else
        options.rings = 1;
    end
end
if ~isfield(options,'ring_difference')
    options.ring_difference = options.rings - 1;
end
if ~isfield(options, 'ring_difference_raw')
    options.ring_difference_raw = options.rings - 1;
end
if ~isfield(options, 'det_per_ring')
    if isfield(options, 'blocks_per_ring') && isfield(options, 'cryst_per_block')
        % Common block structure of the layers: the layer with the most crystals per block
        options.det_per_ring = options.blocks_per_ring*max(options.cryst_per_block)*options.transaxial_multip;
    else
        if ~isfield(options, 'Nang')
            options.Nang = 1;
        end
        options.det_per_ring = options.Nang * 2 * options.Ndist;
    end
end
if ~isfield(options, 'det_w_pseudo')
    options.det_w_pseudo = options.det_per_ring(end);
end
if ~isfield(options, 'detectors')
    options.detectors = options.det_w_pseudo*options.rings;
end
if ~isfield(options,'Nang')
    if isfield(options,'det_w_pseudo') && options.det_w_pseudo > 0 
        options.Nang = options.det_w_pseudo / 2;
    else
        options.Nang = 1;
    end
end
if ~isfield(options, 'segment_table') && isfield(options, 'span') && options.span > 0
    if options.span == 1
        options.segment_table = options.rings^2;
    else
        options.segment_table = [options.rings*2-1, options.rings*2-1 - (options.span + 1):-options.span*2:max(options.rings*2-1 - options.ring_difference*2, options.rings - options.ring_difference)];
        if exist('OCTAVE_VERSION','builtin') == 0 && exist('repelem', 'builtin') == 0
            options.segment_table = [options.segment_table(1), repeat_elem(options.segment_table(2:end),2,1)];
        else
            options.segment_table = [options.segment_table(1), repelem(options.segment_table(2:end),2)];
        end
    end
end
if ~isfield(options,'NSinos')
    if isfield(options, 'TotSinos')
        options.NSinos = options.TotSinos;
    elseif isfield(options, 'segment_table')
        options.NSinos = sum(options.segment_table);
    else
        options.NSinos = 1;
    end
end
if ~isfield(options,'TotSinos')
    options.TotSinos = options.NSinos;
end
if ~isfield(options, 'h')
    options.h = 2;
end
if ~isfield(options, 'U')
    options.U = 10000;
end
if ~isfield(options, 'Ndx')
    options.Ndx = 1;
end
if ~isfield(options, 'Ndy')
    options.Ndy = 1;
end
if ~isfield(options, 'Ndz')
    options.Ndz = 1;
end
if ~isfield(options, 'weights')
    options.weights = [];
end
if ~isfield(options, 'weights_huber')
    options.weights_huber = [];
end
if ~isfield(options, 'a_L')
    options.a_L = [];
end
if ~isfield(options, 'oneD_weights')
    options.oneD_weights = false;
end
if ~isfield(options, 'fmh_weights')
    options.fmh_weights = [];
end
if ~isfield(options, 'fmh_center_weight')
    options.fmh_center_weight = 4;
end
if ~isfield(options, 'mean_type')
    options.mean_type = 4;
end
if ~isfield(options, 'weighted_weights')
    options.weighted_weights = [];
end
if ~isfield(options, 'weighted_center_weight')
    options.weighted_center_weight = 2;
end
if ~isfield(options, 'TVsmoothing')
    options.TVsmoothing = 1e-2;
end
if ~isfield(options, 'temporalTVsmoothing')
    options.temporalTVsmoothing = 1e-2;
end
if ~isfield(options, 'temporal_smoothness')
    options.temporal_smoothness = false;
end
if ~isfield(options, 'temporalTV')
    options.temporalTV = false;
end
if ~isfield(options, 'beta_temporal')
    options.beta_temporal = 0;
end
if ~isfield(options, 'tau')
    options.tau = 1e-8;
end
if ~isfield(options, 'TV_use_anatomical')
    options.TV_use_anatomical = false;
end
if ~isfield(options, 'TVtype')
    options.TVtype = 1;
end
if ~isfield(options, 'T')
    options.T = 0.01;
end
if ~isfield(options, 'C')
    options.C = 1;
end
if ~isfield(options, 'FluxType')
    options.FluxType = 1;
end
if ~isfield(options, 'DiffusionType')
    options.DiffusionType = 2;
end
if ~isfield(options, 'eta')
    options.eta = 1e-5;
end
if ~isfield(options, 'APLSsmoothing')
    options.APLSsmoothing = 1e-5;
end
if ~isfield(options, 'Nlx')
    options.Nlx = 1;
end
if ~isfield(options, 'Nly')
    options.Nly = 1;
end
if ~isfield(options, 'Nlz')
    options.Nlz = 1;
end
if ~isfield(options, 'RDP_gamma')
    options.RDP_gamma = 1;
end
if ~isfield(options, 'RDPIncludeCorners')
    options.RDPIncludeCorners = false;
end
if ~isfield(options, 'RDP_use_anatomical')
    options.RDP_use_anatomical = false;
end
if ~isfield(options, 'NLM_use_anatomical')
    options.NLM_use_anatomical = false;
end
if ~isfield(options, 'NLTV')
    options.NLTV = false;
end
if ~isfield(options, 'NLRD')
    options.NLRD = false;
end
if ~isfield(options, 'NLLange')
    options.NLLange = false;
end
if ~isfield(options, 'NLGGMRF')
    options.NLGGMRF = false;
end
if ~isfield(options, 'NLGM')
    options.NLGM = false;
end
if ~isfield(options, 'GM_delta')
    options.GM_delta = 1;
end
if ~isfield(options, 'NLM_MRP')
    options.NLM_MRP = false;
end
if ~isfield(options, 'NLAdaptive')
    options.NLAdaptive = false;
end
if ~isfield(options, 'NLMaxWeight')
    options.NLMaxWeight = false;
end
if ~isfield(options, 'NLAdaptiveConstant')
    options.NLAdaptiveConstant = 1e-5;
end
if ~isfield(options, 'sigma')
    options.sigma = 1;
end
% Same defaults as in Python
if ~isfield(options, 'huber_delta')
    options.huber_delta = 1;
end
if ~isfield(options, 'NLM_gauss')
    options.NLM_gauss = 2;
end
if ~isfield(options, 'TimeStepAD')
    options.TimeStepAD = 1;
end
if ~isfield(options, 'KAD')
    options.KAD = 1;
end
if ~isfield(options, 'NiterAD')
    options.NiterAD = 1;
end
if ~isfield(options, 'weights_RDP')
    options.weights_RDP = [];
end
if ~isfield(options, 'name')
    options.name = [];
end
if ~isfield(options, 'segment_table')
    options.segment_table = [];
end
if ~isfield(options, 'lor_a')
    options.lor_a = [];
end
if ~isfield(options, 'lor_orth')
    options.lor_orth = [];
end
if ~isfield(options, 'alpha0TGV')
    options.alpha0TGV = 0;
end
if ~isfield(options, 'alpha1TGV')
    options.alpha1TGV = 0;
end
if ~isfield(options, 'useL2Ball')
    options.useL2Ball = true;
end
if ~isfield(options, 'useMAD')
    options.useMAD = true;
end
if ~isfield(options, 'useImages')
    if options.projector_type == 6 || ismac
        options.useImages = false;
    else
        options.useImages = true;
    end
end
if ~isfield(options, 'useEFOV')
    options.useEFOV = false;
end
if ~isfield(options, 'eFOVShift')
    options.eFOVShift = [0 0 0];
end
if ~isfield(options, 'useExtrapolation')
    options.useExtrapolation = false;
end
if ~isfield(options, 'flat')
    options.flat = 0;
end
if ~isfield(options, 'eFOVIndices')
    options.eFOVIndices = [];
end
if ~isfield(options, 'NxOrig')
    options.NxOrig = options.Nx;
end
if ~isfield(options, 'NyOrig')
    options.NyOrig = options.Ny;
end
if ~isfield(options, 'NzOrig')
    options.NzOrig = options.Nz;
end
if ~isfield(options, 'NxPrior')
    options.NxPrior = options.NxOrig;
end
if ~isfield(options, 'NyPrior')
    options.NyPrior = options.NyOrig;
end
if ~isfield(options, 'NzPrior')
    options.NzPrior = options.NzOrig;
end
if ~isfield(options, 'use2DTGV')
    options.use2DTGV = false;
end
if ~isfield(options, 'rho_PKMA')
    options.rho_PKMA = .45;
end
if ~isfield(options, 'delta_PKMA')
    options.delta_PKMA = 100;
end
if ~isfield(options, 'useMultiResolutionVolumes')
    options.useMultiResolutionVolumes = false;
end
if ~isfield(options, 'storeMultiResolution') % TODO: true value stores all multi-resolution volumes as cell array.
    options.storeMultiResolution = false;
end
if ~isfield(options, 'nMultiVolumes')
    options.nMultiVolumes = 0;
end
if ~isfield(options,'relaxationScaling')
    options.relaxationScaling = false;
end
if ~isfield(options,'computeRelaxationParameters')
    options.computeRelaxationParameters = false;
end
if ~isfield(options, 'lambda')
    options.lambda = [];
end
if ~isfield(options, 'PDAdaptiveType')
    options.PDAdaptiveType = 0;
end
if ~isfield(options, 'PWLS')
    options.PWLS = false;
end
if ~isfield(options, 'PWLSElectronicNoise')
    options.PWLSElectronicNoise = 0;
end
if ~isfield(options, 'storeFP')
    options.storeFP = false;
end
if isfield(options,'xSize') && ~isfield(options,'nRowsD')
    options.nRowsD = options.xSize;
end
if isfield(options,'ySize') && ~isfield(options,'nColsD')
    options.nColsD = options.ySize;
end
if isfield(options,'Ndist') && ~isfield(options,'nRowsD')
    options.nRowsD = options.Ndist;
end
if isfield(options,'Nang') && ~isfield(options,'nColsD')
    options.nColsD = options.Nang;
end
if ~isfield(options,'nColsD')
    options.nColsD = 1;
end
if ~isfield(options, 'derivType')
    options.derivType = 0;
end
if ~isfield(options, 'Nf')
    options.Nf = 0;
end
if ~isfield(options,'hyperbolicDelta')
    options.hyperbolicDelta = 1;
end
if ~isfield(options,'POCS_NgradIter')
    options.POCS_NgradIter = 20;
end
if ~isfield(options,'POCS_alpha')
    options.POCS_alpha = 0.2;
end
if ~isfield(options,'POCS_rMax')
    options.POCS_rMax = .95;
end
if ~isfield(options,'POCS_alphaRed')
    options.POCS_alphaRed = .95;
end
if ~isfield(options,'POCSepps')
    options.POCSepps = 1e-4;
end
if ~isfield(options, 'FISTA_acceleration')
    options.FISTA_acceleration = false;
end
if ~isfield(options, 'FISTAType')
    options.FISTAType = 0;
end
if ~isfield(options,'normZ')
    options.normZ = 1;
end
if ~isfield(options,'maskFPZ')
    options.maskFPZ = 1;
end
if ~isfield(options,'maskBPZ')
    options.maskBPZ = 1;
end
if ~isfield(options, 'stochasticSubsetSelection')
    options.stochasticSubsetSelection = false;
end
if ~isfield(options, 'seed')
    options.seed = -1;
end
if ~isfield(options, 'useParallelBeam')
    options.useParallelBeam = false;
end
if ~isfield(options, 'useHelical')
    options.useHelical = false;
end
if ~isfield(options, 'useParkerWeights')
    options.useParkerWeights = false;
end
if ~isfield(options, 'helicalRadius')
    options.helicalRadius = 0;
end
if ~isfield(options, 'useTotLength')
    options.useTotLength = true;
end
if ~isfield(options, 'coneOfResponseStdCoeffA')
    options.coneOfResponseStdCoeffA = -1;
end
if ~isfield(options, 'coneOfResponseStdCoeffB')
    options.coneOfResponseStdCoeffB = -1;
end
if ~isfield(options, 'coneOfResponseStdCoeffC')
    options.coneOfResponseStdCoeffC = -1;
end
if ~isfield(options, 'colL') % Legacy uniform SPECT collimator hole length
    options.colL = 1;
end
% Resolve the legacy uniform value at the input boundary. Internal SPECT code uses colLxy/colLz only.
if ~isfield(options, 'colLxy') || isempty(options.colLxy) || options.colLxy <= 0 % SPECT transaxial collimator hole length
    options.colLxy = options.colL;
end
if ~isfield(options, 'colLz') || isempty(options.colLz) || options.colLz <= 0 % SPECT axial collimator hole length
    options.colLz = options.colL;
end
if ~isfield(options, 'colD') % SPECT collimator distance from detector surface
    options.colD = 1;
end
if ~isfield(options, 'colR') % SPECT collimator hole radius
    options.colR = 1;
end
if ~isfield(options, 'colFxy') % SPECT collimator focal distance
    options.colFxy = Inf; % Parallel-hole
end
if ~isfield(options, 'colFz') % SPECT collimator focal distance
    options.colFz = Inf; % Parallel-hole
end
if ~isfield(options, 'rayShiftsDetector')
    options.rayShiftsDetector = [];
end
if ~isfield(options, 'rayShiftsSource')
    options.rayShiftsSource = [];
end
if ~isfield(options, 'nHeads') || isempty(options.nHeads)
    options.nHeads = 1;
end
if options.SPECT && (~isfield(options, 'DetectorVector') || isempty(options.DetectorVector))
    options.DetectorVector = zeros(options.nProjections, 1, 'uint32');
end
if ~isfield(options, 'iR')
    options.iR = 1;
end
if ~isfield(options, 'CORtoDetectorSurface') % SPECT detector surface distance from detector centre of rotation
    options.CORtoDetectorSurface = 0;
end
if ~isfield(options, 'swivelAngles')
    options.swivelAngles = [];
end
% Compute the collimator-detector response of the rotation-based projector separately for every
% projection instead of shifting a precomputed filter bank. Left empty, this is determined
% automatically based on whether the detector-to-FOV distance varies between projections.
if ~isfield(options, 'CDRFOnTheFly')
    options.CDRFOnTheFly = [];
end
% Compute only the detector bins with the rotation-based projector instead of padding the projections
% to cover the whole FOV. Faster when the detector is small compared to the FOV, and the sensitivity
% image then only includes rays that were actually measured. Left empty, this is enabled automatically when
% the detector covers less than the FOV in either direction and disabled otherwise.
if ~isfield(options, 'cropProjections')
    options.cropProjections = [];
end
% Projector type 6: the model of the collimator response of the on-the-fly CDRF (options.CDRFOnTheFly). 'gaussian' (default) is one
% Gaussian for the geometric collimator response and the intrinsic resolution, 'square' is for square holes: the geometric response is a
% triangle with the same FWHM, convolved with the Gaussian of the intrinsic resolution. Case-insensitive.
if ~isfield(options, 'CDRFModel')
    options.CDRFModel = 'gaussian';
end
% Projector type 6: how the backprojection rotates a view back into the image (GPU backends). 'adjoint' (default) is the exact transpose of
% the bilinear rotation of the forward projection, so that the forward and the backprojection are an adjoint pair (the dot test holds to the
% float precision); 'fast' is a bilinear gather at the position of the inverse rotation, which is cheaper but only an approximate transpose.
% Case-insensitive.
if ~isfield(options, 'type6BPRotation')
    options.type6BPRotation = 'adjoint';
end
% Type-6 device cache limit in MiB. Empty selects automatic sizing.
if ~isfield(options, 'type6Cache')
    options.type6Cache = [];
elseif ~isempty(options.type6Cache)
    validateattributes(options.type6Cache, {'numeric'}, {'real','scalar','finite','nonnegative'});
end
% Type-6 attenuation conversion: 0 = through the whole voxel, 1 = to the voxel centre, 2 = averaged over the voxel (default)
if ~isfield(options, 'type6AttenuationMode')
    options.type6AttenuationMode = 2;
end
validateattributes(options.type6AttenuationMode, {'numeric'}, {'real','scalar','integer'});
if ~ismember(options.type6AttenuationMode, [0 1 2])
    error('options.type6AttenuationMode must be 0 (whole voxel), 1 (centre) or 2 (average).');
end
% Narrow the on-the-fly type-6 CDRF by the variance that the rotation of the view adds (set to false to use the constant width)
if ~isfield(options, 'type6RotationCompensation')
    options.type6RotationCompensation = true;
end
validateattributes(options.type6RotationCompensation, {'numeric','logical'}, {'real','scalar'});
if ~isfield(options, 'useHalf') % When true, computations are performed with FP16 precision instead of FP32
    options.useHalf = 0;
end
