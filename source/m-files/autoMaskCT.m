function res = autoMaskCT(options, varargin)
%AUTOMASKCT Computes an automatic CT backprojection mask (and ray mask)
%   Derives a voxel mask (and optionally a forward-projection ray mask) from
%   the measured CT projections alone. Detector samples that see only air
%   are found by thresholding the smoothed line integrals, the air
%   indicator of the detector is backprojected with the OMEGA projector onto
%   a coarse grid and every voxel that is hit by an "air" ray in more than a
%   small fraction of the views that see it is dropped. The result is
%   conservative: a voxel is skipped only if (almost) all the rays through
%   it miss the object.
%
%   The options struct is not modified (structs are passed by value). It
%   must be a CT options struct filled in as for reconstructions_main
%   (geometry, SinM, ...), no projectorClass object is needed. The CT field
%   is not needed (the data are always treated as CT), options.largeDim is
%   accepted (the coarse calculation is done with largeDim off), and a
%   SPECT or PET field that is true is an error (use autoMaskAttenuation).
%   The function still has to be called before the options are used to
%   initialize the projector. Only a GPU implementation
%   (options.implementation = 2, 3 or 5) can be used.
%
%   Flat value: for raw data (options.usingLinearizedData is not set) the
%   line integrals are -log(SinM / flat). If options.flat is set and
%   positive it is used as it is. Otherwise flat is the maximum of SinM over
%   the carving views, sampled at every 4th row and column (a few hot
%   pixels elsewhere in the data cannot raise it). Data that are already
%   line integrals need no flat.
%
%   Examples:
%       res = autoMaskCT(options);
%       res = autoMaskCT(options, 'coarseN', 96, 'mask3D', false);
%       options.maskBP = res.maskBP;
%       options.maskFP = res.maskFP;
%       crop = cropToMask(options, res, 4);
%   Inputs:
%       options = The options struct
%   Optional name-value inputs (defaults in parentheses):
%       threshold (empty) = Line integral value above which a smoothed
%       detector sample is object, used as is (constant air semantics, no
%       estimation, no fallback checks). Empty = automatic (see airModel)
%       coarseN (128) = Number of voxels along the longest axis of the
%       coarse grid used for the mask
%       tolerance (0.02) = A coarse voxel is kept if and only if the
%       backprojected air weight is at most tolerance times the total
%       weight of the views that see it
%       detMargin (2) = Extra detector pixels added to the dilation radius
%       of the air indicator (and to the ray mask dilation)
%       smoothSize (5) = Box size (detector pixels) of the smoothing
%       voxelMargin (0) = Extra margin (full-grid voxels) around the mask
%       mask3D (empty) = Empty is automatic: a 3D mask, except when
%       options.largeDim is true, where the transaxial mask is returned
%       because OMEGA rejects a 3D backprojection mask with largeDim. false
%       gives a transaxial (Nx x Ny) mask (the ray mask is then computed
%       from that mask extruded along z, so it keeps more rays). true
%       forces the 3D mask; with largeDim it gives a warning. The resolved
%       value is in info.mask3D and in the cache signature
%       computeMaskFP (true) = Also compute the ray mask
%       maxViewsPerSubset (512) = Maximum number of projections in one
%       subset of the coarse projector
%       verbose (true) = Print a summary
%       minContrast, maxContrast (0.03, 0.03), noiseFactor (5) = The
%       threshold is the air level + min(max(noiseFactor * sigma,
%       minContrast), maxContrast), sigma is the robust (median-based)
%       noise of the air samples. By default maxContrast equals minContrast,
%       so the threshold term is 0.03 whatever the noise. Reason: on data
%       without a clean air level the measured air spread is large, the
%       noise term then raises the threshold far above the floor (0.09 on a
%       real dataset) and thin real structures are classified as air; on
%       all tested datasets with a clean air level the noise term is below
%       the floor, so the cap changes nothing there. Raising maxContrast
%       lets the noise term raise the threshold, which gives a tighter mask
%       on noisy data at the risk of cutting thin, weakly attenuating
%       structures
%       carveAngleStep (4) = Angular step (degrees) of the views used for
%       the carving (backprojection) stage. The stride is
%       floor(carveAngleStep / median angular step), at least 1. The ray
%       mask uses all views
%       viewStep (empty) = Explicit stride of the carving views. If neither
%       the angles nor viewStep are usable the stride is
%       floor(nProjections / 90)
%       airModel ('auto') = 'constant' (one air level from the histogram),
%       'surface' (per-pixel polynomial air surface plus a per-view offset,
%       for a non-uniform open beam) or 'auto' (constant first, surface if
%       and only if the constant model falls back)
%       airOrder (2) = Total polynomial order of the air surface
%       airPercentile (5) = Percentile over the views estimating the air
%       level of each (binned) detector pixel
%       maxAirVariation (0.25) = Pixels whose air estimate is within this
%       value of the lowest 1 % are the candidate air pixels
%       maxAirOffset (0.2) = Largest accepted air level
%       strongContrast (0.3) = A carving-view object sample is "strong" if
%       and only if its smoothed value (the residual for the surface model)
%       exceeds the threshold by more than strongContrast; used by the
%       strong-ray diagnostic only
%       cacheFile ('') = Name of a cache file (.mat; '.mat' is added if the
%       name has no extension). If the file exists, can be read and carries
%       the signature of the current data and options, the saved result is
%       returned (info.fromCache = true, the load time is
%       info.timings.load). Otherwise (no file, unreadable file, or another
%       signature: a warning names the differing entries) the mask is
%       computed, saved to the file and returned (info.fromCache = false).
%       The signature holds the version of the algorithm, every argument of
%       the call (except verbose and cacheFile), the volume grid, the scalar
%       geometry and data-layout options, a checksum of the geometry arrays
%       and a checksum of a strided sample of at most 2^24 elements of SinM
%       and of a user maskFP. Reconstruction settings (algorithm and prior
%       flags, iterations, regularisation and step parameters, device
%       options, x0) are not part of it, so parameter sweeps reuse the mask.
%       A single changed element of SinM outside the strided sample is not
%       detected; delete the file to force a recompute. info.signature is
%       always set
%       useGPU ('auto') = Computes the ray mask (forward projection of the
%       coarse kept volume, threshold and dilation) on the GPU: 'auto' uses
%       the GPU if it is available and the CPU otherwise, true requires it
%       (an error if it is not available), false never uses it. The GPU path
%       needs MATLAB with the Parallel Computing Toolbox, a usable GPU and
%       the CUDA build of implementation 5 (CUDA_matrixfree_multi_gpu, from
%       install_mex); the ray mask is then computed with that projector
%       (a second coarse projector with implementation 5 and gpuArray
%       data, also if options.implementation is 2 or 3), which gives the
%       same mask as the CPU path in the cases tested. The backprojection
%       stage and maskBP are not affected. If the GPU path fails (e.g.
%       out of memory) with 'auto', a warning is given and the CPU path is
%       used. useGPU = false restores the CPU path. Not part of the cache
%       signature
%   If options.maskFP is set (more than one element; nRowsD x nColsD for
%   all projections or nRowsD x nColsD x nProjections in natural projection
%   order), the zero samples are taken as excluded by the user
%   (non-irradiated rows, dead pixels, ...). They are left out of the
%   smoothing, the air estimation and the carving (they never count as air,
%   and no air evidence is taken within the dilation radius of them) and
%   the returned ray mask is multiplied by the user's mask. Any other size
%   is an error.
%   Outputs:
%       res = Struct with the fields
%           maskBP = uint8 mask, Nx x Ny x Nz (Nx x Ny if mask3D is false),
%           1 = voxel is reconstructed
%           maskFP = uint8 ray mask, nRowsD x nColsD x nProjections, 1 = ray
%           is kept (empty if computeMaskFP is false)
%           bbox = 1-based inclusive [ix0 ix1 iy0 iy1 iz0 iz1] of the mask.
%           With a transaxial mask (mask3D false) the axial range is that of
%           the 3D mask the transaxial mask was made from
%           info = Struct with threshold, airLevel, airSigma, airFraction,
%           keptFraction, keptFraction2D, mask3D (the resolved value), coarseDims, detDilation, subsets,
%           viewStep, carveViews, airModel (the model that produced the
%           mask), airRange, airCoverage, viewOffsetMin, viewOffsetCount,
%           placeholder, signature, fromCache, cacheFile, noiseLimited (true if and only if noiseFactor *
%           airSigma > maxContrast for the model that produced the mask,
%           false with an explicit threshold; a warning is given then: the
%           air level is not well defined), maskedFraction (share of samples excluded by the
%           user's mask), unexplainedRayFraction and unexplainedRayCount
%           (diagnostic of the carving views: among the samples that are
%           object before the dilation of the air indicator, the share
%           whose ray does not touch the kept volume; it is sensitive to
%           faint material and to air that the air model could not
%           flatten; empty if computeMaskFP is false),
%           unexplainedStrongFraction and unexplainedStrongCount (the same
%           for the strong object samples only, i.e. those more than
%           strongContrast above the threshold: clearly attenuated rays
%           that do not touch the kept volume; expected near 0, a large
%           value means attenuating material outside the mask or outside
%           the reconstructed volume), gpuPath ('cpu', 'gpuArray (CUDA
%           implementation 5)', or the reason why the GPU path was not used
%           or failed; 'none ...' if no ray mask is computed), fallback (empty or the reason) and
%           timings (setup, detector, airModel, backprojection,
%           forwardprojection, upsample (full-grid mask, bounding box and
%           kept fractions), total, signature, in seconds)
%
% If no usable air is found the mask is all ones and a warning is given.
% Extended FOV and multi-resolution volumes are not supported (options.useMultiResolutionVolumes is ignored, as in OMEGA,
% if options.useEFOV is false).
%
% See also cropToMask, projectorClass
%
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C) 2026 Ville-Veikko Wettenhovi
%
% This program is free software: you can redistribute it and/or modify
% it under the terms of the GNU General Public License as published by
% the Free Software Foundation, either version 3 of the License, or
% (at your option) any later version.
%
% This program is distributed in the hope that it will be useful,
% but WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the
% GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License
% along with this program. If not, see <https://www.gnu.org/licenses/>.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

t0 = tic;
P = parseAutoMaskArgs(varargin);
% Resolve mask3D before the signature is computed (the signature holds the resolved value)
largeDim = isfield(options, 'largeDim') && ~isempty(options.largeDim) && logical(options.largeDim(1));
if isempty(P.mask3D)
    P.mask3D = ~largeDim;
else
    P.mask3D = logical(P.mask3D);
    if P.mask3D && largeDim
        warning(['autoMaskCT: mask3D = true together with largeDim: OMEGA rejects a 3D backprojection mask with largeDim ' ...
            '(use a 2D (transaxial) mask, mask3D = false or empty).'])
    end
end
timings = struct('setup', 0, 'detector', 0, 'airModel', 0, 'backprojection', 0, 'forwardprojection', 0, 'upsample', 0, 'total', 0, 'signature', 0);

%% 0. Validation
if (isfield(options, 'SPECT') && ~isempty(options.SPECT) && options.SPECT(1)) || (isfield(options, 'PET') && ~isempty(options.PET) && options.PET(1))
    error('autoMaskCT is for CT data (options.SPECT or options.PET is set); use autoMaskAttenuation for PET and SPECT.')
end
% OMEGA ignores useMultiResolutionVolumes if useEFOV is off (OMEGA_error_check), so it is only an error together with useEFOV
if isfield(options, 'useEFOV') && options.useEFOV
    error('autoMaskCT does not support extended FOV and multi-resolution volumes (useEFOV).')
end
if ~any(strcmp(P.airModel, {'auto', 'constant', 'surface'}))
    error('airModel must be ''auto'', ''constant'' or ''surface''.')
end
impl = 2;
if isfield(options, 'implementation')
    impl = options.implementation;
end
if ~any(impl == [2 3 5])
    error('autoMaskCT needs a GPU implementation (options.implementation = 2, 3 or 5).')
end
if isfield(options, 'use_CPU') && options.use_CPU
    error('autoMaskCT needs a GPU implementation (options.implementation = 2, 3 or 5), use_CPU is not supported.')
end
SinM = options.SinM;
if iscell(SinM)
    error('autoMaskCT does not support dynamic (cell) measurement data.')
end
nR = double(options.nRowsD);
nC = double(options.nColsD);
nP = double(options.nProjections);
if numel(SinM) ~= nR * nC * nP
    error(['options.SinM has ' num2str(numel(SinM)) ' elements, but nRowsD * nColsD * nProjections = ' num2str(nR * nC * nP) '.'])
end
SinM = reshape(SinM, nR, nC, nP);
N = [firstValue(options.Nx, 1), firstValue(options.Ny, 1), firstValue(options.Nz, 1)];
FOVx = firstValue(options.FOVa_x, 0);
FOVy = firstValue(options.FOVa_y, 0);
FOVz = firstValue(options.axial_fov, 0);
info = struct('threshold', [], 'airLevel', [], 'airSigma', [], 'airFraction', [], 'keptFraction', [], 'keptFraction2D', [], ...
    'coarseDims', [], 'detDilation', [], 'subsets', [], 'viewStep', [], 'carveViews', [], 'airModel', [], 'airRange', [], ...
    'airCoverage', [], 'viewOffsetMin', [], 'viewOffsetCount', [], 'placeholder', [], 'maskedFraction', 0, ...
    'unexplainedRayFraction', [], 'unexplainedRayCount', [], 'unexplainedStrongFraction', [], 'unexplainedStrongCount', [], ...
    'noiseLimited', false, 'mask3D', P.mask3D, 'signature', [], 'fromCache', false, 'cacheFile', '', 'fallback', [], 'timings', timings);

% The user's ray mask: the zero samples are excluded from the analysis
valid2D = [];
valid3D = [];
if isfield(options, 'maskFP') && numel(options.maskFP) > 1
    um = options.maskFP;
    if numel(um) == nR * nC
        valid2D = reshape(um, nR, nC) ~= 0;
        info.maskedFraction = 1 - mean(valid2D(:));
    elseif numel(um) == nR * nC * nP
        valid3D = reshape(um, nR, nC, nP) ~= 0;
        info.maskedFraction = 1 - mean(valid3D(:));
    else
        error(['options.maskFP must have nRowsD x nColsD (' num2str(nR) ' x ' num2str(nC) ') or nRowsD x nColsD x nProjections (' ...
            num2str(nR) ' x ' num2str(nC) ' x ' num2str(nP) ') elements, it has ' num2str(numel(um)) '.'])
    end
end
hasMask = ~isempty(valid2D) || ~isempty(valid3D);

%% Signature of the data and options, mask cache
cacheFile = P.cacheFile;
if ~isempty(cacheFile)
    [~, ~, cext] = fileparts(cacheFile);
    if isempty(cext)
        cacheFile = [cacheFile '.mat'];
    end
end
tSig = tic;
sig = maskSignature(options, P);
timings.signature = toc(tSig);
info.signature = sig;
info.cacheFile = cacheFile;
if ~isempty(cacheFile)
    cached = cacheLoad(cacheFile, sig);
    if ~isempty(cached)
        cached.info.timings.signature = timings.signature;
        cached.info.mask3D = P.mask3D;
        res = cached;
        return
    end
end

%% Coarse grid and detector dilation radius
f = max(1, max(N) / P.coarseN);
Nc = max(8, floor(N / f + 0.5));
dc = [FOVx / Nc(1), FOVy / Nc(2), FOVz / Nc(3)];
hc = 0.5 * sqrt(sum(dc .^ 2));
SDD = optValue(options, 'sourceToDetector', 0);
SOD = optValue(options, 'sourceToCRot', 0);
if SDD > 0 && SOD > 0
    Rf = 0.5 * sqrt(FOVx ^ 2 + FOVy ^ 2) + sqrt(optValue(options, 'oOffsetX', 0) ^ 2 + optValue(options, 'oOffsetY', 0) ^ 2);
    M = SDD / max(SOD - Rf, 0.25 * SOD);
else
    M = 1;
end
pitchDefault = optValue(options, 'dPitch', 0);
dPX = optValue(options, 'dPitchX', 0);
dPY = optValue(options, 'dPitchY', 0);
if dPX <= 0
    dPX = pitchDefault;
end
if dPY <= 0
    dPY = pitchDefault;
end
if dPX <= 0 || dPY <= 0
    error('autoMaskCT needs the detector pixel size (dPitchX/dPitchY or dPitch).')
end
rx = min(nR, ceil(hc * M / dPX) + 1 + P.detMargin);
ry = min(nC, ceil(hc * M / dPY) + 1 + P.detMargin);
info.coarseDims = Nc;
info.detDilation = [rx ry];

%% Subsets of the coarse projector, view subsampling of the carving stage
stride = carveStride(options, nP, P.viewStep, P.carveAngleStep);
m = max(1, ceil(nP / (stride * P.maxViewsPerSubset)));
nSub = stride * m;
info.subsets = nSub;
info.viewStep = stride;

%% Private copy of the options and projectorClass object (structs are values, the caller's struct is not changed)
tS = tic;
w = coarseOptions(options, Nc, nSub, impl);
% projectorClass does not use SinM except to decide between sinogram and list-mode data: an empty (or missing) SinM
% together with custom coordinates (numel(x) >= 6) is taken as list-mode data and the operators then fail. A scalar
% uint8 placeholder works and uses no memory.
w.SinM = zeros(1, 1, 'uint8');
info.placeholder = 'uint8 scalar';
A = projectorClass(w);
% Subset order of subset_type 8 (index_maker.m): subset k holds the projections k : nSub : nProjections, A.index stores
% them one subset after another (1-based) and A.nMeas = [0; cumsum(projections per subset)]. The constructor does not
% touch SinM, so the air indicator is ordered here and each backprojection gets exactly the views of its subset.
if nSub > 1
    idx = double(A.index(:));
else
    idx = (1:nP)';
end
nPs = double(diff(double(A.nMeas(:))));
if numel(idx) ~= nP || ~isequal(sort(idx), (1:nP)')
    error('autoMaskCT: unexpected subset index (not a permutation of the projections).')
end
if sum(nPs) ~= nP || numel(nPs) ~= nSub
    error('autoMaskCT: unexpected subset sizes.')
end
offs = [0; cumsum(nPs)];
carveSubsets = 1 : stride : nSub;
cv = [];
for s = carveSubsets
    cv = [cv; idx(offs(s) + 1 : offs(s + 1))]; 
end
K = numel(cv);
info.carveViews = K;
timings.setup = timings.setup + toc(tS);

%% 1.-2. Line integrals and smoothing of the carving views (chunked)
tD = tic;
raw = ~(isfield(options, 'usingLinearizedData') && options.usingLinearizedData);
flatv = 1;
if raw
    flv = 0;
    if isfield(options, 'flat') && ~isempty(options.flat)
        flv = double(options.flat(1));
    end
    if flv > 0
        flatv = flv;
    else
        % no options.flat: the maximum of the carving views at every 4th row and column (the maximum of all the data is raised by
        % a single hot pixel, which made the air level implausible and the mask fall back to all ones)
        fs = SinM(1 : 4 : end, 1 : 4 : end, cv);
        flatv = double(max(fs(:)));
        clear fs
    end
    if ~isfinite(flatv) || flatv <= 0
        flatv = 1;
    end
end
sx = max(1, min(P.smoothSize, nR));
sy = max(1, min(P.smoothSize, nC));
chunk = max(1, floor(16e6 / (nR * nC)));
ps = zeros(nR, nC, K, 'single');
tiny = single(1e-30);
for c0 = 1 : chunk : K
    c1 = min(K, c0 + chunk - 1);
    pc = single(SinM(:, :, cv(c0:c1)));
    if raw
        pc = -log(max(pc, tiny) ./ single(flatv));
    end
    pc(~isfinite(pc)) = 50;
    pc = max(pc, single(-0.5));
    if hasMask
        if ~isempty(valid2D)
            vc = repmat(valid2D, [1 1 c1 - c0 + 1]);
        else
            vc = valid3D(:, :, cv(c0:c1));
        end
        pc(~vc) = 0;
        num = boxFilterConv(pc, sx, sy);
        den = boxFilterConv(single(vc), sx, sy);
        sm = num ./ den;
        sm(den <= 0) = NaN;
        sm(~vc) = NaN;
        ps(:, :, c0:c1) = sm;
    else
        ps(:, :, c0:c1) = boxFilterConv(pc, sx, sy);
    end
end
clear pc
if hasMask
    known = isfinite(ps);
end
timings.detector = timings.detector + toc(tD);

%% 3. Air model and threshold
tA = tic;
tau = [];
reason = [];
if ~isempty(P.threshold)
    tau = P.threshold;
    info.airModel = 'constant';
else
    if any(strcmp(P.airModel, {'auto', 'constant'}))
        [tau, a0, sigma, reason] = constantAir(ps, P.minContrast, P.maxContrast, P.noiseFactor);
        if ~isempty(tau)
            info.airModel = 'constant';
            info.airLevel = a0;
            info.airSigma = sigma;
        end
    end
    if isempty(tau) && any(strcmp(P.airModel, {'auto', 'surface'}))
        [tau, ps, stats, reason] = surfaceAir(ps, P.airOrder, P.airPercentile, P.maxAirVariation, P.maxAirOffset, P.minContrast, P.maxContrast, P.noiseFactor);
        if ~isempty(tau) || ~strcmp(P.airModel, 'constant')
            info.airModel = 'surface';
        else
            info.airModel = 'constant';
        end
        if isfield(stats, 'airRange'), info.airRange = stats.airRange; end
        if isfield(stats, 'airCoverage'), info.airCoverage = stats.airCoverage; end
        if isfield(stats, 'viewOffsetMin'), info.viewOffsetMin = stats.viewOffsetMin; end
        if isfield(stats, 'viewOffsetCount'), info.viewOffsetCount = stats.viewOffsetCount; end
        if ~isempty(tau)
            info.airLevel = stats.airLevel;
            info.airSigma = stats.airSigma;
        end
    end
end
timings.airModel = timings.airModel + toc(tA);
if isempty(tau)
    timings.total = toc(t0);
    info.timings = timings;
    res = cacheStore(fallbackResult(reason, nR, nC, nP, N, P.mask3D, P.computeMaskFP, info, valid2D, valid3D), cacheFile);
    return
end
info.threshold = tau;
if isempty(P.threshold) && ~isempty(info.airSigma) && P.noiseFactor * info.airSigma > P.maxContrast
    info.noiseLimited = true;
    warning(['autoMaskCT: the air level is not well defined (large spread: little clean air, drift between projections, ' ...
        'scatter, or high noise; info.airSigma = ' num2str(info.airSigma, '%.4f') '). The mask may be loose and thin structures may still be cut.'])
end

%% 4. Detector-domain air indicator (written over ps, chunk by chunk)
tD = tic;
airCount = 0;
objAll = [];
if P.computeMaskFP
    objAll = zeros(nR, nC, K, 'uint8'); % undilated object samples (diagnostic)
end
for c0 = 1 : chunk : K
    c1 = min(K, c0 + chunk - 1);
    if hasMask
        kc = known(:, :, c0:c1);
        objb = (ps(:, :, c0:c1) > single(tau)) & kc;
        if P.computeMaskFP
            % 1 = object, 2 = strong object (more than strongContrast above the threshold)
            objAll(:, :, c0:c1) = uint8(objb) + uint8((ps(:, :, c0:c1) > single(tau + P.strongContrast)) & kc);
        end
        % Unknown samples count as object in the dilation: no air evidence within the radius of excluded data
        dil = dilateBox(dilateBox(uint8(objb | ~kc), 2 * rx + 1, 1), 2 * ry + 1, 2);
        airb = (dil == 0) & kc;
        airCount = airCount + nnz(airb);
        ps(:, :, c0:c1) = single(airb);
    else
        obj = uint8(ps(:, :, c0:c1) > single(tau));
        if P.computeMaskFP
            objAll(:, :, c0:c1) = obj + uint8(ps(:, :, c0:c1) > single(tau + P.strongContrast));
        end
        dil = dilateBox(dilateBox(obj, 2 * rx + 1, 1), 2 * ry + 1, 2);
        airCount = airCount + (numel(dil) - nnz(dil));
        ps(:, :, c0:c1) = single(1) - single(dil);
    end
end
if hasMask
    info.airFraction = airCount / nnz(known);
else
    info.airFraction = airCount / (nR * nC * K);
end
air = ps;
clear ps
timings.detector = timings.detector + toc(tD);
if P.verbose
    fprintf('autoMaskCT: model %s threshold %.4f, air fraction %.3f, detector dilation (%d, %d), coarse grid %s, stride %d (%d of %d views)\n', ...
        info.airModel, tau, info.airFraction, rx, ry, mat2str(Nc), stride, K, nP);
end

%% 5. Coarse backprojection of the carving subsets with the OMEGA projector
useGpuArray = impl == 5 && isfield(options, 'use_CUDA') && options.use_CUDA && exist('gpuArray', 'file') ~= 0;
tB = tic;
Asum = zeros(Nc);
Vsum = zeros(Nc);
pos = 0;
for s = carveSubsets
    ns = nPs(s);
    ys = single(reshape(air(:, :, pos + 1 : pos + ns), [], 1));
    Asum = Asum + reshape(double(gatherOp(backwardProject(A, toDevice(ys, useGpuArray), s))), Nc);
    % The weight of a voxel is the number of known samples that see it (all samples without a user mask)
    if hasMask
        wv = single(reshape(known(:, :, pos + 1 : pos + ns), [], 1));
    else
        wv = ones(nR * nC * ns, 1, 'single');
    end
    pos = pos + ns;
    Vsum = Vsum + reshape(double(gatherOp(backwardProject(A, toDevice(wv, useGpuArray), s))), Nc);
end
timings.backprojection = toc(tB);
clear air
keepC = (Vsum > 1e-6 * max(Vsum(:))) & (Asum <= P.tolerance * Vsum);
if P.voxelMargin > 0
    for it = 1 : ceil(P.voxelMargin / f)
        keepC = dilateBox(dilateBox(dilateBox(uint8(keepC), 3, 1), 3, 2), 3, 3) > 0;
    end
end
if P.mask3D
    keepForFP = keepC;
else
    keepForFP = repmat(any(keepC, 3), [1 1 Nc(3)]);
end

%% 7. Ray mask over all subsets (forward projection of the kept coarse volume)
maskFP = [];
info.gpuPath = 'none (computeMaskFP is false)';
if P.computeMaskFP
    tF = tic;
    % GPU path: CUDA implementation 5 with gpuArray input returns the projections on the device, where the threshold and the
    % dilation are done; only the uint8 result is gathered
    gpuFP = false;
    info.gpuPath = 'cpu';
    if islogical(P.useGPU) || isnumeric(P.useGPU)
        useReq = logical(P.useGPU(1));
    elseif ischar(P.useGPU) && strcmpi(P.useGPU, 'auto')
        useReq = [];
    else
        error('autoMaskCT: useGPU must be ''auto'', true or false.')
    end
    if isempty(useReq) || useReq
        [gpuOk, gpuWhy] = gpuRayMaskValid();
        if gpuOk
            gpuFP = true;
        elseif isempty(useReq)
            info.gpuPath = ['cpu (' gpuWhy ')'];
        else
            error(['autoMaskCT: useGPU = true, but the GPU path is not available: ' gpuWhy])
        end
    end
    % The call of a projector operator has a large fixed cost: the ray mask uses fewer, larger subsets (its own
    % projectorClass object) unless the numbers of subsets are equal
    vps = max(P.maxViewsPerSubset, floor(2.5e8 / (nR * nC)));
    if gpuFP
        % device memory: the projections (single), the mask and the dilation temporaries of a subset (about 10 bytes per sample)
        gd = gpuDevice;
        vps = min(vps, max(1, floor(0.6 * gd.AvailableMemory / (nR * nC * 10))));
    end
    nSub2 = ceil(nP / vps);
    implFP = impl;
    if gpuFP
        implFP = 5;
    end
    if nSub2 == nSub && implFP == impl
        A2 = A;
        idx2 = idx;
        nPs2 = nPs;
    else
        [A2, idx2, nPs2] = rayMaskProjector(options, Nc, nSub2, implFP, nP);
    end
    offs2 = [0; cumsum(nPs2)];
    r = 1 + P.detMargin;
    fp = zeros(nR, nC, nP, 'uint8');
    runMax = 0;
    if gpuFP
        try
            xin = gpuArray(single(keepForFP(:)));
            for s = 1 : nSub2
                ids = idx2(offs2(s) + 1 : offs2(s + 1));
                ns = nPs2(s);
                ls = forwardProject(A2, xin, s);
                if ~isa(ls, 'gpuArray')
                    error('the forward projection did not return a gpuArray')
                end
                runMax = max(runMax, double(gather(max(ls(:)))));
                b = uint8(reshape(ls, nR, nC, ns) > single(1e-6 * runMax));
                clear ls
                b = movmax(movmax(b, 2 * r + 1, 1), 2 * r + 1, 2);
                fp(:, :, ids) = gather(b);
                clear b
            end
            clear xin
            info.gpuPath = 'gpuArray (CUDA implementation 5)';
        catch gpuErr
            if ~isempty(useReq) && useReq
                rethrow(gpuErr)
            end
            warning(['autoMaskCT: the GPU ray mask failed (' gpuErr.message '); using the CPU path.'])
            gpuFP = false;
            info.gpuPath = ['cpu (GPU path failed: ' gpuErr.message ')'];
            runMax = 0;
            % the CPU path needs the host projector
            nSub2 = ceil(nP / max(P.maxViewsPerSubset, floor(2.5e8 / (nR * nC))));
            [A2, idx2, nPs2] = rayMaskProjector(options, Nc, nSub2, impl, nP);
            offs2 = [0; cumsum(nPs2)];
        end
    end
    if ~gpuFP
        xin = toDevice(single(keepForFP(:)), useGpuArray);
        for s = 1 : nSub2
            ids = idx2(offs2(s) + 1 : offs2(s + 1));
            ns = nPs2(s);
            ls = single(gatherOp(forwardProject(A2, xin, s)));
            runMax = max(runMax, double(max(ls(:))));
            b = uint8(reshape(ls, nR, nC, ns) > single(1e-6 * runMax));
            fp(:, :, ids) = dilateBox(dilateBox(b, 2 * r + 1, 1), 2 * r + 1, 2);
        end
    end
    % Diagnostic: object samples (before the dilation) of the carving views whose ray does not touch the kept volume
    nObj = nnz(objAll);
    fpcv = fp(:, :, cv);
    nUnexpl = nnz((objAll ~= 0) & (fpcv == 0));
    info.unexplainedRayCount = nUnexpl;
    if nObj > 0
        info.unexplainedRayFraction = nUnexpl / nObj;
    else
        info.unexplainedRayFraction = 0;
    end
    nStrong = nnz(objAll == 2);
    nStrongUnexpl = nnz((objAll == 2) & (fpcv == 0));
    info.unexplainedStrongCount = nStrongUnexpl;
    if nStrong > 0
        info.unexplainedStrongFraction = nStrongUnexpl / nStrong;
    else
        info.unexplainedStrongFraction = 0;
    end
    clear fpcv
    clear objAll
    if ~isempty(valid2D)
        fp = fp .* uint8(valid2D);
    elseif ~isempty(valid3D)
        fp = fp .* uint8(valid3D);
    end
    maskFP = fp;
    timings.forwardprojection = toc(tF);
end
clear A A2

%% 6. Full-grid mask by nearest-neighbour upsampling
% Computed on the coarse grid: every full-grid index maps to one coarse index (ii), so the 2D union, the bounding box and the
% kept fractions follow from the coarse mask and the number of full-grid voxels per coarse voxel (exact integer counts in
% double). The full 3D grid is only built if the 3D mask is returned, directly as uint8.
tU = tic;
ii = cell(1, 3);
hit = cell(1, 3);
pos = cell(1, 3);
cnt = cell(1, 3);
for k = 1 : 3
    q = floor(((0 : N(k) - 1)' + 0.5) * Nc(k) / N(k));
    ii{k} = min(max(q, 0), Nc(k) - 1) + 1;
    [hit{k}, ~, pos{k}] = unique(ii{k});                       % coarse indices that the full grid uses, full-grid index -> position in hit
    pos{k} = pos{k}(:);
    c = accumarray(ii{k}, 1, [Nc(k) 1]);
    cnt{k} = double(c(hit{k}));                                % full-grid voxels per coarse voxel
end
kc = keepC(hit{1}, hit{2}, hit{3});
kc2 = any(kc, 3);
anyKept = any(kc(:));
mask2D = kc2(pos{1}, pos{2});
if P.mask3D
    mask = uint8(kc);
    mask = mask(pos{1}, :, :);
    mask = mask(:, pos{2}, :);
    mask = mask(:, :, pos{3});
else
    mask = mask2D;
end

%% 8. Bounding box and info
if P.mask3D
    vx = any(any(kc, 2), 3);
    vy = any(any(kc, 1), 3);
    vz = any(any(kc, 1), 2);
    bbox = [boxRange(vx(pos{1}), []), boxRange(vy(pos{2}), []), boxRange(vz(pos{3}), [])];
else
    vx = any(kc2, 2);
    vy = any(kc2, 1);
    % the axial range is that of the 3D mask the transaxial mask was made from (cropToMask can crop axially)
    vz = any(any(kc, 1), 2);
    bbox = [boxRange(vx(pos{1}), []), boxRange(vy(pos{2}), []), boxRange(vz(pos{3}), [])];
end
if ~anyKept
    warning('autoMaskCT: the mask is empty (no voxel kept).')
end
w12 = cnt{1} * cnt{2}';
n2 = sum(sum(double(kc2) .* w12));
if P.mask3D
    n3 = sum(reshape(double(kc), [], size(kc, 3)) * cnt{3} .* w12(:));
else
    n3 = n2 * N(3);
end
info.keptFraction = n3 / (N(1) * N(2) * N(3));
info.keptFraction2D = n2 / (N(1) * N(2));
timings.upsample = toc(tU);
timings.total = toc(t0);
info.timings = timings;
if P.verbose
    fprintf('autoMaskCT: kept fraction %.4f (3D), %.4f (2D), total %.2f s\n', info.keptFraction, info.keptFraction2D, timings.total);
end
res = cacheStore(struct('maskBP', uint8(mask), 'maskFP', maskFP, 'bbox', bbox, 'info', info), cacheFile);
end


%% ------------------------------------------------------------------------
function P = parseAutoMaskArgs(args)
% Name-value inputs with the defaults of the Python function
P = struct('threshold', [], 'coarseN', 128, 'tolerance', 0.02, 'detMargin', 2, 'smoothSize', 5, 'voxelMargin', 0, ...
    'mask3D', [], 'computeMaskFP', true, 'maxViewsPerSubset', 512, 'verbose', true, 'minContrast', 0.03, ...
    'maxContrast', 0.03, 'carveAngleStep', 4, 'viewStep', [], 'airModel', 'auto', 'airOrder', 2, 'airPercentile', 5, ...
    'maxAirVariation', 0.25, 'maxAirOffset', 0.2, 'strongContrast', 0.3, 'noiseFactor', 5, 'cacheFile', '', 'useGPU', 'auto');
if mod(numel(args), 2) ~= 0
    error('autoMaskCT: the optional inputs must be name-value pairs.')
end
names = fieldnames(P);
for kk = 1 : 2 : numel(args)
    name = args{kk};
    ind = find(strcmpi(name, names));
    if isempty(ind)
        error(['autoMaskCT: unknown parameter ''' num2str(name) '''.'])
    end
    P.(names{ind}) = args{kk + 1};
end
if ~isempty(P.mask3D)
    P.mask3D = logical(P.mask3D);
end
P.computeMaskFP = logical(P.computeMaskFP);
P.verbose = logical(P.verbose);
if isempty(P.cacheFile)
    P.cacheFile = '';
end
end


function v = firstValue(x, default)
% First element of a scalar/array option as double
if isempty(x)
    v = default;
else
    v = double(x(1));
end
end


function v = optValue(options, name, default)
if isfield(options, name)
    v = firstValue(options.(name), default);
else
    v = default;
end
end


function stride = carveStride(options, nP, viewStep, carveAngleStep)
% Stride of the view subsampling of the carving stage (every stride-th projection is used)
if ~isempty(viewStep)
    s = floor(viewStep);
else
    s = [];
    if isfield(options, 'angles') && numel(options.angles) == nP && nP > 1
        ang = double(options.angles(:));
        % The angle unit rule of projectorClass.m (CT branch): degrees if max(abs(angles)) > 6 * pi and not helical
        helical = isfield(options, 'useHelical') && options.useHelical;
        if all(isfinite(ang))
            if max(abs(ang)) > 6 * pi && ~helical
                ang = ang * (pi / 180);
            end
            delta = median(abs(diff(ang)));
            if isfinite(delta) && delta > 0
                s = floor(carveAngleStep * (pi / 180) / delta + 1e-6);
            end
        end
    end
    if isempty(s)
        s = floor(nP / 90);
    end
end
stride = max(1, min(s, nP));
end


function w = coarseOptions(options, Nc, nSub, impl)
% Copy of the options for the coarse projector: coarse grid, projector type 4, subset type 8, everything that could
% change the plain projections is turned off
w = options;
w.Nx = Nc(1);
w.Ny = Nc(2);
w.Nz = Nc(3);
w.projector_type = 4;
w.subsets = nSub;
w.subset_type = 8;
w.CT = true;
w.implementation = impl;
w.verbose = 0;
w.listmode = 0;
w.Niter = 1;
w.usingLinearizedData = true; % the placeholder data must not be linearized
dL = 0;
if isfield(options, 'dL') && ~isempty(options.dL)
    dL = double(options.dL(1));
end
if dL > 0
    w.dL = min(dL, 0.5);
else
    w.dL = 0.5;
end
names = [recNames(6); recNames(2); recNames(1)];
extra = {'FDK', 'MAP', 'offsetCorrection', 'use_psf', 'deblurring', 'useMaskFP', 'useMaskBP', 'usePriorMask', ...
    'normalization_correction', 'attenuation_correction', 'randoms_correction', 'scatter_correction', ...
    'compute_sensitivity_image', 'precondTypeFilter', 'useEFOV', 'useMultiResolutionVolumes', 'largeDim', 'computePETScatter', 'useDSS'};
names = [names(:); extra(:)];
for kk = 1 : numel(names)
    if isfield(w, names{kk})
        % Numeric and logical (e.g. use_psf = true) scalar flags are switched off
        if (isnumeric(w.(names{kk})) || islogical(w.(names{kk}))) && numel(w.(names{kk})) == 1
            w.(names{kk}) = false;
        end
    end
end
if isfield(w, 'OSL_COSEM')
    w.OSL_COSEM = 0;
end
% nChunks > 1 without largeDim divides the forward projection of projector types 1, 4 and 5 into z-slabs: not wanted on the copy
w.nChunks = 1;
if impl == 3
    % The error check of implementation 3 requires that the OSEM algorithm has been selected; it does not alter the projections
    w.OSEM = true;
end
if isfield(w, 'precondTypeMeas')
    w.precondTypeMeas = false(size(w.precondTypeMeas));
end
if isfield(w, 'precondTypeImage')
    w.precondTypeImage = false(size(w.precondTypeImage));
end
if isfield(w, 'maskBP')
    w.maskBP = uint8([]);
end
if isfield(w, 'maskFP')
    w.maskFP = uint8([]);
end
if isfield(w, 'x0')
    w = rmfield(w, 'x0');
end
w.save_iter = false;
if isfield(w, 'saveNIter')
    w = rmfield(w, 'saveNIter');
end
end


function x = toDevice(x, useGpuArray)
if useGpuArray
    x = gpuArray(x);
end
end


function x = gatherOp(x)
if isa(x, 'gpuArray')
    x = gather(x);
end
end


function res = fallbackResult(reason, nR, nC, nP, N, mask3D, computeMaskFP, info, valid2D, valid3D)
warning(['autoMaskCT: ' reason '; returning an all-ones mask.'])
if mask3D
    maskBP = ones(N(1), N(2), N(3), 'uint8');
else
    maskBP = ones(N(1), N(2), 'uint8');
end
maskFP = [];
if computeMaskFP
    maskFP = ones(nR, nC, nP, 'uint8');
    if ~isempty(valid2D)
        maskFP = maskFP .* uint8(valid2D);
    elseif ~isempty(valid3D)
        maskFP = maskFP .* uint8(valid3D);
    end
end
info.fallback = reason;
info.keptFraction = 1;
info.keptFraction2D = 1;
res = struct('maskBP', maskBP, 'maskFP', maskFP, 'bbox', [1 N(1) 1 N(2) 1 N(3)], 'info', info);
end


function r = boxRange(m, dims)
% 1-based inclusive range of the nonzero part of m along the remaining dimension (0 0 if empty)
v = m;
for d = dims
    v = any(v, d);
end
nz = find(v(:));
if isempty(nz)
    r = [0 0];
else
    r = [nz(1) nz(end)];
end
end


function [tau, a0, sigma, reason] = constantAir(ps, minContrast, maxContrast, noiseFactor)
% Constant air level from the histogram of the smoothed line integrals
tau = [];
a0 = [];
sigma = [];
reason = [];
stride = max(1, ceil(numel(ps) / 4e6));
v = double(ps(1 : stride : end));
v = v(:);
v = v(isfinite(v));
if isempty(v) || nnz(v < 0.2) < 0.01 * numel(v)
    reason = 'no air detected';
    return
end
lo = max(min(v), -0.5);
hi = 0.2;
hk = histNumpy(v, lo, hi, 512);
[~, k] = max(hk);
step = (hi - lo) / 512;
e1 = lo + (k - 1) * step;
e2 = lo + k * step;
if k == 512
    e2 = hi;
end
a0c = 0.5 * (e1 + e2);
if nnz(abs(v - a0c) <= 0.05) < 0.01 * numel(v)
    reason = 'no air detected';
    return
end
if abs(a0c) > 0.1
    reason = 'air level implausible (check the flat value)';
    return
end
sel = v(v >= a0c - 0.2 & v < a0c);
if isempty(sel)
    sigma = 0;
else
    sigma = median(a0c - sel) / 0.6745;
end
tau = a0c + min(max(noiseFactor * sigma, minContrast), maxContrast);
a0 = a0c;
end


function counts = histNumpy(v, lo, hi, nb)
% Histogram with the semantics of numpy.histogram(v, bins = nb, range = (lo, hi)): equal-width bins, the last bin is
% closed on the right, values outside the range are ignored
v = v(v >= lo & v <= hi);
edges = lo + (0 : nb)' * ((hi - lo) / nb);
edges(end) = hi;
if hi > lo
    ind = floor((v - lo) * (nb / (hi - lo)));
else
    ind = zeros(size(v));
end
ind = min(max(ind, 0), nb - 1);
dec = v < edges(ind + 1);
ind(dec) = ind(dec) - 1;
ind = max(ind, 0);
inc = (v >= edges(ind + 2)) & (ind ~= nb - 1);
ind(inc) = ind(inc) + 1;
counts = accumarray(ind + 1, 1, [nb 1]);
end


function [tau, ps, stats, reason] = surfaceAir(ps, airOrder, airPercentile, maxAirVariation, maxAirOffset, minContrast, maxContrast, noiseFactor)
% Per-pixel air surface (low-order polynomial over the detector) plus a per-view offset, estimated from the smoothed
% line integrals ps (nR x nC x K) of the carving views. On success ps is returned changed so that the air level is 0;
% otherwise tau is empty and ps is returned unchanged.
tau = [];
stats = struct();
reason = [];
[nR, nC, K] = size(ps);
% a. block mean over the detector (each side at most about 256)
fr = max(1, ceil(nR / 256));
fc = max(1, ceil(nC / 256));
nRb = floor(nR / fr);
nCb = floor(nC / fc);
pb = zeros(nRb, nCb, K, 'single');
ch = max(1, floor(8e6 / max(1, nR * nC)));
for k0 = 1 : ch : K
    k1 = min(K, k0 + ch - 1);
    blk = double(ps(1 : nRb * fr, 1 : nCb * fc, k0 : k1));
    fin = isfinite(blk);
    if all(fin(:))
        blk = reshape(blk, fr, nRb, fc, nCb, k1 - k0 + 1);
        blk = sum(sum(blk, 1), 3) / (fr * fc);
    else
        % Samples excluded by the user's mask are NaN: block mean over the finite samples, NaN if there are none
        blk(~fin) = 0;
        s1 = sum(sum(reshape(blk, fr, nRb, fc, nCb, k1 - k0 + 1), 1), 3);
        cnt = sum(sum(reshape(double(fin), fr, nRb, fc, nCb, k1 - k0 + 1), 1), 3);
        blk = s1 ./ max(cnt, 1);
        blk(cnt == 0) = NaN;
    end
    pb(:, :, k0 : k1) = single(reshape(blk, nRb, nCb, k1 - k0 + 1));
end
ub = 2 * ((0 : nRb - 1)' * fr + fr / 2) / nR - 1;
vb = 2 * ((0 : nCb - 1)' * fc + fc / 2) / nC - 1;
% b. low percentile over the views
q = double(percentile3(pb, airPercentile));
clear pb
% c. candidate air pixels
fin = isfinite(q);
if ~any(fin(:))
    reason = 'no air detected';
    return
end
qLo = percentileVec(q(fin), 1);
if qLo > maxAirOffset
    reason = 'no air detected';
    return
end
C = fin & (q <= qLo + maxAirVariation);
if mean(C(:)) < 0.02
    reason = 'no air detected';
    return
end
% d. asymmetric least-squares polynomial fit
ex = monomials(airOrder, nRb >= 4, nCb >= 4);
[Ub, Vb] = ndgrid(ub, vb);
uC = Ub(C);
vC = Vb(C);
yC = q(C);
X = zeros(numel(yC), size(ex, 1));
for kk = 1 : size(ex, 1)
    X(:, kk) = uC .^ ex(kk, 1) .* vC .^ ex(kk, 2);
end
wt = ones(numel(yC), 1);
sw = sqrt(wt);
coef = (X .* sw) \ (yC .* sw);
for it = 0 : 19
    fitC = X * coef;
    wn = 0.05 * ones(numel(yC), 1);
    wn(yC < fitC) = 0.95;
    if it > 0 && isequal(wn, wt)
        break
    end
    wt = wn;
    sw = sqrt(wt);
    coef = (X .* sw) \ (yC .* sw);
end
fitC = X * coef;
% e. full-resolution surface, clamped to the range of the fit over C
u = 2 * ((0 : nR - 1)' + 0.5) / nR - 1;
v = 2 * ((0 : nC - 1)' + 0.5) / nC - 1;
a = zeros(nR, nC);
for kk = 1 : size(ex, 1)
    a = a + coef(kk) * (u .^ ex(kk, 1)) * (v .^ ex(kk, 2))';
end
fmin = min(fitC);
fmax = max(fitC);
a = min(max(a, fmin), fmax);
% f. guards
med = median(fitC);
stats.airLevel = med;
stats.airRange = [fmin fmax];
if abs(med) > maxAirOffset
    reason = 'air level implausible (check the flat value)';
    return
end
cov = mean(abs(yC - fitC) <= 0.03);
stats.airCoverage = cov;
if cov < 0.5
    reason = 'air level not uniform enough';
    return
end
% g.-i. per-view offsets (only negative ones are applied), subtraction, noise of the residuals
Cfull = false(nR, nC);
Cfull(1 : nRb * fr, 1 : nCb * fc) = kron(C, true(fr, fc));
Cflat = find(Cfull(:));
aF = single(a);
aC = aF(Cflat);
nMin = 0.01 * nR * nC;
ck = zeros(K, 1);
st = max(1, ceil(numel(Cflat) * K / 4e6));
resid = cell(K, 1);
for k = 1 : K
    pv = ps(:, :, k);
    d = pv(Cflat) - aC;
    d = d(d <= 0.1);
    if numel(d) >= nMin
        ck(k) = min(0, double(median(d)));
    end
    pv = pv - (aF + single(ck(k)));
    ps(:, :, k) = pv;
    sub = Cflat(mod(k - 1, st) + 1 : st : end);
    resid{k} = pv(sub);
end
r = double(vertcat(resid{:}));
sel = r(r >= -0.2 & r < 0);
if isempty(sel)
    sigma = 0;
else
    sigma = median(-sel) / 0.6745;
end
tau = min(max(noiseFactor * sigma, minContrast), maxContrast);
stats.airSigma = sigma;
stats.viewOffsetMin = min(ck);
stats.viewOffsetCount = nnz(ck < -0.01);
end


function ex = monomials(order, useU, useV)
% Exponents (i, j) of the monomials u^i v^j with i + j <= order
ex = zeros(0, 2);
for i = 0 : order
    if i > 0 && ~useU
        continue
    end
    for j = 0 : order - i
        if j > 0 && ~useV
            continue
        end
        ex(end + 1, :) = [i j];
    end
end
end


function q = percentile3(a, p)
% Percentile along the third dimension with numpy's default (linear) interpolation
K = size(a, 3);
if any(isnan(a(:)))
    % Samples excluded by the user's mask are NaN: percentile over the finite values of each pixel (NaN if there are none)
    s = double(sort(a, 3)); % NaN sorts last
    cnt = sum(isfinite(a), 3);
    pos = (cnt - 1) * (p / 100);
    lo = floor(pos);
    t = pos - lo;
    loi = max(lo, 0);
    hii = min(loi + 1, max(cnt - 1, 0));
    npix = size(a, 1) * size(a, 2);
    s2 = reshape(s, npix, K);
    rows = (1 : npix)';
    A1 = reshape(s2(rows + loi(:) * npix), size(cnt));
    B1 = reshape(s2(rows + hii(:) * npix), size(cnt));
    d = B1 - A1;
    q = A1 + d .* t;
    hiT = t >= 0.5;
    q(hiT) = B1(hiT) - d(hiT) .* (1 - t(hiT));
    q(cnt == 0) = NaN;
    return
end
s = sort(a, 3);
pos = (K - 1) * (p / 100);
lo = floor(pos);
t = pos - lo;
hi = min(lo + 1, K - 1);
A1 = s(:, :, lo + 1);
B1 = s(:, :, hi + 1);
diffba = B1 - A1;
if t >= 0.5
    q = B1 - diffba * (1 - t);
else
    q = A1 + diffba * t;
end
end


function q = percentileVec(v, p)
% Percentile of a vector with numpy's default (linear) interpolation
v = sort(v(:));
K = numel(v);
pos = (K - 1) * (p / 100);
lo = floor(pos);
t = pos - lo;
hi = min(lo + 1, K - 1);
a1 = v(lo + 1);
b1 = v(hi + 1);
if t >= 0.5
    q = b1 - (b1 - a1) * (1 - t);
else
    q = a1 + (b1 - a1) * t;
end
end


function out = boxSum1(a, sz, dim, mode)
% Running sum of sz consecutive samples along dimension dim. The window of output i covers inputs i - floor(sz / 2) to
% i - floor(sz / 2) + sz - 1 (the window of scipy.ndimage.uniform_filter1d). mode: 'nearest' replicates the edge samples,
% 'zero' pads with zeros. The array is not permuted (the cumulative sum runs along dim), which is much faster for large arrays
n = size(a, dim);
lo = floor(sz / 2);
hi = sz - 1 - lo;
nd = max(ndims(a), 3);
ix = repmat({':'}, 1, nd);
if strcmp(mode, 'nearest')
    ix{dim} = [ones(1, lo), 1 : n, n * ones(1, hi)];
    b = a(ix{:});
else
    zs = size(a);
    zs(dim) = lo;
    zl = zeros(zs, class(a));
    zs(dim) = hi;
    zh = zeros(zs, class(a));
    b = cat(dim, zl, a, zh);
end
c = cumsum(b, dim);
ixh = repmat({':'}, 1, nd);
ixh{dim} = sz : sz + n - 1;
upper = c(ixh{:});
if n > 1
    ixl = repmat({':'}, 1, nd);
    ixl{dim} = 1 : n - 1;
    zs = size(a);
    zs(dim) = 1;
    out = upper - cat(dim, zeros(zs, class(a)), c(ixl{:}));
else
    out = upper;
end
end


function out = dilateBox(a, sz, dim)
% Binary dilation with a box of sz samples (odd) along dimension dim (zero outside the array, like
% scipy.ndimage.maximum_filter for 0/1 data); a holds 0/1 values; returns uint8. In MATLAB a moving maximum of the uint8 data
% gives exactly the same result as the running-sum version (the endpoints of movmax use the samples inside the array, which
% equals zero padding for non-negative data) and is much faster; Octave and older releases use the running sum
if exist('OCTAVE_VERSION', 'builtin') == 0 && exist('movmax') > 0 
    if ~isa(a, 'uint8')
        a = uint8(a ~= 0);
    end
    out = movmax(a, sz, dim);
else
    out = dilateBoxSum(a, sz, dim);
end
end


function out = dilateBoxSum(a, sz, dim)
% Binary dilation with a running sum (zero outside the array); returns uint8
t = boxSum1(double(a ~= 0), sz, dim, 'zero');
out = uint8(t > 0);
end


%% ------------------------------------------------------------------------
% Mask cache: signature, save and load. MASK_VERSION (the 3 in maskSignature) is raised whenever the algorithm changes: a
% cache file of another version is refused.
function sig = maskSignature(options, P)
% Signature of a mask calculation: a struct of strings and numbers. All values are stored as text (numbers with 17 digits, arrays
% as class, size and two checksums, a plain and an index-weighted sum in double) so that the comparison is exact and portable.
sig = struct();
sig.version = '3';
sig.kind = 'autoMaskCT';
pn = fieldnames(P);
for kk = 1 : numel(pn)
    if any(strcmp(pn{kk}, {'verbose', 'cacheFile', 'useGPU'}))
        continue
    end
    sig.(['arg_' pn{kk}]) = sigValue(P.(pn{kk}));
end
sig.opt_CT = sigValue(true); % autoMaskCT treats the data as CT whatever the CT field of the caller
scalars = {'SPECT', 'PET', 'listmode', 'use_raw_data', 'usingLinearizedData', 'flat', 'binning', 'sampling', 'nRowsD', ...
    'nColsD', 'nProjections', 'dPitch', 'dPitchX', 'dPitchY', 'sourceToDetector', 'sourceToCRot', 'useHelical', 'helicalRadius', ...
    'pitch', 'flip_image', 'offangle', 'offsetCorrection', 'nBed', 'dL', 'projector_type', 'Nx', 'Ny', 'Nz', 'FOVa_x', 'FOVa_y', ...
    'axial_fov', 'oOffsetX', 'oOffsetY', 'oOffsetZ'};
for kk = 1 : numel(scalars)
    if isfield(options, scalars{kk})
        sig.(['opt_' scalars{kk}]) = sigValue(options.(scalars{kk}));
    end
end
dataNames = {'SinM', 'SinDelayed', 'ScatterC', 'normalization', 'corrVector', 'vaimennus', 'x0', 'maskFP', 'maskBP', 'maskPrior', ...
    'trIndex', 'axIndex', 'TOFIndices'};
arrNames = {'angles', 'x', 'y', 'z', 'uV', 'pitchRoll', 'detOffsetRow', 'detOffsetCol', 'sourceOffsetRow', 'sourceOffsetCol', 'bedOffset', ...
    'DetectorVector'};
nP = 0;
if isfield(options, 'nProjections')
    nP = double(options.nProjections(1));
end
fn = fieldnames(options);
for kk = 1 : numel(fn)
    v = options.(fn{kk});
    if (isnumeric(v) || islogical(v)) && nP > 1 && any(size(v) == nP) && ~any(strcmp(fn{kk}, arrNames))
        arrNames{end + 1} = fn{kk}; 
    end
end
for kk = 1 : numel(arrNames)
    nm = arrNames{kk};
    if any(strcmp(nm, dataNames)) || ~isfield(options, nm)
        continue
    end
    v = options.(nm);
    if (isnumeric(v) || islogical(v)) && numel(v) >= 2 && numel(v) <= 4e6
        sig.(['geom_' nm]) = arrayChecksum(v, Inf);
    end
end
sig.data_SinM = arrayChecksum(options.SinM, 2^24);
if isfield(options, 'maskFP') && numel(options.maskFP) > 1
    sig.data_maskFP = arrayChecksum(options.maskFP, Inf);
end
end


function s = sigValue(v)
% Text of a signature entry
if ischar(v)
    s = v;
elseif isempty(v)
    s = '[]';
elseif (isnumeric(v) || islogical(v)) && numel(v) <= 16
    s = mat2str(double(v(:))', 17);
elseif isnumeric(v) || islogical(v)
    s = arrayChecksum(v, Inf);
else
    s = '<other>';
end
end


function s = arrayChecksum(a, maxElements)
% Class, size and two checksums (plain sum and index-weighted sum, in double) of a regular strided sample of at most maxElements
% elements (all elements with maxElements = Inf or if the array is small)
n = numel(a);
stride = max(1, ceil(n / maxElements));
if stride > 1
    d = double(a(1 : stride : n));
else
    d = double(a(:));
end
d = d(:);
s = sprintf('%s|%s|stride%d|%.17g|%.17g', class(a), mat2str(size(a)), stride, sum(d), sum(d .* (1 : numel(d))'));
end


function names = signatureDiff(a, b)
% Names of the fields that differ between two signature structs
fa = fieldnames(a);
fb = fieldnames(b);
names = {};
all_ = unique([fa(:); fb(:)]);
for kk = 1 : numel(all_)
    nm = all_{kk};
    if ~isfield(a, nm) || ~isfield(b, nm) || ~isequal(a.(nm), b.(nm))
        names{end + 1} = nm; 
    end
end
end


function res = cacheLoad(cacheFile, sig)
% Result loaded from cacheFile if it exists, can be read and carries the signature sig; empty otherwise (with warnings)
res = [];
if exist(cacheFile, 'file') ~= 2
    return
end
tL = tic;
try
    S = load(cacheFile);
    r = S.res;
    saved = r.info.signature;
    if ~isstruct(saved)
        error('the file has no signature')
    end
catch err
    warning(['autoMaskCT: the cache file ' cacheFile ' cannot be read (' strrep(err.message, char(10), ' ') '); computing the mask and overwriting the file.'])
    return
end
diffNames = signatureDiff(saved, sig);
if ~isempty(diffNames)
    list = strjoin(diffNames(1 : min(10, numel(diffNames))), ', ');
    if numel(diffNames) > 10
        list = [list ', ...'];
    end
    warning(['autoMaskCT: the cache file ' cacheFile ' does not match the current data and options (differing entries: ' list ...
        '); computing the mask and overwriting the file.'])
    return
end
res = r;
res.info.fromCache = true;
res.info.cacheFile = cacheFile;
res.info.timings.load = toc(tL);
end


function res = cacheStore(res, cacheFile)
% Saves a freshly computed result to cacheFile (a failure only warns) and returns it. The file is written under a temporary
% name and renamed. Format -v6 (uncompressed MAT-file, also read and written by Octave); -v7.3 only if that fails (results of
% more than 2 GB)
if isempty(cacheFile)
    return
end
tS = tic;
S = struct('res', res); 
tmp = [cacheFile '.tmp.mat'];
try
    try
        save(tmp, '-struct', 'S', '-v6');
    catch
        save(tmp, '-struct', 'S', '-v7.3');
    end
    movefile(tmp, cacheFile, 'f');
catch err
    warning(['autoMaskCT: the mask could not be saved to ' cacheFile ' (' strrep(err.message, char(10), ' ') ').'])
    if exist(tmp, 'file') == 2
        delete(tmp);
    end
end
res.info.timings.save = toc(tS);
end


%% ------------------------------------------------------------------------
function [A2, idx2, nPs2] = rayMaskProjector(options, Nc, nSub2, impl, nP)
% Coarse projector object of the ray mask with nSub2 subsets (subset order and sizes as the constructor makes them)
w2 = coarseOptions(options, Nc, nSub2, impl);
w2.SinM = zeros(1, 1, 'uint8');
A2 = projectorClass(w2);
if nSub2 > 1
    idx2 = double(A2.index(:));
else
    idx2 = (1:nP)';
end
nPs2 = double(diff(double(A2.nMeas(:))));
if numel(idx2) ~= nP || ~isequal(sort(idx2), (1:nP)') || sum(nPs2) ~= nP || numel(nPs2) ~= nSub2
    error('autoMaskCT: unexpected subset index of the ray mask projector.')
end
end


function [ok, why] = gpuRayMaskValid()
% True if the ray mask can be computed on the GPU: MATLAB (not Octave) with the Parallel Computing Toolbox, a usable CUDA GPU and
% the CUDA build of implementation 5 (CUDA_matrixfree_multi_gpu), which accepts and returns gpuArray
ok = false;
why = '';
if exist('OCTAVE_VERSION', 'builtin') ~= 0
    why = 'Octave';
    return
end
if ~license('test', 'Distrib_Computing_Toolbox') || exist('gpuArray', 'file') == 0
    why = 'Parallel Computing Toolbox is not installed or licensed';
    return
end
try
    if exist('canUseGPU', 'file') ~= 0
        if ~canUseGPU
            why = 'no usable GPU';
            return
        end
    elseif gpuDeviceCount < 1
        why = 'no GPU device';
        return
    end
    gpuDevice;
catch err
    why = ['no usable GPU (' err.message ')'];
    return
end
if exist('CUDA_matrixfree_multi_gpu', 'file') ~= 3
    why = 'the CUDA build of implementation 5 (CUDA_matrixfree_multi_gpu) was not found, run install_mex';
    return
end
ok = true;
end


function out = boxFilterConv(pc, sx, sy)
% Box mean over the first two dimensions with conv2, edge samples replicated (mode 'nearest'); the same result as
% scipy.ndimage.uniform_filter: two passes (dimension 1, then 2) in double, the mean rounded to single after each pass, like the
% earlier running-sum version (boxSum1), but without its permutes and cumulative sums. The window of output i covers inputs i - floor(sz / 2) to
% i - floor(sz / 2) + sz - 1
[nR, nC, nK] = size(pc);
lo1 = floor(sx / 2);
hi1 = sx - 1 - lo1;
lo2 = floor(sy / 2);
hi2 = sy - 1 - lo2;
q = pc([ones(1, lo1), 1 : nR, nR * ones(1, hi1)], [ones(1, lo2), 1 : nC, nC * ones(1, hi2)], :);
out = zeros(nR, nC, nK, 'single');
k1 = ones(sx, 1);
k2 = ones(1, sy);
for k = 1 : nK
    t = single(conv2(k1, 1, double(q(:, :, k)), 'valid') / sx);
    out(:, :, k) = single(conv2(1, k2, double(t), 'valid') / sy);
end
end
