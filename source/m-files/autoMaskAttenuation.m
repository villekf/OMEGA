function res = autoMaskAttenuation(options, varargin)
%AUTOMASKATTENUATION Computes an automatic backprojection mask (and measurement mask) of PET or SPECT data
%   Derives a voxel mask (maskBP) and optionally a measurement mask (maskFP)
%   from the image-based attenuation map of PET or SPECT data. The body is
%   the set of voxels whose attenuation exceeds a fraction of the soft-tissue
%   value (the median of the map above 2 % of its 99.9th percentile); the
%   enclosed holes of each axial slice (lungs, gas) are filled and a margin
%   around the body is added. Only the voxels of the mask are
%   reconstructed. The measurement mask is the set of measurements (sinogram
%   bins or detector pixels) whose line of response or ray touches the mask,
%   found by forward projecting the mask with OMEGA's own projector.
%
%   The options struct is not modified (structs are passed by value). It
%   must be a PET or SPECT options struct filled in as for
%   reconstructions_main (geometry, SinM, ...) with an image-based
%   attenuation map (options.vaimennus of the size of the image, or a file
%   option that loadCorrections reads), no projectorClass object is needed.
%   options.attenuation_correction need not be true. For SPECT data
%   options.SPECT must be true. Extended FOV (useEFOV) with multi-resolution
%   volumes (useMultiResolutionVolumes is ignored if useEFOV is false), CT data (use autoMaskCT) and dynamic (cell) attenuation maps are
%   not supported. options.largeDim is accepted: it is switched off on the
%   private copies, and the transaxial mask is returned by default (see
%   mask3D).
%
%   The attenuation map is processed by OMEGA itself (projectorClass and
%   initCorrections on a private copy of the options: file loading, resize,
%   rotateAttImage, flipAttImageXY/Z, attIncm, and for SPECT the rotation and
%   flips of the constructor), i.e. the mask is built from the map in the
%   orientation the projector uses. This stage does not use the GPU and calls
%   no MEX file (for implementation 1 the private copy uses implementation 4,
%   which has no precomputation in the constructor). The forward projection of
%   the measurement mask needs a GPU implementation (options.implementation =
%   2, 3 or 5, use_CPU = false), otherwise only maskBP is returned (see
%   info.maskFPNote).
%
%   Examples:
%       res = autoMaskAttenuation(options);
%       res = autoMaskAttenuation(options, 'margin', 15, 'computeMaskFP', false);
%       options.maskBP = res.maskBP;
%       options.maskFP = res.maskFP;
%       crop = cropToMask(options, res, 4);
%   Inputs:
%       options = The options struct (PET or SPECT, CT = false)
%   Optional name-value inputs (defaults in parentheses):
%       relThreshold (0.15) = A voxel is body if its attenuation exceeds
%       relThreshold * muReference, where muReference is the median of the
%       map values above 2 % of the 99.9th percentile of the map (soft
%       tissue or water)
%       muThreshold (empty) = Absolute threshold (in the units of the
%       processed map, 1/mm), overrides relThreshold
%       margin (empty) = Width (mm) of the zone around the body that is also
%       reconstructed. Default, scaled with the resolution: PET 3 * options.cr_p
%       (transaxial crystal pitch, mm), SPECT 4 * max(dPitchX, dPitchY)
%       (detector pixel size, mm); if the field is missing or not positive,
%       10 mm (PET) or 20 mm (SPECT). The value used is info.margin. A voxel
%       is kept if and only if its centre is at most margin from the centre
%       of a body voxel (Euclidean distance, anisotropic voxel size)
%       fillHoles (true) = Fill the enclosed holes of each axial slice (the
%       background not 4-connected to the border of the slice) before the
%       margin is applied
%       computeMaskFP (true) = Also forward project the mask with OMEGA's
%       projector (same projector type and geometry, one subset, no
%       corrections, no PSF, TOF off: for TOF data a measurement is kept if
%       any TOF bin can be non-zero) and return the measurements it touches,
%       dilated by one sample in the two detector dimensions. The layout is
%       the one options.maskFP expects: PET sinograms Ndist x Nang x NSinos,
%       SPECT nRowsD x nColsD x nProjections, uint8. It is empty, with the
%       reason in info.maskFPNote, for list-mode and index-based data, raw PET
%       data (use_raw_data), subset types 3, 6 and 7, and for the CPU and
%       non-GPU implementations (implementation other than 2, 3 and 5, or
%       use_CPU). For PET sinograms with more than one subset of subset type
%       1, 2, 4 or 5 only a 2D mask (Ndist x Nang, the union over all
%       sinograms) is returned (see info.maskFPNote). A mask the user has set
%       in options.maskFP is not used
%       mask3D (empty) = Empty is automatic: a 3D mask, except when
%       options.largeDim is true, where the transaxial mask (Nx x Ny, the union
%       of the 3D mask over z) is returned because OMEGA rejects a 3D
%       backprojection mask with largeDim. false gives the transaxial mask,
%       true the 3D mask; with largeDim true gives a warning (OMEGA rejects
%       it). The bounding box (including the z range) is always that of the 3D
%       mask, so that cropToMask crops axially also with a transaxial maskBP.
%       The measurement mask is computed from the volume that the returned
%       maskBP reconstructs (a transaxial maskBP is extruded over all z). The
%       resolved value is in info.mask3D and in the cache signature
%       verbose (true) = Print a summary
%       cacheFile ('') = Name of a cache file (.mat; '.mat' is added if the
%       name has no extension). If the file exists, can be read and carries
%       the signature of the current data and options, the saved result
%       (including the attenuation map) is returned (info.fromCache = true,
%       the load time is info.timings.load). Otherwise (no file, unreadable
%       file, or another signature: a warning names the differing entries)
%       the mask is computed, saved to the file and returned
%       (info.fromCache = false). The signature holds the version of the
%       algorithm, every argument of the call (except verbose and cacheFile;
%       margin as resolved), the volume grid, the scalar geometry and
%       data-layout options including subsets and subset_type, the layout
%       decision of the measurement mask, a checksum of the geometry arrays,
%       the full checksum of a numeric options.vaimennus, the name, size and
%       date of the attenuation file options (attenuation_datafile, fpathCT)
%       and a checksum of a strided sample of at most 2^24 elements of SinM.
%       Reconstruction settings (algorithm and prior flags, iterations,
%       regularisation and step parameters, device options, x0) are not part
%       of it, so parameter sweeps reuse the mask. A single changed element of
%       SinM outside the strided sample is not detected; delete the file to
%       force a recompute. info.signature is always set
%   Outputs:
%       res = Struct with the fields
%           maskBP = uint8 mask, Nx x Ny x Nz (Nx x Ny if mask3D is false), 1 =
%           voxel is reconstructed
%           maskFP = uint8 measurement mask (see computeMaskFP), 1 =
%           measurement is kept (empty if it is not computed)
%           bbox = 1-based inclusive [ix0 ix1 iy0 iy1 iz0 iz1] of the (3D) mask
%           attenuation = The processed attenuation map (single, Nx x Ny x
%           Nz, 1/mm, in the orientation the projector uses; see cropToMask)
%           info = Struct with muReference, threshold, margin (mm),
%           keptFraction (of the returned maskBP), keptFraction3D and
%           keptFraction2D (the 3D mask and its transaxial union), mask3D (the
%           resolved value), keptFractionFP, emptySlices (number of axial
%           slices without a voxel above the threshold),
%           outsideCountFraction (share of the counts of options.SinM in
%           measurements excluded by maskFP, empty if it cannot be computed
%           or maskFP is empty; with the SPECT option flipImageZ the
%           flip of SinM that the projectorClass constructor applies is
%           accounted for: the mask is flipped the same way for this share,
%           maskFP itself stays in the projector layout), maskFPNote,
%           signature, fromCache, cacheFile and timings (attenuationMap,
%           mask, forwardprojection, total, signature and, with a cache
%           file, load or save, in seconds)
%
% Projector type 6 (the rotation-based SPECT projector; a two-digit type with a
% digit 6 counts as well): no measurement mask is computed (maskFP is empty, see
% info.maskFPNote). maskBP gives no speed-up with it (about 0.10 s per iteration
% with and without it on one dataset; the voxels outside the mask come out at a
% constant 1e-5 in OSEM) and cropToMask gives an error.
%
% If no voxel is above the threshold the mask is all ones and a warning is
% given.
%
% See also autoMaskCT, cropToMask, projectorClass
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
timings = struct('attenuationMap', 0, 'mask', 0, 'forwardprojection', 0, 'total', 0, 'signature', 0);
info = struct('muReference', [], 'threshold', [], 'margin', [], 'keptFraction', [], 'keptFractionFP', [], 'emptySlices', [], ...
    'outsideCountFraction', [], 'maskFPNote', '', 'signature', [], 'fromCache', false, 'cacheFile', '', 'timings', timings);

%% 0. Validation
if optFlag(options, 'CT')
    error('autoMaskAttenuation is for PET and SPECT data; use autoMaskCT for CT data.')
end
% OMEGA ignores useMultiResolutionVolumes if useEFOV is off (OMEGA_error_check), so it is only an error together with useEFOV
if optFlag(options, 'useEFOV')
    error('autoMaskAttenuation does not support extended FOV and multi-resolution volumes (useEFOV).')
end
if isfield(options, 'vaimennus') && iscell(options.vaimennus)
    error('autoMaskAttenuation does not support a dynamic (cell) attenuation map.')
end
if ~hasAttenuationImage(options)
    error(['autoMaskAttenuation needs an image-based attenuation map: set options.vaimennus to an image of the size of the ' ...
        'reconstructed image (Nx x Ny x Nz) or give OMEGA a file to load it from (options.attenuation_datafile, or ' ...
        'options.fpathCT for SPECT).'])
end
% Resolve mask3D before the signature is computed (the signature holds the resolved value)
largeDim = optFlag(options, 'largeDim');
if isempty(P.mask3D)
    P.mask3D = ~largeDim;
else
    P.mask3D = logical(P.mask3D);
    if P.mask3D && largeDim
        warning(['autoMaskAttenuation: mask3D = true together with largeDim: OMEGA rejects a 3D backprojection mask with ' ...
            'largeDim (use a 2D (transaxial) mask, mask3D = false or empty).'])
    end
end
info.mask3D = P.mask3D;
isSPECT = optFlag(options, 'SPECT');
if ~isSPECT && isfield(options, 'radiusPerProj') && ~isempty(options.radiusPerProj)
    warning(['autoMaskAttenuation: options.radiusPerProj is set but options.SPECT is not true; for SPECT data set ' ...
        'options.SPECT = true before the call.'])
end
N = [firstValue(options.Nx, 1), firstValue(options.Ny, 1), firstValue(options.Nz, 1)];
if isempty(P.margin)
    if isSPECT
        pix = max(optValue(options, 'dPitchX', 0), optValue(options, 'dPitchY', 0));
        if pix > 0
            P.margin = 4 * pix;
        else
            P.margin = 20;
        end
    else
        cr = optValue(options, 'cr_p', 0);
        if cr > 0
            P.margin = 3 * cr;
        else
            P.margin = 10;
        end
    end
end
P.margin = double(P.margin);
if P.margin < 0 || P.relThreshold < 0
    error('margin and relThreshold must not be negative.')
end
impl = 2;
if isfield(options, 'implementation') && ~isempty(options.implementation)
    impl = options.implementation(1);
end
d = [firstValue(options.FOVa_x, 0) / N(1), firstValue(options.FOVa_y, 0) / N(2), firstValue(options.axial_fov, 0) / N(3)];

%% Signature of the data and options, mask cache
cacheFile = P.cacheFile;
if ~isempty(cacheFile)
    [~, ~, cext] = fileparts(cacheFile);
    if isempty(cext)
        cacheFile = [cacheFile '.mat'];
    end
end
tSig = tic;
[okFP, noteFP, twoDFP] = maskFPSupport(options);
sig = maskSignature(options, P, sprintf('%d,%d', okFP, twoDFP));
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

%% 1. Attenuation map as the projector uses it (no GPU, no MEX file)
% The constructor of projectorClass (for SPECT it rotates and flips a given map) and initCorrections (loadCorrections: file
% loading, resize, rotateAttImage, flipAttImageXY/Z, attIncm) process the map exactly as reconstructions_main does. A scalar
% uint8 placeholder replaces SinM (an empty SinM together with coordinates is taken as list-mode data); for list-mode and
% index-based data the real SinM and index fields are kept (the copy is copy-on-write). Implementation 1 would precompute the
% LORs with a MEX file in the constructor, so the private copy uses implementation 4 instead (its constructor only checks that
% the MEX file exists)
tA = tic;
listData = isListModeData(options);
implA = impl;
if impl == 1
    implA = 4;
end
w = emissionOptions(options, true, implA, listData);
A = projectorClass(w);
A = initCorrections(A);
mu = single(A.param.vaimennus);
clear A w
if numel(mu) ~= prod(N)
    error(['autoMaskAttenuation: the processed attenuation map has ' num2str(numel(mu)) ' elements, the image has ' num2str(prod(N)) ...
        ' (the attenuation data is not an image).'])
end
mu = reshape(mu, N(1), N(2), N(3));
timings.attenuationMap = toc(tA);

%% 2.-4. Reference value, threshold, body, holes, margin
tM = tic;
p999 = percentileVec(mu, 99.9);
if p999 > 0
    sel = mu(mu > single(0.02 * p999));
else
    sel = zeros(0, 1, 'single');
end
if isempty(sel)
    error('autoMaskAttenuation: the attenuation map has no positive values.')
end
muRef = double(median(sel));
clear sel
if ~isempty(P.muThreshold)
    thr = double(P.muThreshold);
else
    thr = double(P.relThreshold) * muRef;
end
above = mu > single(thr);
info.muReference = muRef;
info.threshold = thr;
info.margin = P.margin;
info.emptySlices = nnz(~any(any(above, 1), 2));
body = above;
if P.fillHoles
    body = fillHoles2D(above);
end
if ~any(body(:))
    warning('autoMaskAttenuation: no voxel is above the threshold; returning an all-ones mask.')
    keep = true(N);
elseif P.margin > 0
    keep = dilateEllipsoid(body, d, P.margin);
else
    keep = body;
end
clear above body
keep2D = any(keep, 3);
bbox = [boxRange(keep, [2 3]), boxRange(keep, [1 3]), boxRange(keep, [1 2])];
info.keptFraction3D = mean(keep(:));
info.keptFraction2D = mean(keep2D(:));
% The volume that the returned maskBP reconstructs (a transaxial mask is extruded over all z)
if P.mask3D
    maskBP = uint8(keep);
else
    maskBP = uint8(keep2D);
    keep = repmat(keep2D, [1 1 N(3)]);
end
info.keptFraction = mean(keep(:));
clear keep2D
timings.mask = toc(tM);
if P.verbose
    fprintf('autoMaskAttenuation: mu reference %.5g, threshold %.5g, margin %.1f mm, kept fraction %.4f, empty slices %d\n', ...
        muRef, thr, P.margin, info.keptFraction, info.emptySlices);
end

%% 5. Measurement mask with OMEGA's projector
maskFP = [];
if ~P.computeMaskFP
    info.maskFPNote = 'not requested';
elseif ~okFP
    info.maskFPNote = noteFP;
    if P.verbose
        fprintf('autoMaskAttenuation: no maskFP: %s\n', noteFP);
    end
else
    tF = tic;
    w2 = emissionOptions(options, false, impl, listData);
    A2 = projectorClass(w2);
    clear w2
    nR = double(A2.param.nRowsD);
    nC = double(A2.param.nColsD);
    nP = double(A2.param.nProjections);
    useGpuArray = impl == 5 && optFlag(options, 'use_CUDA') && exist('gpuArray', 'file') ~= 0;
    ls = single(gatherOp(forwardProject(A2, toDevice(single(keep(:)), useGpuArray))));
    clear A2
    ls = ls(:);
    if numel(ls) ~= nR * nC * nP
        error(['autoMaskAttenuation: the forward projection has ' num2str(numel(ls)) ' elements, expected ' num2str(nR) ' x ' ...
            num2str(nC) ' x ' num2str(nP) '.'])
    end
    b = uint8(reshape(ls > single(1e-6 * double(max(ls))), nR, nC, nP));
    clear ls
    b = dilateBox(dilateBox(b, 3, 1), 3, 2);
    if twoDFP
        b = max(b, [], 3);
        info.maskFPNote = sprintf('2D mask (%d, %d), union over all %d projections: %s', nR, nC, nP, noteFP);
    elseif isSPECT
        info.maskFPNote = sprintf('layout (%d, %d, %d)', nR, nC, nP);
    else
        info.maskFPNote = sprintf('layout (%d, %d, %d), computed with TOF off', nR, nC, nP);
    end
    maskFP = b;
    clear b
    info.keptFractionFP = mean(maskFP(:));
    % Share of the measured counts that the mask excludes
    sm = options.SinM;
    if ~iscell(sm) && isnumeric(sm) && numel(sm) > 0 && mod(numel(sm), nR * nC * nP) == 0
        K = numel(sm) / (nR * nC * nP);
        sm = reshape(sm, nR * nC * nP, K);
        mk = maskFP;
        if isSPECT && optFlag(options, 'flipImageZ')
            % The constructor flips the caller's SinM along dimension 2 (flipAxialSPECT) but maskFP is in the projector layout:
            % flip the mask the same way so that the counts are compared like with like (maskFP itself is unchanged)
            mk = flip(mk, 2);
        end
        m0 = reshape(mk == 0, [], 1);
        if numel(m0) ~= nR * nC * nP
            m0 = repmat(m0, nP, 1);
        end
        tot = 0;
        excl = 0;
        for kk = 1 : K
            col = sm(:, kk);
            tot = tot + sum(col(:), 'double');
            excl = excl + sum(col(m0), 'double');
        end
        if tot > 0
            info.outsideCountFraction = excl / tot;
        end
    end
    timings.forwardprojection = toc(tF);
end
timings.total = toc(t0);
info.timings = timings;
if P.verbose
    if isempty(info.keptFractionFP)
        fpText = '[]';
    else
        fpText = sprintf('%.4f', info.keptFractionFP);
    end
    fprintf('autoMaskAttenuation: kept fraction FP %s, total %.2f s\n', fpText, timings.total);
end
res = cacheStore(struct('maskBP', maskBP, 'maskFP', maskFP, 'bbox', bbox, 'attenuation', mu, 'info', info), cacheFile);
end


%% ------------------------------------------------------------------------
function P = parseAutoMaskArgs(args)
% Name-value inputs with the defaults of the Python function
P = struct('relThreshold', 0.15, 'muThreshold', [], 'margin', [], 'fillHoles', true, 'mask3D', [], 'computeMaskFP', true, ...
    'verbose', true, 'cacheFile', '');
if mod(numel(args), 2) ~= 0
    error('autoMaskAttenuation: the optional inputs must be name-value pairs.')
end
names = fieldnames(P);
for kk = 1 : 2 : numel(args)
    name = args{kk};
    ind = find(strcmpi(name, names));
    if isempty(ind)
        error(['autoMaskAttenuation: unknown parameter ''' num2str(name) '''.'])
    end
    P.(names{ind}) = args{kk + 1};
end
P.fillHoles = logical(P.fillHoles);
P.computeMaskFP = logical(P.computeMaskFP);
P.verbose = logical(P.verbose);
if isempty(P.cacheFile)
    P.cacheFile = '';
end
end


function tf = optFlag(options, name)
% True if the field exists, is not empty and its first element is true
tf = isfield(options, name) && ~isempty(options.(name)) && logical(options.(name)(1));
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


function tf = hasAttenuationImage(options)
% True if options carries an image-based attenuation map that OMEGA can use: a numeric options.vaimennus with more than one
% element (and CT_attenuation true or missing, or exactly Nx * Ny * Nz elements), or no such map but a file option that
% loadCorrections reads (attenuation_datafile, or fpathCT for SPECT)
n = firstValue(options.Nx, 1) * firstValue(options.Ny, 1) * firstValue(options.Nz, 1);
if isfield(options, 'vaimennus') && (isnumeric(options.vaimennus) || islogical(options.vaimennus)) && numel(options.vaimennus) > 1
    ct = true;
    if isfield(options, 'CT_attenuation') && ~isempty(options.CT_attenuation)
        ct = logical(options.CT_attenuation(1));
    end
    tf = ct || numel(options.vaimennus) == n;
    return
end
if isfield(options, 'attenuation_datafile') && ~isempty(options.attenuation_datafile)
    tf = true;
    return
end
tf = optFlag(options, 'SPECT') && isfield(options, 'fpathCT') && ~isempty(options.fpathCT);
end


function tf = isListModeData(options)
% List-mode or index-based data (projectorClass decides this from the coordinates and the index fields)
tf = optFlag(options, 'listmode') || optFlag(options, 'useIndexBasedReconstruction');
if ~tf && isfield(options, 'x') && ~isempty(options.x) && isfield(options, 'SinM') && ~iscell(options.SinM)
    nx = numel(options.x);
    ns = numel(options.SinM);
    tf = nx / 2 == ns || nx / 6 == ns || (ns == 0 && nx >= 6);
end
end


function tf = isRotationProjector(options)
% The rotation-based SPECT projector: projector_type 6, or a two-digit type with either digit 6
pt = optValue(options, 'projector_type', 1);
tf = pt == 6 || (pt >= 10 && pt <= 99 && (floor(pt / 10) == 6 || mod(pt, 10) == 6));
end


function [ok, note, twoD] = maskFPSupport(options)
% [supported, note, two-dimensional only] for the layouts OMEGA accepts for options.maskFP
ok = true;
note = '';
twoD = false;
isSPECT = optFlag(options, 'SPECT');
if isListModeData(options)
    ok = false;
    note = ['list-mode and index-based data have no sinogram or projection layout: options.maskFP is only checked against ' ...
        'Nang * Ndist (* NSinos) for sinograms and nRowsD * nColsD (* nProjections) for SPECT'];
    return
end
if ~isSPECT && optFlag(options, 'use_raw_data')
    ok = false;
    note = 'raw detector-pair PET data (use_raw_data) has no sinogram layout for options.maskFP';
    return
end
if isRotationProjector(options)
    ok = false;
    note = ['the measurement mask is not computed for the rotation-based SPECT projector (projector_type 6): its forward projection cannot be run through the operator interface used by the mask calculation'];
    return
end
subsetType = optValue(options, 'subset_type', 8);
if any(subsetType == [3 6 7])
    ok = false;
    note = ['options.maskFP is only available with subset types 1, 2, 4, 5 and >= 8, subset_type is ' num2str(subsetType)];
    return
end
impl = optValue(options, 'implementation', 2);
if ~any(impl == [2 3 5]) || optFlag(options, 'use_CPU')
    ok = false;
    note = ['the measurement mask needs a GPU implementation (options.implementation = 2, 3 or 5 and use_CPU = false), ' ...
        'implementation is ' num2str(impl)];
    return
end
if ~isSPECT && optValue(options, 'subsets', 1) > 1 && any(subsetType == [1 2 4 5])
    % The shared C++ host (ProjectorClass.h:5692-5696, CUDA; the OpenCL buffers at 5670-5672) creates one 3D mask texture per subset with
    % depth length(kk), the number of measurements of the subset, and reads it from maskFP[pituus[kk] * vecSize], which is the number of
    % sinograms only for subset types >= 8. Verified again on master 584eac8e (2026-12-15, CUDA): with 8 subsets of subset type 1, 2, 4
    % and 5 a 3D maskFP fails in the MATLAB/C++ host ("GPUassert ... ProjectorClass.h, line 5696") and in the Python CuPy operators
    % (init.py:1494-1515), while a 2D mask gives exactly y * mask in all four
    twoD = true;
    note = ['3D PET forward projection masks fail with subset types 1, 2, 4, 5 and more than one subset (ProjectorClass.h:5692-5696 cuts ' ...
        'the mask per subset with the number of measurements of the subset as depth): the union over all sinograms is returned'];
end
end


function w = emissionOptions(options, attenuationOn, impl, listData)
% Private copy of the options (structs are values, the caller's struct is not changed) in which everything that the plain
% geometric projector does not need is turned off: algorithms, priors, corrections (the attenuation correction only if
% attenuationOn), PSF, masks, x0, subsets, time frames and TOF
w = options;
w.implementation = impl;
w.verbose = 0;
w.Niter = 1;
w.subsets = 1;
if ~listData
    w.partitions = 1;
end
w.TOF_bins = 1;
w.TOF_bins_used = 1;
names = [recNames(6); recNames(2); recNames(1)];
extra = {'FDK', 'MAP', 'offsetCorrection', 'use_psf', 'deblurring', 'useMaskFP', 'useMaskBP', 'usePriorMask', ...
    'normalization_correction', 'attenuation_correction', 'randoms_correction', 'scatter_correction', ...
    'compute_sensitivity_image', 'precondTypeFilter', 'useEFOV', 'useMultiResolutionVolumes', 'largeDim', 'computePETScatter', 'useDSS'};
names = [names(:); extra(:)];
for kk = 1 : numel(names)
    if isfield(w, names{kk}) && (isnumeric(w.(names{kk})) || islogical(w.(names{kk}))) && numel(w.(names{kk})) == 1
        w.(names{kk}) = false;
    end
end
if isfield(w, 'OSL_COSEM')
    w.OSL_COSEM = 0;
end
if impl == 3
    % The error check of implementation 3 requires that the OSEM algorithm has been selected; it does not alter the projections
    w.OSEM = true;
end
w.attenuation_correction = attenuationOn;
% nChunks > 1 without largeDim divides the forward projection of projector types 1, 4 and 5 into z-slabs: not wanted on the copy
w.nChunks = 1;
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
if ~listData
    w.SinM = zeros(1, 1, 'uint8');
end
if ~attenuationOn
    w.vaimennus = 0;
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


function q = percentileVec(v, p)
% Percentile of a vector with numpy's default (linear) interpolation
v = sort(v(:));
K = numel(v);
pos = (K - 1) * (p / 100);
lo = floor(pos);
t = pos - lo;
hi = min(lo + 1, K - 1);
a1 = double(v(lo + 1));
b1 = double(v(hi + 1));
if t >= 0.5
    q = b1 - (b1 - a1) * (1 - t);
else
    q = a1 + (b1 - a1) * t;
end
end


function body = fillHoles2D(above)
% Fills the background regions of each axial slice that are not 4-connected to the border of the slice (the result of
% scipy.ndimage.binary_fill_holes with its default cross structure on every slice). All the slices are handled at once: the
% marker (background on the slice border) is propagated through the background with sequential sweeps along the first and the
% second dimension, forward and backward, until nothing changes
[nx, ny, nz] = size(above);
G = ~above;
M = false(nx, ny, nz);
M(1, :, :) = G(1, :, :);
M(nx, :, :) = G(nx, :, :);
M(:, 1, :) = G(:, 1, :);
M(:, ny, :) = G(:, ny, :);
n0 = nnz(M);
while true
    for i = 2 : nx
        M(i, :, :) = G(i, :, :) & (M(i, :, :) | M(i - 1, :, :));
    end
    for i = nx - 1 : -1 : 1
        M(i, :, :) = G(i, :, :) & (M(i, :, :) | M(i + 1, :, :));
    end
    for j = 2 : ny
        M(:, j, :) = G(:, j, :) & (M(:, j, :) | M(:, j - 1, :));
    end
    for j = ny - 1 : -1 : 1
        M(:, j, :) = G(:, j, :) & (M(:, j, :) | M(:, j + 1, :));
    end
    n1 = nnz(M);
    if n1 == n0
        break
    end
    n0 = n1;
end
body = above | (G & ~M);
end


function keep = dilateEllipsoid(body, d, margin)
% Binary dilation of the logical array body with the ellipsoidal offset set {(i, j, k): sqrt((i dx)^2 + (j dy)^2 + (k dz)^2) <=
% margin}: a voxel is kept if and only if its centre is within margin of the centre of a body voxel (the result of
% scipy.ndimage.distance_transform_edt(~body, sampling = d) <= margin, ties included). For each in-plane offset (i, j) the largest
% axial offset hmax(i, j) is found with the exact formula; the body is dilated axially for each distinct hmax once and the
% in-plane shifted copies are combined. The work is restricted to the bounding box of the body enlarged by the margin
N = size(body);
N = [N, ones(1, 3 - numel(N))];
keep = false(N);
bx = boxRange(body, [2 3]);
by = boxRange(body, [1 3]);
bz = boxRange(body, [1 2]);
% Largest offsets (voxels) inside the margin
rx = floor(margin / d(1));
ry = floor(margin / d(2));
rz = floor(margin / d(3));
while sqrt((rx + 1) * d(1) * ((rx + 1) * d(1))) <= margin
    rx = rx + 1;
end
while sqrt((ry + 1) * d(2) * ((ry + 1) * d(2))) <= margin
    ry = ry + 1;
end
while sqrt((rz + 1) * d(3) * ((rz + 1) * d(3))) <= margin
    rz = rz + 1;
end
% Region of the result
x0 = max(1, bx(1) - rx);
x1 = min(N(1), bx(2) + rx);
y0 = max(1, by(1) - ry);
y1 = min(N(2), by(2) + ry);
z0 = max(1, bz(1) - rz);
z1 = min(N(3), bz(2) + rz);
nxr = x1 - x0 + 1;
nyr = y1 - y0 + 1;
B = zeros(nxr, nyr, z1 - z0 + 1, 'uint8');
B(bx(1) - x0 + 1 : bx(2) - x0 + 1, by(1) - y0 + 1 : by(2) - y0 + 1, bz(1) - z0 + 1 : bz(2) - z0 + 1) = ...
    uint8(body(bx(1) : bx(2), by(1) : by(2), bz(1) : bz(2)));
% Largest axial offset for every in-plane offset, -1 if the offset is outside the margin
hm = -ones(2 * rx + 1, 2 * ry + 1);
for i = -rx : rx
    for j = -ry : ry
        a = (i * d(1)) ^ 2 + (j * d(2)) ^ 2;
        k = floor(sqrt(max(margin ^ 2 - a, 0)) / d(3));
        while sqrt(a + (((k + 1) * d(3)) ^ 2)) <= margin
            k = k + 1;
        end
        while k >= 0 && sqrt(a + ((k * d(3)) ^ 2)) > margin
            k = k - 1;
        end
        hm(i + rx + 1, j + ry + 1) = k;
    end
end
out = zeros(size(B), 'uint8');
hs = unique(hm(hm >= 0))';
for h = hs
    if h == 0
        Zh = B;
    else
        Zh = dilateBox(B, 2 * h + 1, 3);
    end
    [ii, jj] = find(hm == h);
    for q = 1 : numel(ii)
        di = ii(q) - rx - 1;
        dj = jj(q) - ry - 1;
        % out(p + di, q + dj, :) is set where Zh(p, q, :) is set
        pa = max(1, 1 - di);
        pb = min(nxr, nxr - di);
        qa = max(1, 1 - dj);
        qb = min(nyr, nyr - dj);
        if pa > pb || qa > qb
            continue
        end
        out(pa + di : pb + di, qa + dj : qb + dj, :) = max(out(pa + di : pb + di, qa + dj : qb + dj, :), Zh(pa : pb, qa : qb, :));
    end
end
keep(x0 : x1, y0 : y1, z0 : z1) = out > 0;
end


function out = boxSum1(a, sz, dim, mode)
% Running sum of sz consecutive samples along dimension dim. The window of output i covers inputs i - floor(sz / 2) to
% i - floor(sz / 2) + sz - 1 (the window of scipy.ndimage.uniform_filter1d). mode: 'nearest' replicates the edge samples,
% 'zero' pads with zeros
perm = [dim, setdiff(1 : max(ndims(a), 3), dim)];
b = permute(a, perm);
n = size(b, 1);
lo = floor(sz / 2);
hi = sz - 1 - lo;
szb = size(b);
b2 = reshape(b, n, []);
if strcmp(mode, 'nearest')
    b2 = [repmat(b2(1, :), lo, 1); b2; repmat(b2(end, :), hi, 1)];
else
    b2 = [zeros(lo, size(b2, 2), class(b2)); b2; zeros(hi, size(b2, 2), class(b2))];
end
c = cumsum(b2, 1);
c = [zeros(1, size(c, 2), class(c)); c];
o2 = c(sz + 1 : sz + n, :) - c(1 : n, :);
out = ipermute(reshape(o2, szb), perm);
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
% Mask cache: signature, save and load. The version (the 1 in maskSignature) is raised whenever the algorithm changes: a
% cache file of another version is refused.
function sig = maskSignature(options, P, derivedLayout)
% Signature of a mask calculation: a struct of strings. All values are stored as text (numbers with 17 digits, arrays as class,
% size and two checksums, a plain and an index-weighted sum in double) so that the comparison is exact and portable.
sig = struct();
sig.version = '1';
sig.kind = 'autoMaskAttenuation';
pn = fieldnames(P);
for kk = 1 : numel(pn)
    if any(strcmp(pn{kk}, {'verbose', 'cacheFile'}))
        continue
    end
    sig.(['arg_' pn{kk}]) = sigValue(P.(pn{kk}));
end
scalars = {'CT', 'SPECT', 'PET', 'listmode', 'use_raw_data', 'usingLinearizedData', 'flat', 'binning', 'sampling', 'sampling_raw', ...
    'nRowsD', 'nColsD', 'nProjections', 'dPitch', 'dPitchX', 'dPitchY', 'sourceToDetector', 'sourceToCRot', 'useHelical', ...
    'helicalRadius', 'pitch', 'flip_image', 'offangle', 'offsetCorrection', 'nBed', 'nLayers', 'dL', 'projector_type', ...
    'n_rays_transaxial', 'n_rays_axial', 'tube_width_xy', 'tube_width_z', 'machine_name', ...
    'Ndist', 'Nang', 'NSinos', 'TotSinos', 'span', 'ring_difference', 'rings', 'det_per_ring', 'det_w_pseudo', ...
    'blocks_per_ring', 'cryst_per_block', 'cryst_per_block_axial', 'linear_multip', 'transaxial_multip', 'diameter', 'cr_p', ...
    'cr_pz', 'TOF_bins', 'TOF_bins_used', 'TOF_width', ...
    'nHeads', 'colL', 'colR', 'colD', 'iR', 'colFxy', 'colFz', 'dSeptal', 'flipImageX', 'flipImageY', 'flipImageZ', ...
    'ellipsePower', 'ellipseRadiusX', 'ellipseRadiusY', 'ellipseRadiusZ', 'ellipseCenterX', 'ellipseCenterY', 'ellipseCenterZ', ...
    'rotateAttImage', 'flipAttImageXY', 'flipAttImageZ', 'attIncm', 'CT_attenuation', ...
    'Nx', 'Ny', 'Nz', 'FOVa_x', 'FOVa_y', 'axial_fov', 'oOffsetX', 'oOffsetY', 'oOffsetZ', 'subsets', 'subset_type'};
for kk = 1 : numel(scalars)
    if isfield(options, scalars{kk})
        sig.(['opt_' scalars{kk}]) = sigValue(options.(scalars{kk}));
    end
end
sig.derived_maskFPLayout = derivedLayout;
dataNames = {'SinM', 'SinDelayed', 'ScatterC', 'normalization', 'corrVector', 'vaimennus', 'x0', 'maskFP', 'maskBP', 'maskPrior', ...
    'trIndex', 'axIndex', 'TOFIndices'};
arrNames = {'angles', 'x', 'y', 'z', 'uV', 'pitchRoll', 'radiusPerProj', 'swivelAngles', 'detOffsetRow', 'detOffsetCol', ...
    'sourceOffsetRow', 'sourceOffsetCol', 'bedOffset', 'ringGaps', 'transaxialGaps', 'pseudot', 'segment_table', 'DetectorVector'};
nP = 0;
if isfield(options, 'nProjections') && ~isempty(options.nProjections)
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
if isfield(options, 'SinM')
    if iscell(options.SinM)
        for kk = 1 : numel(options.SinM)
            if isnumeric(options.SinM{kk}) || islogical(options.SinM{kk})
                sig.(['data_SinM_' num2str(kk)]) = arrayChecksum(options.SinM{kk}, 2^24);
            end
        end
    elseif isnumeric(options.SinM) || islogical(options.SinM)
        sig.data_SinM = arrayChecksum(options.SinM, 2^24);
    end
end
if isfield(options, 'vaimennus') && (isnumeric(options.vaimennus) || islogical(options.vaimennus)) && numel(options.vaimennus) > 1
    sig.data_vaimennus = arrayChecksum(options.vaimennus, Inf);
end
fnames = {'attenuation_datafile', 'fpathCT'};
for kk = 1 : numel(fnames)
    p = '';
    if isfield(options, fnames{kk}) && ischar(options.(fnames{kk}))
        p = options.(fnames{kk});
    end
    sig.(['file_' fnames{kk}]) = p;
    if ~isempty(p)
        if exist(p, 'dir') == 7
            lst = dir(p);
            lst = lst(~[lst.isdir]);
            if isempty(lst)
                sig.(['file_' fnames{kk} '_info']) = 'entries 0';
            else
                sig.(['file_' fnames{kk} '_info']) = sprintf('entries %d, bytes %.0f, latest %s', numel(lst), sum([lst.bytes]), ...
                    datestr(max([lst.datenum]), 'yyyy-mm-dd HH:MM:SS'));
            end
        elseif exist(p, 'file') == 2
            lst = dir(p);
            sig.(['file_' fnames{kk} '_info']) = sprintf('bytes %.0f, date %s', lst(1).bytes, datestr(lst(1).datenum, 'yyyy-mm-dd HH:MM:SS'));
        end
    end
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
    warning(['autoMaskAttenuation: the cache file ' cacheFile ' cannot be read (' strrep(err.message, char(10), ' ') '); computing the mask and overwriting the file.'])
    return
end
diffNames = signatureDiff(saved, sig);
if ~isempty(diffNames)
    list = strjoin(diffNames(1 : min(10, numel(diffNames))), ', ');
    if numel(diffNames) > 10
        list = [list ', ...'];
    end
    warning(['autoMaskAttenuation: the cache file ' cacheFile ' does not match the current data and options (differing entries: ' list ...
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
    warning(['autoMaskAttenuation: the mask could not be saved to ' cacheFile ' (' strrep(err.message, char(10), ' ') ').'])
    if exist(tmp, 'file') == 2
        delete(tmp);
    end
end
res.info.timings.save = toc(tS);
end
