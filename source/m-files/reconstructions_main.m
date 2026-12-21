function [pz,varargout] = reconstructions_main(inputStruct,varargin)
%% Main reconstruction file
% This function is used to compute various reconstructions with the selected method. Can be used with any sinogram or
% raw data.
%
% OUTPUT:
%   pz = The reconstructed image. Can be a 4D matrix if N number of
%   iterations are saved of if a dynamic reconstruction is performed.
%   image_properties = Reconstruction specific variables that are initially
%   stored in the options-struct (optional)
%   options = The modified input options-struct (optional)

%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C) 2018-2025 Ville-Veikko Wettenhovi, Samuli Summala, Jonna Kangasniemi
%
% This program is free software: you can redistribute it and/or modify it under the terms of the GNU General Public
% License as published by the Free Software Foundation, either version 3 of the License, or (at your option) any later
% version.
%
% This program is distributed in the hope that it will be useful, but WITHOUT ANY WARRANTY; without even the implied
% warranty of MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General Public License for more details.
%
% You should have received a copy of the GNU General Public License along with this program. If not, see
% <https://www.gnu.org/licenses/>.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

if isfield(inputStruct,'use_raw_data') && ~inputStruct.use_raw_data && isfield(inputStruct,'coincidences')
    inputStruct = rmfield(inputStruct, 'coincidences');
end

if nargin > 1 && ~isempty(varargin) && ~isempty(varargin{1})
    tyyppi = varargin{1};
else
    tyyppi = 0;
end

inputStruct.empty_weight = false;

% tStart = 0;
% tStart_iter = 0;


if tyyppi == 0
    disp('Preparing for reconstruction...')
end

% Create the class object
options = projectorClass(inputStruct);
% Check the algorithm/prior selection and print the selected settings (not done when only the operator is needed)
if tyyppi == 0 && options.param.errorChecking
    options.param = checkAlgorithmSelection(options.param);
end
if tyyppi == 0 && options.param.verbose > 0
    options.param = printReconstructionSettings(options.param);
end

if numel(options.param.partitions) > 1
    partitions = numel(options.param.partitions);
elseif isempty(options.param.partitions)
    partitions = 1;
else
    partitions = options.param.partitions;
end

RandProp = [];
ScatterProp = [];
if tyyppi < 2
    [options.param, RandProp, ScatterProp] = loadInputData(options.param);
elseif numel(varargin) > 2
    % The nested calls of the SSS scatter estimation (see below) do not load the data, so they are given the randoms and scatter
    % property flags of the load: the randoms are then processed exactly as in a single reconstruction
    RandProp = varargin{2};
    ScatterProp = varargin{3};
end

% Single scatter simulation (SSS) based PET scatter correction. The scatter
% sinogram is estimated with an iterative reconstruct -> simulate -> rescale
% procedure and then reconstructed normally with the estimate applied through
% the usual scatter correction machinery (additive during reconstruction or, with
% options.corrections_during_reconstruction = false or the algorithms without an
% additive term, as a precorrection subtracted from the data). The output of the
% estimation is always the scatter sinogram itself (stored in options.param.ScatterC),
% an additive term in counts.
if tyyppi < 2 && isfield(options.param, 'computePETScatter') && options.param.computePETScatter
    if options.param.verbose > 0
        disp('Computing the PET scatter estimate with the single scatter simulation (SSS)')
    end
    % The SSS option checks run always here, OMEGA_error_check runs them only with errorChecking on. The data is loaded
    % by now, i.e. list-mode, index-based and dynamic data is known
    sssCheckOptions(options.param);
    if options.param.scatter_correction
        warning('Both options.scatter_correction (external scatter data) and options.computePETScatter (SSS) are enabled. The SSS estimate will overwrite the additive scatter term.')
    end
    % The SSS estimate is in counts and always additive. With subtract_scatter = false it would be used as a multiplicative
    % factor of the data (corrVector)
    if ~options.param.subtract_scatter
        warning('options.subtract_scatter = false is not possible with the SSS scatter estimate (it is in counts, an additive term). Using options.subtract_scatter = true.')
    end
    options.param.subtract_scatter = true;
    % The attenuation image may still be a file path at this point: loadCorrections,
    % which normally loads it, only runs later. The scatter simulation samples its
    % scatter points from that image, so load and orient it first. The loader is
    % idempotent, so the later loadCorrections call leaves it alone.
    options.param = loadAttenuationImage(options.param);
    % The simulation needs the attenuation image in 1/mm. The conversion from 1/cm (options.attIncm) is made in loadCorrections,
    % which runs after this block, so make it here, the same as there (an attenuation image, divided by ten), and clear attIncm so
    % that loadCorrections of the nested and the final reconstruction does not divide the image a second time (the only other
    % thing loadCorrections does to a PET attenuation image is the single precision cast).
    if options.param.attIncm
        options.param.vaimennus = options.param.vaimennus ./ 10;
        options.param.attIncm = false;
    end
    % The estimate already includes the detector efficiency (measured units), so the nested and the final
    % reconstruction must not multiply it with the normalization (normalize_scatter), and it is not a measured scatter
    % sinogram that could be smoothed or variance reduced
    if options.param.normalize_scatter || options.param.scatter_smoothing || options.param.scatter_variance_reduction
        warning('options.normalize_scatter, options.scatter_smoothing and options.scatter_variance_reduction are ignored for the SSS scatter estimate.')
    end
    options.param.normalize_scatter = false;
    options.param.scatter_smoothing = false;
    options.param.scatter_variance_reduction = false;
    % Algorithms without an additive term and precorrection (options.ordinaryPoisson is false) apply the randoms options
    % (variance_reduction, randoms_smoothing) to the scatter data as well (applyScatterRandoms) unless the scatter property
    % flags say that it has been processed already. This is not done with the ordinary Poisson algorithms, for which
    % loadCorrections would reload the scatter data from file when the flags and the scatter_* options disagree
    sssChk = options.param;
    sssChk.scatter_correction = true;
    sssChk = convertOptions(sssChk);
    if ~sssChk.ordinaryPoisson
        ScatterProp.smoothing = true;
        ScatterProp.variance_reduction = true;
    end
    % The coordinates have to be in the natural plane order of the sinograms. With the subset types >= 8 and more than one subset
    % projectorClass permutes the axial coordinates into the subset order (options.index), but not the transaxial ones or the data,
    % which are permuted only later in this function (parseInputData), i.e. they are in the natural order here
    sssX = options.x;
    sssZ = options.z;
    if options.param.subset_type >= 8 && options.param.subsets > 1
        sssIndex = double(options.index(:));
        nPlanes = double(options.param.NSinos);
        if numel(sssIndex) ~= nPlanes || ~isequal(sort(sssIndex), (1 : nPlanes)') || mod(numel(sssZ), nPlanes) ~= 0
            error('The plane order of the subsets (options.subset_type >= 8) could not be undone for the SSS scatter estimate!')
        end
        sssZ = reshape(sssZ, [], nPlanes);
        sssZNatural = zeros(size(sssZ), 'like', sssZ);
        sssZNatural(:, sssIndex) = sssZ;
        sssZ = sssZNatural(:);
    end
    options.param.ScatterC = computePETScatterEstimate(options.param, sssX, sssZ, RandProp, ScatterProp);
    options.param.scatter_correction = true;
    % Prevent recursion into the scatter estimation for the final reconstruction
    options.param.computePETScatter = false;
    % Reconstruct with the scatter estimate applied per the user's correction
    % settings. tyyppi = 2 keeps the already-loaded measurement data.
    varargout = cell(1, max(nargout - 1, 0));
    [pz, varargout{:}] = reconstructions_main(options.param, 2, RandProp, ScatterProp);
    return
end

if options.param.L && options.param.MAP
    if ~isempty(options.param.a_L)
        if length(options.param.a_L(:)) < ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Weights vector options.param.a_L is too short, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        elseif length(options.param.a_L(:)) > ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Weights vector options.param.a_L is too large, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        end
    end
end
if (options.param.quad || options.param.FMH || options.param.L || options.param.weighted_mean || options.param.Huber || options.param.GGMRF) && options.param.MAP
    if ~isempty(options.param.weights)
        if length(options.param.weights(:)) < ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Weights vector is too short, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        elseif length(options.param.weights(:)) > ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Weights vector is too long, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        end
        if ~isinf(options.param.weights(ceil(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1)/2))))
            options.param.weights(ceil(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1)/2))) = Inf;
        end
    else
        options.param.empty_weight = true;
    end
end
if options.param.Huber && options.param.MAP
    if ~isempty(options.param.weights_huber)
        if length(options.param.weights_huber(:)) < ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Huber weights vector is too short, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        elseif length(options.param.weights_huber(:)) > ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Huber weights vector is too long, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        end
        if ~isinf(options.param.weights_huber(ceil(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1)/2))))
            options.param.weights_huber(ceil(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1)/2))) = Inf;
        end
    end
end
if options.param.FMH && options.param.MAP
    if ~isempty(options.param.fmh_weights)
        if options.param.Nz == 1 || options.param.Ndz == 0
            if length(options.param.fmh_weights(:)) < (4*(options.param.Ndx*2+1))
                error(['Weights vector options.param.fmh_weights is too short, needs to be [' num2str(options.param.Ndx*2+1) ', 4] in size'])
            elseif length(options.param.fmh_weights(:)) > (4*(options.param.Ndx*2+1))
                error(['Weights vector options.param.fmh_weights is too large, needs to be [' num2str(options.param.Ndx*2+1) ', 4] in size'])
            end
        else
            if length(options.param.fmh_weights(:)) < (13*(options.param.Ndx*2+1))
                error(['Weights vector options.param.fmh_weights is too short, needs to be [' num2str(options.param.Ndx*2+1) ', 13] in size'])
            elseif length(options.param.fmh_weights(:)) > (13*(options.param.Ndx*2+1))
                error(['Weights vector options.param.fmh_weights is too long, needs to be [' num2str(options.param.Ndx*2+1) ', 13] in size'])
            end
        end
    end
end
if options.param.weighted_mean && options.param.MAP
    if ~isempty(options.param.weighted_weights)
        if length(options.param.weighted_weights(:)) < ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Weights vector options.param.weighted_weights is too short, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        elseif length(options.param.weighted_weights(:)) > ((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))
            error(['Weights vector options.param.weighted_weights is too long, needs to be ' num2str(((options.param.Ndx*2+1) * (options.param.Ndy*2+1) * (options.param.Ndz*2+1))) ' in length'])
        end
        % The center element is not set to Inf (unlike weights/weights_huber): the weighted mean uses the user weights as such, including the center, and w_sum would become Inf
    end
end

if partitions == 1 && options.param.nLayers == 1
    if ~options.param.CT && ~options.param.SPECT && numel(options.param.SinM) ~= options.param.Ndist * options.param.Nang * options.param.TotSinos * options.param.TOF_bins_used && options.param.listmode == 0 && ~options.param.attenuation_phase
        error('The number of elements in the input data does not match the input number of angles, radial distances and total number of sinograms multiplied together!')
    end
end

linAlg = recNames(5);

if options.param.CT && ~iscell(options.param.SinM)
    sinMSizeCT = size(options.param.SinM);
end

if ~options.param.listmode
    % Load correction data
    [options.param] = loadCorrections(options.param, RandProp, ScatterProp);
else
    % list-mode does not support separate randoms (they are added into options.ScatterC or input as minus ones) or multiplicative
	% corrections. The subtracted scatter (options.scatter_correction) is the additive term of each event, see loadCorrections.
	% The internal randoms_correction flag is set again by loadCorrections once the additive term (options.SinDelayed) has been formed
    % options.param.normalization_correction = false;
    options.param.randoms_correction = false;
    options.param.additionalCorrection = false;
    [options.param] = loadCorrections(options.param, RandProp, ScatterProp);
end

% The CT versions of these algorithms use the transmission count-data model, they are not valid with linearized data
countAlgSelected = options.param.OSEM || options.param.ROSEM || options.param.OSL_OSEM || options.param.ROSEM_MAP ...
        || options.param.COSEM || options.param.ECOSEM || options.param.ACOSEM || options.param.OSL_COSEM > 0 || options.param.RAMLA || options.param.BSREM ...
        || options.param.RBI || options.param.OSL_RBI || options.param.DRAMA || options.param.PKMA || options.param.MRAMLA || options.param.MBSREM ...
        || options.param.SPS || options.param.SAGA;
% Transmission count (Poisson) model, the data is the intensity data and not the linearized one
ctCountModel = options.param.CT && countAlgSelected;
if options.param.CT && options.param.usingLinearizedData && countAlgSelected
    error('The CT versions of the statistical algorithms (OSEM, ROSEM, OSL-OSEM, ROSEM-MAP, COSEM, ECOSEM, ACOSEM, OSL-COSEM, RAMLA, BSREM, RBI, OSL-RBI, DRAMA, PKMA, MRAMLA, MBSREM, SPS, SAGA) need intensity (count) data, linearized data (options.usingLinearizedData = true) cannot be used with them. Use a linear algorithm, such as PDHG or CGLS, with linearized data')
end

% The default flat value is the maximum of the corrected data (after loadCorrections, as in Python): the scatter/randoms
% subtraction and the CT normalization precorrection are applied to the intensity data above
if options.param.CT && isfield(options.param,'flat') && numel(options.param.flat) > 1
    options.param.flat = max(options.param.flat(:));
end
if ~options.param.usingLinearizedData && options.param.CT && (~isfield(options.param,'flat') || isempty(options.param.flat) || options.param.flat == 0)
    if options.param.normalization_correction && ~iscell(options.param.SinM) && numel(options.param.normalization) > 1 ...
            && numel(options.param.normalization) == numel(options.param.SinM)
        % CT normalization (a gain of each measurement, the data is divided by it): the flat is the maximum of the normalized raw data
        warning('No flat value input! Using the maximum value of the normalized data, max(y ./ n), as the flat value. Alternatively, input the flat value into options.flat')
        normValid = options.param.normalization(:) > 0;
        if ~any(normValid)
            error('CT normalization has no positive values')
        end
        flatY = double(options.param.SinM(:));
        flatN = double(options.param.normalization(:));
        flatValue = max(flatY(normValid) ./ flatN(normValid));
    else
        warning('No flat value input! Using the maximum value as the flat value. Alternatively, input the flat value into options.flat')
        flatValue = max(options.param.SinM(:));
    end
    if options.param.useSingles
        options.param.flat = single(flatValue);
    else
        options.param.flat = double(flatValue);
    end
end
if options.param.CT && options.param.PWLS && (~isfield(options.param,'flat') || isempty(options.param.flat) || options.param.flat <= 0)
    error('PWLS needs the flat-field (I0) value of the raw data in options.flat!')
end

% CT corrections (e.g. scatter subtraction, normalization) are applied to the intensity data above, i.e. before the
% logarithm. Linearization and Parker weighting thus come after loadCorrections (same order as in Python).
if ~options.param.usingLinearizedData
    for kk = 1 : numel(linAlg)
        if options.param.CT && options.param.(linAlg{kk}) && ~options.param.largeDim
            options.param = linearizeData(options.param);
            break
        end
    end
end
if options.param.useParkerWeights
    % loadCorrections can vectorize SinM (file-loaded normalization), Parker weighting needs the original shape
    if exist('sinMSizeCT', 'var') && ~iscell(options.param.SinM) && prod(sinMSizeCT) == numel(options.param.SinM)
        options.param.SinM = reshape(options.param.SinM, sinMSizeCT);
    end
    options.param = ParkerWeights(options.param);
    % options.param.SinM = options.param.SinM .* w;
end

% Non-subtracted (multiplicative) scatter correction is applied through the general
% multiplicative correction vector (corrVector) for implementations 2/3. loadCorrections
% sets options.param.scatter = true exactly when scatter_correction is enabled with
% subtract_scatter false and a non-trivial ScatterC, leaving the (non-subtracted) scatter
% estimate in options.param.ScatterC. Merge it into corrVector here, elementwise with any
% user-supplied corrVector, BEFORE parseInputData (right below) permutes corrVector into
% subset order: ScatterC itself is never permuted into subset order anywhere, so this is
% the last point at which corrVector and ScatterC are guaranteed to still be in the same
% (original, non-subset) order. parseInputData then reorders the merged corrVector exactly
% as it reorders SinM.
if options.param.scatter
    hasCorrVector = options.param.additionalCorrection && isfield(options.param, 'corrVector') && numel(options.param.corrVector) > 1;
    if hasCorrVector
        if iscell(options.param.corrVector) || iscell(options.param.ScatterC)
            if iscell(options.param.corrVector)
                nCV = numel(options.param.corrVector);
            else
                nCV = 1;
            end
            if iscell(options.param.ScatterC)
                nSC = numel(options.param.ScatterC);
            else
                nSC = 1;
            end
            nMerged = max(nCV, nSC);
            mergedCorr = cell(nMerged, 1);
            for kk = 1 : nMerged
                if iscell(options.param.corrVector)
                    cv = options.param.corrVector{min(kk, nCV)};
                else
                    cv = options.param.corrVector;
                end
                if iscell(options.param.ScatterC)
                    sc = options.param.ScatterC{min(kk, nSC)};
                else
                    sc = options.param.ScatterC;
                end
                % Flatten both operands before the elementwise multiplication: cv and sc
                % need not share the same shape (only the same number of elements), and a
                % shape mismatch here would otherwise error obscurely (or silently
                % broadcast) instead of with a clear message.
                cv = single(full(cv(:)));
                sc = single(full(sc(:)));
                if numel(cv) ~= numel(sc)
                    error('options.corrVector (size %d) and options.ScatterC (size %d) must have the same number of elements to be merged into a single multiplicative correction vector!', numel(cv), numel(sc));
                end
                mergedCorr{kk} = cv .* sc;
            end
            options.param.corrVector = mergedCorr;
        else
            cv = single(full(options.param.corrVector(:)));
            sc = single(full(options.param.ScatterC(:)));
            if numel(cv) ~= numel(sc)
                error('options.corrVector (size %d) and options.ScatterC (size %d) must have the same number of elements to be merged into a single multiplicative correction vector!', numel(cv), numel(sc));
            end
            options.param.corrVector = cv .* sc;
        end
    else
        options.param.corrVector = options.param.ScatterC;
    end
    options.param.additionalCorrection = true;
    % The non-subtracted scatter estimate has now been folded into corrVector (applied
    % via additionalCorrection, independent of scatter_correction/randoms_correction --
    % see libHeader.h/mfunctions.h: inputScalars.scatter = options.additionalCorrection).
    % Clear scatter_correction so that the SinDelayed-fallback check below (and the
    % analogous check in computeImplementation23.m) does not think a (nonexistent, since
    % this is the non-subtracted/multiplicative case) SinDelayed randoms/scatter array
    % still needs to be supplied -- mirrors the pattern loadCorrections.m already uses
    % once scatter has been absorbed elsewhere (e.g. lines ~762, 770, 987, 999, 1013,
    % 1026, 1088).
    options.param.scatter_correction = false;
end

% Offset-detector FDK: the redundancy weights are applied before the ramp filtering and the missing side of the detector is completed with
% virtual rows (conjugate completion). This changes SinM, the detector centre and nRowsD (and the offset correction is switched off for the
% library call), so it is done after the geometry is final and before anything that depends on nRowsD. Restored after the reconstruction.
offsetFDKState = [];
if options.param.CT && options.param.FDK && options.param.offsetCorrection
    [options, offsetFDKState] = offsetFDKPreprocess(options);
end

options.param = parseInputData(options.param, options.index);

% The sensitivity image of list-mode PET data is computed over all detector pairs, but the measurement-based attenuation has one
% value for each measurement (event), i.e. it would be indexed past its end. This is checked here and not in OMEGA_error_check,
% because parseInputData above switches CT_attenuation to true if the attenuation data has the size of the reconstructed image
if ~options.param.CT && ~options.param.SPECT && (options.param.useIndexBasedReconstruction || options.param.listmode) ...
        && options.param.compute_sensitivity_image && options.param.attenuation_correction && ~options.param.CT_attenuation
    error(['List-mode reconstruction cannot compute the sensitivity image with measurement-based attenuation (CT_attenuation = false). ' ...
        'Use an attenuation image (CT_attenuation = true) or disable the computation of the sensitivity image (compute_sensitivity_image = false).'])
end

% Remove negative values
if ~options.param.CT && (~options.param.LSQR && ~options.param.CGLS)
    if iscell(options.param.SinM)
        for llo = 1 : partitions
            options.param.SinM{llo}(options.param.SinM{llo} < 0) = 0;
        end
    else
        options.param.SinM(options.param.SinM < 0) = 0;
    end
end
if options.param.FDK
    options.param.precondTypeMeas(2) = true;
end
% Perform various prepass steps, if necessary
% These include computing weights, and loading anatomic reference images
[options.param] = prepass_phase(options.param, options.param.dz, options.param.dx, options.param.dy);

%%

% Compute the reconstructions
disp('Starting image reconstruction')

% Implementations 1, 4 and 5
if ismember(options.param.implementation, [1, 4, 5])

    if options.param.implementation == 4 && ~ismember(options.param.projector_type, [1 11 6])
        error('Selected projector type is not supported with CPU implementation!')
    end

    if options.param.OSEM || options.param.ECOSEM || options.param.ROSEM || options.param.RBI || options.param.OSL_RBI || options.param.DRAMA || ...
            options.param.OSL_OSEM || options.param.ROSEM_MAP
        noSensIm = false;
    else
        noSensIm = true;
    end

    % As in implementation 2, voxels outside the backprojection mask are zeroed in the initial image. Otherwise the initial
    % values outside the mask enter the first forward projections although the backprojection never updates those voxels.
    if options.param.useMaskBP && ~options.param.FDK && ~options.param.largeDim && options.param.nMultiVolumes == 0 && ...
            isfield(options.param, 'maskBP') && (iscell(options.param.maskBP) || numel(options.param.maskBP) > 1)
        maskX0 = options.param.maskBP;
        if iscell(maskX0)
            maskX0 = maskX0{1};
        end
        maskX0 = maskX0(:) ~= 0;
        nXYX0 = double(options.param.Nx(1)) * double(options.param.Ny(1));
        nVoxX0 = nXYX0 * double(options.param.Nz(1));
        if numel(maskX0) == nXYX0
            maskX0 = repmat(maskX0, double(options.param.Nz(1)), 1);
        end
        if numel(maskX0) == nVoxX0 && numel(options.param.x0) == nVoxX0
            options.param.x0(~reshape(maskX0, size(options.param.x0))) = 0;
        end
        clear maskX0 nXYX0 nVoxX0
    end

    im_vectors = form_image_vectors(options.param, options.param.N, noSensIm);

    % For list-mode data the Poisson gradient is BP(y / ybar) - D, so these algorithms always need the sensitivity image D
    if (options.param.RBI || options.param.OSL_RBI || options.param.COSEM || options.param.ACOSEM || options.param.OSL_COSEM > 0 || options.param.ECOSEM || (options.param.precondTypeImage(1) || options.param.precondTypeImage(2) || options.param.precondTypeImage(3))) ...
            || (options.param.listmode > 0 && (options.param.RAMLA || options.param.MRAMLA || options.param.BSREM || options.param.MBSREM || options.param.PKMA || options.param.SPS || options.param.DRAMA))
        computeD = true;
    else
        computeD = false;
    end

    if (options.param.precondTypeMeas(1))
        computeM = true;
    else
        computeM = false;
    end
    requestedSensitivityImage = options.param.compute_sensitivity_image;
    frameSpecificSPECTSensitivity = requestedSensitivityImage && options.param.listmode > 0 && options.param.SPECT;

    if (options.param.PDHG || options.param.PDHGKL || options.param.PDHGL1 || options.param.PDDY)
        options.param.CPType = true;
    else
        options.param.CPType = false;
    end
    if options.param.storeFP
        % As in implementations 2 and 3, the raw forward projections (before the randoms/scatter and the algorithm-specific
        % steps) are stored for each (timestep, iteration, subset), frame-major:
        % fp{(llo - 1) * Niter * subsets + (iter - 1) * subsets + osa_iter}
        fp = cell(partitions * options.param.Niter * options.param.subsets, 1);
    end
    if options.param.PDAdaptiveType == 1
        options.param.alphaCP = ones(options.param.nMultiVolumes + 1, 1, options.param.cType);
    end

    % Loop through all time steps
    for llo = 1 : partitions
        options.timestep = llo;
        if iscell(options.param.SinM)
            Sino = options.param.SinM{llo};
        else
            Sino = options.param.SinM;
        end
        %         koko = numel(Sino);
        %         TOFSize = koko / options.param.TOF_bins;
        if options.param.additionalCorrection
            if iscell(options.param.corrVector)
                if length(options.param.corrVector) > 1
                    corrVector = cast(options.param.corrVector{llo}, options.param.cType);
                else
                    corrVector = cast(options.param.corrVector{1}, options.param.cType);
                end
            else
                corrVector = cast(options.param.corrVector, options.param.cType);
            end
        else
            if options.param.implementation == 1 || (options.param.implementation == 4 && ~options.param.useSingles)
                corrVector = 0;
            else
                corrVector = single(0);
            end
        end
        if options.param.randoms_correction
            if iscell(options.param.SinDelayed)
                SinD = cast(options.param.SinDelayed{llo}, options.param.cType);
            else
                SinD = cast(options.param.SinDelayed, options.param.cType);
                options.param = rmfield(options.param, 'SinDelayed');
            end
            SinD = SinD(:);
        else
            SinD = cast([], options.param.cType);
        end

        Sino = Sino(:);

        if issparse(Sino)
            Sino = (full(Sino));
        end
        Sino = cast(Sino, options.param.cType);
        if options.param.normalization_correction
            options.param.normalization = cast(options.param.normalization, options.param.cType);
        end

        if llo > 1
            im_vectors = form_image_vectors(options.param, options.param.N, noSensIm, llo, im_vectors);
        end

        if (options.param.MBSREM || options.param.MRAMLA || options.param.SPS || options.param.precondTypeImage(7))
            if options.param.randoms_correction && ~options.param.CT && (options.param.MBSREM || options.param.MRAMLA || options.param.SPS)
                allTrue = SinD > 0;
            else
                allTrue = false;
            end
            if ((options.param.precondTypeImage(7) || options.param.SPS) || (~options.param.CT && ((options.param.randoms_correction && ~all(allTrue)) || options.param.randoms_correction == 0)))
                recApu = cell(options.param.nMultiVolumes + 1, 1);
                for ii = 1 : options.param.nMultiVolumes + 1
                    recApu{ii} = ones(options.param.N(ii), 1, options.param.cType);
                end
                % E = A * 1 (the forward projections of ones are accumulated from zero)
                E = zeros(numel(Sino), 1, options.param.cType);
                % Sino is in subset order; splitMeas applied to the element indices gives the positions of subset ll
                % in the same layout as the subset forward projection (handles TOF, projector type 6 and the subsets == 1 case)
                measInd = (1 : numel(Sino))';
                for ll = 1 : options.param.subsets
                    indE = splitMeas(options.param, measInd, options.nMeas, ll);
                    if options.param.implementation == 1
                        A = formMatrix(options, ll);
                        E(indE) = E(indE) + A' * recApu{1};
                    else
                        E(indE) = E(indE) + forwardProject(options, recApu, ll, corrVector);
                    end
                end
                if (~options.param.CT && ((options.param.randoms_correction && ~all(allTrue)) || options.param.randoms_correction == 0) && (options.param.MBSREM || options.param.MRAMLA || options.param.SPS))
                    if (options.param.verbose >= 3)
                        disp("Computing epsilon value for MBSREM/MRAMLA");
                    end
                    options.param.epsilon_mramla = MBSREM_epsilon(Sino, options.param.epps, options.param.randoms_correction, SinD, E, options.param.TOF, options.param.TOF_bins, options.param.CT, ...
                        isfield(options.param, 'randomsTOF') && options.param.randomsTOF);
                    if (options.param.verbose >= 3)
                        disp("Epsilon value for MBSREM/MRAMLA computed");
                    end
                end
                if (options.param.precondTypeImage(7) || options.param.SPS)
                    if (options.param.verbose >= 3)
                        disp("Starting computation of dP for preconditioner type 6");
                    end
                    % E = A * 1 (unscaled) is turned into the curvature-weighted dP in computeCurvatureDP. The reference image of
                    % the CT count model is the initial image the reconstruction starts from
                    options.param.dP = computeCurvatureDP(options, E, Sino, SinD, corrVector, im_vectors.recApu, ctCountModel, true);
                    if (options.param.verbose >= 3)
                        disp("dP computation finished");
                    end
                end
                if options.param.implementation == 1
                    clear A
                end
            end
        end


        if llo == 1 || frameSpecificSPECTSensitivity
            % Compute sensitivity image for the whole measurement domain
            if frameSpecificSPECTSensitivity
                options.param.compute_sensitivity_image = true;
            end
            % List-mode sensitivity image with implementation 4: the backprojection over all detector pairs is computed ONCE (the
            % projector enumerates the pairs, see backwardProjection.m) and scaled as in the native implementation 2
            % (reconstructionAF.h): S = max(BP_pairs(1), epps), D = S / subsets and the per-subset sensitivity image
            % Summ = S / subsets + epps
            listModeSens = options.param.implementation == 4 && options.param.listmode > 0 && options.param.compute_sensitivity_image ...
                && ~options.param.CT && ~options.param.SPECT;
            options.param.listmodeSensitivityBackprojection = options.param.compute_sensitivity_image;
            if listModeSens
                if (options.param.verbose >= 3)
                    disp("Starting computation of the list-mode sensitivity image (D)");
                end
                psf = options.param.use_psf;
                options.param.use_psf = false;
                % The input is not read, the projector backprojects a one for every detector pair. Subset 0 = all subsets at once
                sensFull = backwardProject(options, ones(1, 1, options.param.cType), 0, corrVector);
                options.param.use_psf = psf;
                [sensD, sensSumm] = listModeSensitivityScale(sensFull, options.param, options.param.subsets);
                if computeD
                    options.param.D = sensD;
                end
                if ~noSensIm
                    if iscell(sensSumm)
                        for ii = 1 : numel(sensSumm)
                            im_vectors.Sens{ii} = repmat(sensSumm{ii}, 1, options.param.subsets);
                        end
                    else
                        im_vectors.Sens = repmat(sensSumm, 1, options.param.subsets);
                    end
                    noSensIm = 1;
                end
                options.param.compute_sensitivity_image = false;
                if (options.param.verbose >= 3)
                    disp("Sensitivity image D computed");
                end
            elseif (computeD || options.param.compute_sensitivity_image)
                if (options.param.verbose >= 3)
                    disp("Starting computation of sensitivity image (D)");
                end
                % Accumulate the backprojections of ones over the subsets (start from zero, the zero voxels are set to one below)
                options.param.D = zeros(options.param.N(1), 1, options.param.cType);
                psf = options.param.use_psf;
                options.param.use_psf = false;
                if frameSpecificSPECTSensitivity
                    % Sensitivity is over full detector views and is already
                    % weighted for this timeframe; do not repeat it per event subset.
                    options.param.D = options.param.D + backwardProject(options, ...
                        ones(1, 1, options.param.cType), 0, corrVector);
                else
                    for ll = 1 : options.param.subsets
                        oneInput = ones(options.nMeasSubset(ll), 1, options.param.cType);
                        if options.param.implementation == 1 && options.param.nMultiVolumes == 0
                            A = formMatrix(options, ll);
                            apu = A * oneInput;
                            options.param.D = options.param.D + apu;
                        else
                            options.param.D = options.param.D + backwardProject(options, oneInput, ll, corrVector);
                        end
                    end
                end
                options.param.use_psf = psf;
                if options.param.use_psf
                    options.param.D = computeConvolution(options.param.D, options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                end
                if iscell(options.param.D)
                    for ii = 1 : options.param.nMultiVolumes + 1
                        if (options.param.subsets > 1)
                            options.param.D{ii} = options.param.D{ii} ./ (options.param.subsets);
                        end
                        options.param.D{ii}(options.param.D{ii} == 0) = 1;
                    end
                else
                    if (options.param.subsets > 1)
                        options.param.D = options.param.D ./ (options.param.subsets);
                    end
                    options.param.D(options.param.D == 0) = 1;
                end
                if options.param.compute_sensitivity_image && ~computeD
                    im_vectors.Sens = repmat(options.param.D, 1, options.param.subsets);
                    options.param = rmfield(options.param, 'D');
                    noSensIm = 1;
                end
                if options.param.compute_sensitivity_image
                    options.param.compute_sensitivity_image = false;
                end
                if (options.param.verbose >= 3)
                    disp("Sensitivity image D computed");
                end
            end
            options.param.listmodeSensitivityBackprojection = false;
            % Compute the measurement sensitivity image for each subset
            if (computeM && llo == 1)
                if (options.param.verbose >= 3)
                    disp("Starting computation of measurement sensitivity image (M)");
                end
                options.param.M = cell(options.param.subsets, 1);
                oneInput = cell(options.param.nMultiVolumes + 1, 1);
                for ii = 1 : options.param.nMultiVolumes + 1
                    oneInput{ii} = ones(options.param.N(ii), 1, options.param.cType);
                end
                for ll = 1 : options.param.subsets
                    if options.param.implementation == 1
                        if options.param.use_psf
                            oneInput{1} = computeConvolution(oneInput{1}, options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                        end
                        A = formMatrix(options, ll);
                        options.param.M{ll} = A' * oneInput{1};
                    else
                        options.param.M{ll} = forwardProject(options, oneInput, ll, corrVector);
                    end
                    options.param.M{ll}(options.param.M{ll} == 0) = 1;
                end
                if (options.param.verbose >= 3)
                    disp("M computation finished");
                end
            end
            % Use power method to compute the tau value, if necessary
            % Filtering-based preconditioners (measurement filter precondTypeMeas(2) or image filter precondTypeImage(6)) that
            % are switched off after options.filteringIterations sub-iterations need a second step size without the filter
            filterStep = options.param.filteringIterations > 0 && (options.param.precondTypeMeas(2) || options.param.precondTypeImage(6)) ...
                && options.param.filteringIterations < options.param.subsets * options.param.Niter;
            if ((options.param.CPType || options.param.FISTA || options.param.FISTAL1) && (isempty(options.param.tauCP) || options.param.tauCP(1) == 0))
                s = powerMethod(options);
                options.param.LCP = s;
                if filterStep
                    % The second power method is computed without the filter. If both filters are used, only the
                    % measurement filter is switched off (as in the native code)
                    if options.param.precondTypeMeas(2)
                        options.param.precondTypeMeas(2) = false;
                        s2 = powerMethod(options);
                        options.param.precondTypeMeas(2) = true;
                    else
                        options.param.precondTypeImage(6) = false;
                        s2 = powerMethod(options);
                        options.param.precondTypeImage(6) = true;
                    end
                    options.param.LCP2 = s2;
                end
                options.param.sigmaCP = ones(size(s), options.param.cType);
                % The proximal TV and TGV priors are a part of the linear operator of PDHG, with their own dual step size
                % (sigma2CP). The primal step size thus has to fulfill tau * (sigma * ||A||^2 + sigma2 * ||D||^2) <= 1, where
                % D is the operator of the prior: ||D||^2 <= 12 for the 3D gradient and <= 16 for the TGV operator. Condat-Vu
                % step condition with an explicit prior gradient for the PDHG family: 1 / tau >= sigma * L_A + beta * L_R / 2,
                % where L_R is the curvature bound of the separable priors (priors without a known bound add nothing). FISTA
                % and FISTAL1 take no prior term. The prior is applied to the main volume only
                proxPriorNorm = 0;
                if options.param.CPType && options.param.TGV
                    proxPriorNorm = 16;
                elseif options.param.CPType && options.param.ProxTV
                    proxPriorNorm = 12;
                end
                smoothPriorTerm = 0;
                if options.param.beta > 0 && options.param.CPType
                    [kappa, unboundedPrior] = separablePriorCurvature(options.param);
                    if ~unboundedPrior && kappa > 0
                        smoothPriorTerm = 0.5 * options.param.beta * kappa;
                    end
                end
                if options.param.verbose >= 2 && smoothPriorTerm > 0
                    disp(['Prior curvature term added to the primal step: ' num2str(smoothPriorTerm)])
                end
                priorTerm = zeros(size(s), options.param.cType);
                priorTerm(1) = options.param.sigma2CP(1) * proxPriorNorm + smoothPriorTerm;
                options.param.tauCP = 1 ./ (options.param.sigmaCP .* s + priorTerm);
                if filterStep
                    % tauCP2 is used by the image filter switch (computeOSEstimates) and tauCPFilt by the measurement
                    % filter switch (computeForwardStep)
                    options.param.tauCP2 = 1 ./ (options.param.sigmaCP .* s2 + priorTerm);
                    if options.param.precondTypeMeas(2)
                        options.param.tauCPFilt = options.param.tauCP2;
                    end
                end
            end
            if (options.param.verbose >= 2 && (options.param.CPType || options.param.FISTA || options.param.FISTAL1))
                if filterStep && options.param.precondTypeMeas(2)
                    disp(['Primal step size (tau) is ' num2str(options.param.tauCP(1)) ' with filtering']);
                    disp(['Primal step size (tau) is ' num2str(options.param.tauCPFilt(1)) ' without filtering']);
                elseif filterStep
                    disp(['Primal step size (tau) is ' num2str(options.param.tauCP(1)) ' with filtering']);
                    disp(['Primal step size (tau) is ' num2str(options.param.tauCP2(1)) ' without filtering']);
                else
                    disp(['Primal step size (tau) is ' num2str(options.param.tauCP(1))]);
                end
                disp(['Dual step size (sigma) is ' num2str(options.param.sigmaCP(1))]);
            end
        end

        %%
        for iter = 1 : options.param.Niter
            % if (options.param.save_iter || numel(options.param.saveNIter) > 0)
            % curIter = iter;

            % Refresh of the curvature preconditioner (type 6 / SPS) of the CT count model with the current estimate as the
            % reference image, at the start of iterations 2, ..., options.curvatureRefresh + 1. E (= A * 1) of this time step
            % is still the unscaled one of the setup above
            if ctCountModel && (options.param.precondTypeImage(7) || options.param.SPS) && ~options.param.largeDim ...
                    && iter >= 2 && iter - 1 <= options.param.curvatureRefresh
                if options.param.verbose > 0
                    disp(['Refreshing the curvature preconditioner (iteration ' num2str(iter) ')'])
                end
                options.param.dP = computeCurvatureDP(options, E, Sino, SinD, corrVector, im_vectors.recApu, ctCountModel, false);
            end

            for osa_iter = 1 : options.param.subsets
                if (~options.param.LSQR && ~options.param.CGLS) || iter == 1
                    [uu, rand] = splitMeas(options.param, Sino, options.nMeas, osa_iter, SinD);
                end
                [im_vectors, uu, options] = initializationStep(options, uu, im_vectors, options.nMeasSubset(osa_iter), iter, osa_iter, corrVector);
                if options.param.verbose > 1
                    disp('Starting forward projection')
                end
                if options.param.implementation == 1
                    if options.param.subsets > 1 || iter == 1
                        if options.param.subsets > 1
                            A = formMatrix(options, osa_iter, 1, corrVector);
                        else
                            A = formMatrix(options, 0, 1, corrVector);
                        end
                    end
                    if iscell(im_vectors.recApu)
                        if options.param.use_psf
                            apu = computeConvolution(im_vectors.recApu{1}, options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                            outputFP = A' * apu;
                            clear apu
                        else
                            outputFP = A' * im_vectors.recApu{1};
                        end
                    else
                        if options.param.use_psf
                            apu = computeConvolution(im_vectors.recApu, options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                            outputFP = A' * apu;
                            clear apu
                        else
                            outputFP = A' * im_vectors.recApu;
                        end
                    end
                else
                    outputFP = forwardProject(options, im_vectors.recApu, osa_iter, corrVector);
                end
                if options.param.verbose > 1
                    disp('Forward projection complete')
                end
                % The type 6 forward projection is clamped to epps before it is stored and used by any algorithm, as in
                % reconstructionAF.h
                if options.param.projector_type == 6
                    outputFP(outputFP < options.param.epps) = options.param.epps;
                end
                % if options.param.listmode
                %    if iter == 1 && osa_iter == 1
                %       lor_a = lor_pixel_count_prepass(options.param, false);
                %       for lla = 1 : subsets
                %          summa(lla) = uint64(sum(lor_a(pituus(osa_iter)*koko+1:pituus(osa_iter + 1)*kerroin)));
                %       end
                %    end
                % end
                % The raw forward projection is stored before the randoms/scatter and the algorithm-specific steps (as in the
                % native code). With one subset or subset types >= 8 it is stored as nRowsD x nColsD x (projections * TOF bins),
                % as in implementation 2
                if options.param.storeFP
                    fpIdx = (llo - 1) * options.param.Niter * options.param.subsets + (iter - 1) * options.param.subsets + osa_iter;
                    if (options.param.subsets == 1 || options.param.subset_type >= 8) && options.param.listmode == 0
                        fp{fpIdx} = reshape(outputFP, options.param.nRowsD, options.param.nColsD, []);
                    else
                        fp{fpIdx} = outputFP;
                    end
                end
                [outputFP, options.param, im_vectors, uu] = computeForwardStep(options.param, uu, outputFP, osa_iter, iter, options.nMeasSubset(osa_iter), 1, im_vectors, rand);
                CTOSEMBranch = options.param.CT && (options.param.ACOSEM || options.param.OSL_COSEM > 0 || options.param.OSEM || options.param.COSEM || options.param.ECOSEM || ...
                        options.param.ROSEM || options.param.OSL_OSEM || options.param.ROSEM_MAP);
                if CTOSEMBranch
                    % The sensitivity image of the CT OSEM-type methods is the backprojection of the subset data (with
                    % randoms/scatter of y * exp(-FP) / (exp(-FP) + r)) and it is specific to each subset, as in the native code.
                    % With randoms/scatter it changes every sub-iteration. Without them it is computed on the first iteration and
                    % stored for each subset (saveSens), or recomputed every sub-iteration when only one sensitivity image is
                    % kept (~saveSens)
                    noSensIm = 1;
                    if (options.param.randoms_correction)
                        OSEMapu = (uu .* outputFP) ./ (outputFP + rand);
                    elseif (iter == 1  || ~options.param.saveSens)
                        OSEMapu = uu;
                    end
                    if (options.param.randoms_correction || iter == 1 || ~options.param.saveSens)

                        if options.param.implementation == 1 && options.param.nMultiVolumes == 0
                            if ~options.param.saveSens
                                im_vectors.Sens = A * OSEMapu;
                                if options.param.use_psf
                                    im_vectors.Sens = computeConvolution(im_vectors.Sens, options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                                end
                                im_vectors.Sens(im_vectors.Sens < options.param.epps, 1) = options.param.epps;
                            else
                                im_vectors.Sens(:,osa_iter) = A * OSEMapu;
                                if options.param.use_psf
                                    im_vectors.Sens(:,osa_iter) = computeConvolution(im_vectors.Sens(:,osa_iter), options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                                end
                                im_vectors.Sens(im_vectors.Sens(:,osa_iter) < options.param.epps, osa_iter) = options.param.epps;
                            end
                        else
                            im_vectors.rhs = backwardProject(options, OSEMapu, osa_iter, corrVector);
                            if ~options.param.saveSens || options.param.randoms_correction
                                im_vectors.Sens = im_vectors.rhs;
                                if iscell(im_vectors.rhs)
                                    for ii = 1 : options.param.nMultiVolumes + 1
                                        im_vectors.Sens{ii}(im_vectors.Sens{ii}(:,1) < options.param.epps, 1) = options.param.epps;
                                    end
                                else
                                    im_vectors.Sens(im_vectors.Sens < options.param.epps, 1) = options.param.epps;
                                end
                            else
                                if iscell(im_vectors.rhs)
                                    for ii = 1 : options.param.nMultiVolumes + 1
                                        im_vectors.Sens{ii}(:,osa_iter) = im_vectors.rhs{ii};
                                        im_vectors.Sens{ii}(im_vectors.Sens{ii}(:,osa_iter) < options.param.epps, osa_iter) = options.param.epps;
                                    end
                                else
                                    im_vectors.Sens(:,osa_iter) = im_vectors.rhs;
                                    im_vectors.Sens(im_vectors.Sens(:,osa_iter) < options.param.epps, osa_iter) = options.param.epps;
                                end
                            end
                        end
                    end
                end
                if noSensIm
                    if options.param.implementation == 1 && options.param.nMultiVolumes == 0
                        im_vectors.rhs = A * outputFP;
                        if options.param.use_psf
                            im_vectors.rhs = computeConvolution(im_vectors.rhs, options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                        end
                    else
                        im_vectors.rhs = backwardProject(options, outputFP, osa_iter, corrVector);
                    end
                    % With a PSF the blurred backprojections are not exactly zero in voxels without sensitivity, and the ratio of
                    % two such values is meaningless (the native code uses the same guard for the methods that store the
                    % sensitivity image)
                    if CTOSEMBranch && options.param.use_psf && (options.param.OSEM || options.param.ROSEM || options.param.OSL_OSEM || options.param.ROSEM_MAP || options.param.ECOSEM)
                        [im_vectors.Sens, im_vectors.rhs] = guardCTOSEMSensitivity(im_vectors.Sens, im_vectors.rhs, osa_iter, options.param.epps);
                    end
                else
                    if options.param.implementation == 1 && options.param.nMultiVolumes == 0
                        im_vectors.rhs = A * outputFP;
                        if options.param.use_psf
                            im_vectors.rhs = computeConvolution(im_vectors.rhs, options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                        end
                        if ~options.param.saveSens
                            im_vectors.Sens(:,1) = sum(A, 2);
                            if options.param.use_psf
                                im_vectors.Sens(:,1) = computeConvolution(im_vectors.Sens(:,1), options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                            end
                            im_vectors.Sens(im_vectors.Sens(:,1) < options.param.epps, 1) = options.param.epps;
                        else
                            im_vectors.Sens(:,osa_iter) = sum(A, 2);
                            if options.param.use_psf
                                im_vectors.Sens(:,osa_iter) = computeConvolution(im_vectors.Sens(:,osa_iter), options.param, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), options.param.gaussK);
                            end
                            im_vectors.Sens(im_vectors.Sens(:,osa_iter) < options.param.epps, osa_iter) = options.param.epps;
                        end
                    else
                        if ~options.param.saveSens
                            [im_vectors.rhs, im_vectors.Sens] = backwardProject(options, outputFP, osa_iter, corrVector);
                            if iscell(im_vectors.Sens)
                                for ii = 1 : options.param.nMultiVolumes + 1
                                    im_vectors.Sens{ii}(im_vectors.Sens{ii} < options.param.epps, 1) = options.param.epps;
                                end
                            else
                                im_vectors.Sens(im_vectors.Sens < options.param.epps, 1) = options.param.epps;
                            end
                        else
                            [im_vectors.rhs, Summ] = backwardProject(options, outputFP, osa_iter, corrVector);
                            if iscell(Summ)
                                for ii = 1 : options.param.nMultiVolumes + 1
                                    Summ{ii}(Summ{ii} < options.param.epps, 1) = options.param.epps;
                                    im_vectors.Sens{ii}(:, osa_iter) = Summ{ii};
                                end
                            else
                                Summ(Summ < options.param.epps, 1) = options.param.epps;
                                im_vectors.Sens(:, osa_iter) = Summ;
                            end
                        end
                    end
                end
                if options.param.subsets > 1
                    clear A
                end
                [im_vectors, options] = computeOSEstimates(im_vectors, options, iter, osa_iter, uu, corrVector, rand);
                if options.param.verbose > 0 && options.param.subsets > 1
                    disp(['Sub-iteration ' num2str(osa_iter) ' completed'])
                end
            end
            im_vectors = init_next_iter(im_vectors, options.param, iter, llo);
            if options.param.use_psf && options.param.deblurring
                im_vectors = computeDeblur(im_vectors, options.param, iter, options.param.gaussK, options.param.Nx(1), options.param.Ny(1), options.param.Nz(1), llo);
            end
        end
        if partitions > 1 && options.param.verbose > 0
            disp(['Reconstructions for timestep ' num2str(llo) ' completed'])
        end
        if options.param.saveSens
            noSensIm = true;
        end
    end
    im_vectors = reshape_vectors(im_vectors, options.param);
    pz = images_to_cell(im_vectors);
    %% Implementation 2
    % OpenCL matrix free
    % Uses ArrayFire libraries
    % Only C++ code (no pure MATLAB implementation)
    % Supports all features as implementation 1 except for NLM
elseif ismember(options.param.implementation, [2, 3])
    %%

    options.param = double_to_single(options.param);
    % if partitions == 1
    % end
    if options.param.additionalCorrection
        if iscell(options.param.corrVector)
            % Always flatten a per-timestep cell corrVector into a single concatenated array
            % (matching how SinM is cell2mat'd below), regardless of whether the individual
            % cells are already single -- previously the cell2mat step was skipped whenever
            % the cells were already single, leaving corrVector as a cell (which the MEX does
            % not accept).
            for kk = 1 : length(options.param.corrVector)
                if ~isa(options.param.corrVector{kk}, 'single')
                    options.param.corrVector{kk} = single(full(options.param.corrVector{kk}));
                end
            end
            % Flatten each per-timestep frame to a column vector BEFORE concatenation. When
            % subsets == 1 (or largeDim), parseInputData never runs its per-partition
            % reordering loop, so a cell entry can still be a multi-dimensional
            % (Ndist x Nang x NSinos(x TOF_bins)) array here. cell2mat on a 1xNt cell of
            % such arrays concatenates along dimension 2 instead of stacking whole frames,
            % which interleaves frames instead of keeping each one contiguous (the C++ side
            % offsets frame-concatenated data by cumulative pituus boundaries). Use vertical
            % concatenation because dynamic frames can have different lengths.
            corrFrames = cellfun(@(x) x(:), options.param.corrVector, 'UniformOutput', false);
            options.param.corrVector = vertcat(corrFrames{:});
        elseif ~isa(options.param.corrVector, 'single')
            options.param.corrVector = single(options.param.corrVector);
        end
    else
        options.param.corrVector = single(0);
    end
    if ~options.param.largeDim
        if iscell(options.param.SinM) && issparse(options.param.SinM{1})
            for kk = 1 : length(options.param.SinM)
                options.param.SinM{kk} = single(full(options.param.SinM{kk}));
            end
        elseif issparse(options.param.SinM)
            options.param.SinM = single(full(options.param.SinM));
        end
        if iscell(options.param.SinM)
            % Flatten each frame and concatenate along the measurement dimension.
            % Frame sizes may differ for dynamic projection data. See the corrVector flattening above: each per-timestep
            % cell must be columnized before concatenation so that frames are stacked contiguously in memory (frame 1
            % fully, then frame 2, ...) rather than concatenated along dimension 2, which is what a 1xNt cell of
            % multi-dimensional per-frame arrays would otherwise do (this is the subsets == 1 path, where parseInputData's
            % per-partition loop, which already flattens each frame, never runs).
            sinogramFrames = cellfun(@(x) x(:), options.param.SinM, 'UniformOutput', false);
            options.param.SinM = vertcat(sinogramFrames{:});
        end
        if ~isa(options.param.SinM, 'single') && (options.param.loadTOF || ~(isa(options.param.SinM, 'uint16') || isa(options.param.SinM, 'uint8')))
            options.param.SinM = single(options.param.SinM);
        end
        if (options.param.randoms_correction || options.param.scatter_correction) && options.param.corrections_during_reconstruction
            options.param.randSize = uint64(diff(options.nMeas));
            if iscell(options.param.SinDelayed) && issparse(options.param.SinDelayed{1})
                for kk = 1 : length(options.param.SinDelayed)
                    options.param.SinDelayed{kk} = single(full(options.param.SinDelayed{kk}));
                end
            end
            if iscell(options.param.SinDelayed) && ~isa(options.param.SinDelayed{1}, 'single')
                for kk = 1 : length(options.param.SinDelayed)
                    options.param.SinDelayed{kk} = single(options.param.SinDelayed{kk});
                end
            elseif ~iscell(options.param.SinDelayed)
                if ~isa(options.param.SinDelayed, 'single')
                    options.param.SinDelayed = single(options.param.SinDelayed);
                end
            end
        else
            options.param.randSize = uint64(1);
            options.param.SinDelayed = single(0);
        end
    end
    if ~isfield(options.param, 'normalization')
        options.param.normalization = single(0);
    end
    options.param.scatter = options.param.additionalCorrection;
    [pz, fp, res] = computeImplementation23(options.param, options.x, options.z, options.nMeas);
else
    error('Unsupported reconstruction method.');
end


% Put back the user-visible options that the offset FDK preprocessing changed
options = offsetFDKRestore(options, offsetFDKState);

if options.param.useEFOV && ~options.param.useMultiResolutionVolumes
    first = options.param.eFOVCropStart;
    pz = pz(first(1) + (0 : double(options.param.NxOrig) - 1), ...
        first(2) + (0 : double(options.param.NyOrig) - 1), ...
        first(3) + (0 : double(options.param.NzOrig) - 1), :, :, :, :);
end
if options.param.storeFP && (options.param.subsets == 1 || options.param.subset_type >= 8) && options.param.implementation == 2 && ~options.param.FDK
    % The cell is frame-major: (timestep, iteration, subset), uu = (tt - 1) * Niter * subsets + (kk - 1) * subsets + ii
    uu = 1;
    for tt = 1 : options.param.Nt
        for kk = 1 : options.param.Niter
            for ii = 1 : options.param.subsets
                % nMeas holds the cumulative subset sizes of all the frames (index (tt - 1) * subsets + ii) if they are
                % available, otherwise the (identical) sizes of a single frame
                if numel(options.nMeas) >= options.param.subsets * options.param.Nt + 1
                    idx = (tt - 1) * options.param.subsets + ii;
                else
                    idx = ii;
                end
                meas = options.nMeas(idx + 1) - options.nMeas(idx);
                fp{uu} = reshape(fp{uu}, options.param.nRowsD, options.param.nColsD, meas * options.param.TOF_bins);
                uu = uu + 1;
            end
        end
    end
end
% Save various image properties, e.g. matrix size, sinogram dimensions, FOV
% size, regularization parameters, etc.
if nargout > 1
    varargout{1} = save_image_properties(options.param);
end
% if nargin > 2 && ~isempty(varargin{2}) && varargin{2}
%     apu = cell(2,1);
%     apu{1} = pz;
%     apu{2} = save_image_properties(options.param);
%     pz = apu;
% end
if nargout > 2
    varargout{2} = options;
end
if nargout > 3 && options.param.storeFP
    varargout{3} = fp;
elseif nargout > 3
    varargout{3} = [];
end
if nargout > 4 && options.param.storeResidual
    varargout{4} = res;
elseif nargout > 4
    varargout{4} = [];
end

end

function [Sens, rhs] = guardCTOSEMSensitivity(Sens, rhs, osa_iter, epps)
% Guard of the CT OSEM-type updates against voxels with (near) zero sensitivity when a PSF is used (as
% guardCTOSEMSensitivity in functions.hpp). The numerator and the sensitivity image of these updates are both
% blurred backprojections, which are not exactly zero in voxels that no ray covers. Voxels with a sensitivity of at
% most max(epps, 1e-6 * max(sensitivity)) are therefore handled exactly like voxels without sensitivity: the
% sensitivity is set to epps and the numerator (backprojection) to zero. Each volume of a multi-resolution
% reconstruction uses its own maximum. Sens holds either one sensitivity image or one for each subset
if iscell(Sens)
    for ii = 1 : numel(Sens)
        [Sens{ii}, rhs{ii}] = guardCTOSEMSensitivity(Sens{ii}, rhs{ii}, osa_iter, epps);
    end
    return
end
if size(Sens, 2) > 1
    col = osa_iter;
else
    col = 1;
end
thr = max(epps, 1e-6 * max(Sens(:, col)));
guarded = Sens(:, col) <= thr;
Sens(guarded, col) = epps;
rhs(guarded) = 0;
end

function [D, Summ] = listModeSensitivityScale(S, param, subsets)
% Scales the list-mode sensitivity image S (backprojection over all detector pairs) as the native implementation 2
% (reconstructionAF.h): the PSF is applied to the backprojection, the values below epps are set to epps, D = S / subsets
% and the per-subset sensitivity image Summ = S / subsets + epps. S is a cell array with multi-resolution volumes
if iscell(S)
    D = cell(size(S));
    Summ = cell(size(S));
    for ii = 1 : numel(S)
        [D{ii}, Summ{ii}] = listModeSensitivityScale(S{ii}, param, subsets);
    end
    return
end
if param.use_psf
    S = computeConvolution(S, param, param.Nx(1), param.Ny(1), param.Nz(1), param.gaussK);
end
S(S < param.epps) = param.epps;
D = S ./ subsets;
Summ = D + param.epps;
end

function [kappa, unbounded] = separablePriorCurvature(param)
% Curvature bound of the prior for the separable-surrogate step used by SPS and
% the image preconditioner type 6. For priors with a linear gradient (Huber:
% piecewise linear with slope at most one) grad = K * x with a symmetric kernel
% K, and the Hessian is bounded by the Gershgorin bound sum(|K|). Priors with no
% known bound return zero and set unbounded. Proximal priors need no bound.
kappa = 0;
unbounded = false;
% The order follows applyPrior, where only the first selected prior is applied
if param.MRP
    unbounded = true;
elseif param.quad
    kappa = sum(abs(param.weights_quad(isfinite(param.weights_quad))));
elseif param.Huber
    kappa = sum(abs(param.weights_huber(isfinite(param.weights_huber))));
elseif param.L || param.FMH
    unbounded = true;
elseif param.weighted_mean
    % With med_no_norm and the arithmetic mean the gradient is x - conv(x, w / sum(w)),
    % i.e. K = delta - w / sum(w), where w is the full weight kernel including the centre
    w = param.weighted_weights(:);
    w(~isfinite(w)) = 0;
    if param.med_no_norm && param.mean_type == 1 && sum(w) ~= 0
        K = -w ./ sum(w);
        K(ceil(numel(K) / 2)) = K(ceil(numel(K) / 2)) + 1;
        kappa = sum(abs(K));
    else
        unbounded = true;
    end
elseif param.TV || param.AD || param.APLS || param.TGV || param.NLM || param.RDP || param.GGMRF
    unbounded = true;
end
kappa = double(kappa);
end

function dP = computeCurvatureDP(options, E, Sino, SinD, corrVector, xRef, ctCountModel, warnFar)
% Diagonal curvature preconditioner of the image preconditioner type 6 and SPS,
% dP = subsets ./ (A' * (c .* (A * 1)) + curvScale * beta * kappa), where c is the curvature of each ray.
% E = A * 1 (unscaled, in subset order as Sino), xRef = the reference image (vector or cell of volumes), used only by
% the CT count model, and warnFar is true if the warning of a far-off reference image is allowed.
param = options.param;
if iscell(xRef)
    xRefC = xRef;
else
    xRefC = {xRef};
end
measInd = (1 : numel(Sino))';
if param.CT
    if ctCountModel
        % CT count model, the mean of a ray is flat * (exp(-FP) + SinD), i.e. the randoms/scatter SinD are in the units of the
        % blank scan and the additive term is r = flat * SinD. The curvature is the precomputed curvature of Erdogan & Fessler
        % (1999, eq. 23) at the line integral l* = log(flat / (y - r)), c = (y - r)^2 / y for y > 0 and c = 0 otherwise.
        % Without randoms this is c = y
        y = double(Sino(:));
        if param.randoms_correction
            r = double(param.flat) .* double(SinD(:));
        else
            r = 0;
        end
        c = zeros(size(y));
        yPos = y > 0;
        if isscalar(r)
            rPos = r;
        else
            rPos = r(yPos);
        end
        c(yPos) = max(y(yPos) - rPos, 0).^2 ./ y(yPos);
        if ~param.largeDim
            % Safeguard against an initial image that is far from the data: the curvature at l* can be much smaller than the
            % curvature at the line integrals of the initial image, which would make the step too large. The curvature of the
            % negative Poisson log-likelihood at l0 = A * xRef is hdd (the forward projection is clamped at zero as in
            % computeForwardStep), and the larger of the two is used
            cBefore = sum(c);
            l0 = zeros(numel(Sino), 1, param.cType);
            for ll = 1 : param.subsets
                indE = splitMeas(param, measInd, options.nMeas, ll);
                if param.implementation == 1
                    A = formMatrix(options, ll);
                    l0(indE) = l0(indE) + A' * xRefC{1};
                else
                    l0(indE) = l0(indE) + forwardProject(options, xRefC, ll, corrVector);
                end
            end
            l0 = max(double(l0), 0);
            e0 = exp(-l0);
            if param.randoms_correction
                rho = double(SinD(:));
                ybar = double(param.flat) .* (e0 + rho);
                hdd = double(param.flat) .* e0 .* max(1 - y .* double(param.flat) .* rho ./ ybar.^2, 0);
            else
                hdd = double(param.flat) .* e0;
            end
            hdd(isnan(hdd)) = 0;
            c = max(c, hdd);
            if warnFar && param.verbose > 0 && sum(c) > 2 * cBefore
                warning('The initial image is far from the measured data, the curvature preconditioner (type 6 / SPS) is conservative. Use a better initial image (e.g. FDK) or set options.curvatureRefresh > 0')
            end
        end
        E = E .* cast(c, class(E));
    elseif param.precondTypeMeas(1)
        % Linearized data with the diagonal measurement preconditioner: the iterated operator is A' * ((1 ./ M) .* A) with
        % M = A * 1 = E, so the curvature of each ray is 1 ./ E and c .* E is one (this equals the image preconditioner type 0)
        E = cast(E > 0, class(E));
    end
    % Otherwise the data is linearized (l = log(flat ./ y)) and the curvature of each ray is one, E = A * 1 is used as such
else
    EE = zeros(size(Sino), param.cType);
    EE(Sino > 0) = E(Sino > 0) ./ Sino(Sino > 0);
    E = EE;
end
% dP backprojects E over the events (not the sensitivity image over all detector pairs), so the list-mode
% sensitivity mode of the backprojection is switched off for the dP computation (options is a local copy)
options.param.compute_sensitivity_image = false;
if param.implementation == 1 && param.nMultiVolumes == 0
    dP = zeros(param.N(1), 1, param.cType);
    for ll = 1 : param.subsets
        A = formMatrix(options, ll);
        indE = splitMeas(param, measInd, options.nMeas, ll);
        dP = dP + A * E(indE);
    end
    if param.use_psf
        dP = computeConvolution(dP, param, param.Nx(1), param.Ny(1), param.Nz(1), param.gaussK);
    end
elseif param.subsets > 1
    % E is in subset order, so backproject each subset separately and sum
    dP = [];
    for ll = 1 : param.subsets
        indE = splitMeas(param, measInd, options.nMeas, ll);
        apuBP = backwardProject(options, E(indE), ll, corrVector);
        if isempty(dP)
            dP = apuBP;
        elseif iscell(apuBP)
            for ii = 1 : numel(apuBP)
                dP{ii} = dP{ii} + apuBP{ii};
            end
        else
            dP = dP + apuBP;
        end
    end
else
    dP = backwardProject(options, E, 0, corrVector);
end
% Curvature bound of the prior for the step size (main volume only)
kappa = 0;
if param.beta > 0
    [kappa, unboundedPrior] = separablePriorCurvature(param);
    if unboundedPrior
        warning('No curvature bound is available for the selected prior; the SPS / preconditioner type 6 step uses the data curvature only and may diverge with large beta')
    end
    if (param.verbose >= 3)
        disp(['Prior curvature bound kappa = ' num2str(kappa)])
    end
end
% dP = subsets / (sum over the subsets of the backprojections + curvScale * beta * kappa)
% Each sub-iteration uses the subset data gradient. For the methods with the per-subiteration prior beta / subsets
% (OSL-OSEM, OSL-RBI, PKMA, MBSREM, MRAMLA, SPS) the prior curvature scaled by subsets is beta * kappa
% (curvScale = 1). For the other users of dP (PDHG family, FISTA) the prior keeps the full beta, so the
% curvature term is subsets * beta * kappa (curvScale = subsets). The prior is applied to the main volume only
if (param.OSL_OSEM || param.OSL_RBI || param.PKMA || param.MBSREM || param.MRAMLA || param.SPS)
    curvScale = 1;
else
    curvScale = param.subsets;
end
% A voxel with zero curvature is not seen by any ray with data, and a step of 1 would be many orders of magnitude too
% large for it, so the step of such voxels is set to zero
if iscell(dP)
    for ii = 1 : param.nMultiVolumes + 1
        if ii == 1 && kappa > 0
            dP{ii} = (param.subsets) ./ (dP{ii} + curvScale * param.beta * kappa);
        else
            dP{ii} = (param.subsets) ./ dP{ii};
        end
        dP{ii}(isnan(dP{ii})) = 0;
        dP{ii}(isinf(dP{ii})) = 0;
    end
else
    if kappa > 0
        dP = (param.subsets) ./ (dP + curvScale * param.beta * kappa);
    else
        dP = (param.subsets) ./ dP;
    end
    dP(isnan(dP)) = 0;
    dP(isinf(dP)) = 0;
end
end
