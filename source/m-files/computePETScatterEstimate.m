function [scatterEstimate, varargout] = computePETScatterEstimate(options, x, z, RandProp, ScatterProp)
%COMPUTEPETSCATTERESTIMATE Iterative single scatter simulation (SSS) estimate
% Computes the PET scatter sinogram with the single scatter simulation (SSS)
% algorithm, integrated with OMEGA's own reconstruction. The activity image is
% reconstructed with the user's reconstruction settings, the scatter is
% simulated from that image and the attenuation image, rescaled to the measured
% data in the scatter tails (on the device, see COMPUTERAWSSS), and the whole
% procedure is repeated options.nScatterIter times (each round uses the
% scatter-corrected image from the previous round).
%
% The OUTPUT is always the scatter estimate itself (a sinogram the same size as
% options.SinM, in counts). It is an ADDITIVE term: with
% options.corrections_during_reconstruction = true it is added to the forward
% model (or, with the algorithms that cannot have an additive term, subtracted from
% the data), otherwise it is subtracted from the data as a precorrection. It is never
% used as a multiplicative factor: options.subtract_scatter is forced to true for the
% nested reconstructions (a false value would turn the counts into a factor).
%
% The estimate is in MEASURED units: the scatter efficiency e (plane-averaged
% normalization, see SSSEFFICIENCY) is applied BEFORE the
% tail fit, so the fit is done on e .* s and the returned estimate is
% lambda * e .* s. It must therefore not be normalized again: options.normalize_scatter
% is ignored for the SSS estimate (a warning is given when it is set), and so are
% options.scatter_smoothing and options.scatter_variance_reduction. Without
% normalization correction (options.normalization_correction = false) e = 1.
%
% Saving and reusing the estimate: if options.sssEstimateFile is a file name (a mat-file, '' = off), the estimate is
% computed as above and saved to that file when the file does not exist, and loaded from it when it exists, without the
% simulation (neither the reconstructions nor the scatter efficiency are computed). This way the same data can be
% reconstructed again, for example with other algorithms or reconstruction parameters, without computing the estimate again.
% The file holds the variable ScatterC (the estimate, single precision, the size of options.SinM) and the structure sssInfo
% with the version (1), the creation time, the size of the estimate, the number of elements and the sums of the measured
% data (options.SinM), the randoms used in the tail fit and the attenuation image, and the scatter settings that determine
% the estimate: E_LLD, E_UHD, Delta_E, coarseness_factor, nbr, mu_limit, scatterScale, nScatterIter, useDSS, nDSSpairs,
% DSSAngleStep, DSSPlaneStep, DSSRs, sssDetEffExponent, sssMaskOpening, sssRingPairs, scatterPointJitter,
% normalization_correction, randoms_correction and the number of TOF bins (nTOF), each with the default value that the
% simulation uses when the option is empty. The sums of the user-given options.sssEfficiency and options.sssMaskAttenuation
% (efficiencySum and maskAttenuationSum, 0 if empty) are stored as well. The normalization data themselves are NOT checked
% (only whether the normalization correction is on), so after changing the normalization the file has to be deleted. The
% attenuation image is compared on the grid of the reconstruction: if its number of elements differs from the stored one (for
% example because the image size of the reconstruction is different) it cannot be compared and a warning is given instead of
% an error. When an existing file is loaded these are compared with the current ones (the double scatter settings only if
% useDSS is on in both) and an error is given if the file was computed from other data or with other settings. The
% reconstruction algorithm, its parameters, the subsets and the image size are not stored or compared and can change
% freely. A file without sssInfo (for example one written by the user) is used, with a warning, if it has as many elements
% as the data. The file name and its folder are checked before the estimation starts, so that a long simulation is not lost
% at the end. The file is saved uncompressed, for speed: with -v6 (also in Octave) if the estimate is smaller than 2 GB and
% with -v7.3 -nocompression (plain -v7.3 if MATLAB does not know the flag) if it is 2 GB or larger, Octave cannot save that
% much, which is checked before the estimation. The file can be read in Python (options.sssEstimateFile, .mat) and the other way round: the estimate is stored in the dimension order of
% the sinograms, (Ndist, Nang, NSinos[, TOF bins]).
%
% The attenuation image options.vaimennus must be in 1/mm (reconstructions_main
% converts it from 1/cm with options.attIncm before this function is called) and x and z
% must be in the natural plane order of the sinograms (not the subset order of subset_type >= 8).
%
% INPUT:
%   options = The OMEGA options/param struct. Requires the measured data
%             (options.SinM), the attenuation image (options.vaimennus) with
%             attenuation correction enabled, and the SSS parameters
%             (options.nScatterIter, options.scatterScale,
%             options.coarseness_factor, options.nbr, options.E_LLD,
%             options.Delta_E). options.scatterScale = 0 fits ONE global tail
%             least-squares factor, = 1 a separate factor per axial (direct)
%             plane (smoothed). Optional options.sssEstimateFile = name of
%             the mat-file to save the estimate to and load it from (default
%             '' = off), see above.
%   x       = Transaxial detector coordinates from the projector (options.x).
%   z       = Axial detector coordinates from the projector (options.z).
%   RandProp, ScatterProp = (Optional) The randoms and scatter property flags of
%             the loaded data (see LOADINPUTDATA, fields smoothing,
%             variance_reduction and, for the scatter, normalization), handed on to
%             the nested reconstructions so that randoms that were already
%             processed are not processed again, and (ScatterProp) so that the
%             SSS estimate is not smoothed or variance reduced as if it were randoms.
%             Empty (default) = nothing has been processed.
%
% OUTPUT:
%   scatterEstimate = The scaled scatter sinogram estimate (same size/shape as
%                     options.SinM).
%   image           = (Optional) The scatter-corrected activity image from the
%                     final iteration. Empty ([]) when the estimate was loaded
%                     from options.sssEstimateFile (no estimation was done).
%
% See also SCALESCATTERESTIMATE, COMPUTERAWSSS, SSSEFFICIENCY, RECONSTRUCTIONS_MAIN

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

if nargin < 4
    RandProp = [];
end
if nargin < 5
    ScatterProp = [];
end
nScatterIter = options.nScatterIter;
tailMargin   = 4;     % radial guard bins between the object edge and the tail
verbose      = options.verbose;

% Measured prompts and randoms estimate used for the tail fit
prompts = options.SinM;
if isfield(options, 'SinDelayed') && ~isempty(options.SinDelayed) && ~isscalar(options.SinDelayed) ...
        && options.randoms_correction
    randoms = options.SinDelayed;
else
    randoms = [];
end

% Scatter estimate file (options.sssEstimateFile): an existing file is loaded and checked, a new one is saved after the
% estimation. The file name, its folder and the size of the estimate are checked first, before anything costly is done.
estimateFile = sssEstimateFileName(options);
if ~isempty(estimateFile)
    % exist and save use the current folder for a relative name, but exist also searches the path, so the name is made absolute
    estimateFilePath = sssAbsolutePath(estimateFile);
    sssInfo = sssEstimateInfo(options, prompts, randoms);
    if exist(estimateFilePath, 'file') == 2
        scatterEstimate = sssLoadEstimate(estimateFile, estimateFilePath, sssInfo, prompts, verbose);
        if nargout > 1
            varargout{1} = [];
        end
        return
    end
    sssCheckEstimateFile(estimateFile, estimateFilePath, prompts);
end

% Options for the inner reconstructions: never recurse back into the scatter
% estimation, and feed the current scatter estimate through the normal scatter
% correction machinery (ScatterC + scatter_correction).
recOptions = options;
recOptions.computePETScatter = false;
% The estimate is in counts and always additive (a false value would make it a multiplicative factor), and it is not a measured
% scatter sinogram that could be smoothed or variance reduced
recOptions.subtract_scatter = true;
recOptions.scatter_smoothing = false;
recOptions.scatter_variance_reduction = false;

% Scatter efficiency (plane-averaged normalization, empty without normalization correction). The estimate is formed
% as lambda * e .* s, i.e. in measured units, so it must not be divided by the normalization
% again by normalize_scatter (neither in the inner reconstructions nor in the final one).
eff = sssEfficiency(options);
if isfield(options, 'normalize_scatter') && ~isempty(options.normalize_scatter) && options.normalize_scatter
    warning(['computePETScatterEstimate: the SSS scatter estimate already includes the detector efficiency, ' ...
        'so options.normalize_scatter is ignored for it.'])
    recOptions.normalize_scatter = false;
end

scatterEstimate = zeros(size(prompts), 'single');
image = [];

for sIter = 1 : nScatterIter
    if verbose > 0
        fprintf('SSS scatter estimation: iteration %d/%d\n', sIter, nScatterIter);
    end

    % --- (1) Reconstruct the activity image with the current scatter estimate ---
    % The first iteration reconstructs without scatter correction, later
    % iterations use the previous estimate as the additive/precorrection term.
    if sIter == 1
        recOptions.scatter_correction = false;
        recOptions.ScatterC = [];
    else
        recOptions.scatter_correction = true;
        recOptions.ScatterC = scatterEstimate;
    end
    % tyyppi = 2 skips the data load/sinogram formation (data is already loaded)
    % The property flags of the randoms and the scatter are handed on, as the nested call does not load the data
    image = reconstructions_main(recOptions, 2, RandProp, ScatterProp);
    % Use the final iteration/frame as the activity image for the simulation
    if iscell(image)
        image = image{end};
    end
    image = image(:,:,:,end);

    % --- (2) Simulate and scale the scatter estimate (on the GPU) ---
    % computeRawSSS returns the scatter estimate already scaled to the measured
    % prompts/randoms in the tails: both the expansion of the radially sampled
    % estimate and the mask (object = LORs intersecting attenuating material,
    % dilated by tailMargin radial bins so that true counts leaking past the
    % object edge do not enter the tail), as well as the tail least-squares fit itself,
    % are computed on the device (SSSInterpolate and ProjectorClass::computeSSS's
    % scaleSSSTails), so no full-sinogram pass is done on the host. The fit is done
    % on the estimate multiplied by the detector efficiency eff, so scatterEstimate
    % is in measured units.
    scatterEstimate = computeRawSSS(recOptions, single(image), x, z, prompts, randoms, tailMargin, eff);
    scatterEstimate = reshape(single(scatterEstimate), size(prompts));
end

if ~isempty(estimateFile)
    sssSaveEstimate(estimateFilePath, scatterEstimate, sssInfo);
    if verbose > 0
        fprintf('SSS scatter estimate saved to %s\n', estimateFile);
    end
end

if nargout > 1
    varargout{1} = image;
end
end

function estimateFile = sssEstimateFileName(options)
% The scatter estimate file name as a character row vector, '' if options.sssEstimateFile is not set. An error if it is not
% a file name or not a mat-file name (the same check as in SSSCHECKOPTIONS, which is not run when this function is called
% directly)
estimateFile = '';
if ~isfield(options, 'sssEstimateFile') || isempty(options.sssEstimateFile)
    return
end
estimateFile = options.sssEstimateFile;
if exist('isstring') && isstring(estimateFile) && isscalar(estimateFile) %#ok<EXIST>
    estimateFile = char(estimateFile);
end
if ~ischar(estimateFile) || ~isrow(estimateFile)
    error('options.sssEstimateFile has to be empty or a file name (a character row vector or a string scalar)!')
end
[~, ~, fileExt] = fileparts(estimateFile);
if ~strcmpi(fileExt, '.mat')
    error('options.sssEstimateFile has to be the name of a mat-file (extension .mat), not %s!', estimateFile)
end
end

function filePath = sssAbsolutePath(file)
% The file name as an absolute path (a relative name is relative to the current folder)
if isempty(regexp(file, '^([A-Za-z]:|[\\/]|~)', 'once'))
    filePath = fullfile(pwd, file);
else
    filePath = file;
end
end

function sssCheckEstimateFile(estimateFile, estimateFilePath, prompts)
% Checks, before the estimation, that the new estimate file can be saved: the name does not belong to a folder, its folder
% exists and, in Octave, the estimate is not too large for the file format
if exist(estimateFilePath, 'dir') == 7
    error('options.sssEstimateFile (%s) is a folder, not a file name!', estimateFile)
end
fileFolder = fileparts(estimateFilePath);
if exist(fileFolder, 'dir') ~= 7
    error('The folder of options.sssEstimateFile (%s) does not exist! Create it before the estimation, so that the estimate is not lost at the end.', fileFolder)
end
if exist('OCTAVE_VERSION', 'builtin') ~= 0 && 4 * numel(prompts) >= 2^31
    error(['The scatter estimate (%d bytes) is too large to be saved to options.sssEstimateFile (%s) with Octave: a mat-file variable ' ...
        'can hold at most 2^31 - 1 bytes. Use MATLAB, or leave options.sssEstimateFile empty.'], 4 * numel(prompts), estimateFile)
end
end

function sssInfo = sssEstimateInfo(options, prompts, randoms)
% The information record of the estimate file: what the estimate was computed from (the sums of the data, the randoms and the
% attenuation image that the estimation uses) and the scatter settings that determine it. The scale factors of the iterations are
% not stored (they are not available here).
sssInfo.version = 1;
sssInfo.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');
sssInfo.sinogramSize = double(size(prompts));
sssInfo.dataCount = double(numel(prompts));
sssInfo.dataSum = sum(prompts(:), 'double');
if isempty(randoms)
    sssInfo.randomsSum = 0;
else
    sssInfo.randomsSum = sum(randoms(:), 'double');
end
sssInfo.attenuationCount = double(numel(options.vaimennus));
sssInfo.attenuationSum = sum(options.vaimennus(:), 'double');
% The sums of the user-given scatter efficiency and tail mask image (as given, 0 if not given)
sssInfo.efficiencySum = 0;
if isfield(options, 'sssEfficiency') && ~isempty(options.sssEfficiency)
    sssInfo.efficiencySum = sum(options.sssEfficiency(:), 'double');
end
sssInfo.maskAttenuationSum = 0;
if isfield(options, 'sssMaskAttenuation') && ~isempty(options.sssMaskAttenuation)
    sssInfo.maskAttenuationSum = sum(options.sssMaskAttenuation(:), 'double');
end
sssInfo.settings = sssEstimateSettings(options);
end

function settings = sssEstimateSettings(options)
% The scatter settings of the estimate file as double scalars (logicals as 0/1), each with the value that the simulation
% effectively uses: the default of COMPUTERAWSSS where the option is empty or missing. NaN = empty with no default.
settings.E_LLD = sssSetting(options, 'E_LLD', NaN);
E_UHD = sssSetting(options, 'E_UHD', 650);
if ~(E_UHD > 0)
    E_UHD = 650;                        % an empty or non-positive value means 650 keV (COMPUTERAWSSS)
end
settings.E_UHD = E_UHD;
settings.Delta_E = sssSetting(options, 'Delta_E', NaN);
settings.coarseness_factor = sssSetting(options, 'coarseness_factor', NaN);
settings.nbr = sssSetting(options, 'nbr', NaN);
mu_limit = sssSetting(options, 'mu_limit', 0);
if ~(mu_limit > 0)
    mu_limit = 1e-3;                    % an empty or non-positive value means 1e-3 1/mm (COMPUTERAWSSS)
end
settings.mu_limit = mu_limit;
settings.scatterScale = sssSetting(options, 'scatterScale', NaN);
settings.nScatterIter = sssSetting(options, 'nScatterIter', NaN);
useDSS = sssSetting(options, 'useDSS', 0) ~= 0;
settings.useDSS = double(useDSS);
settings.nDSSpairs = sssSetting(options, 'nDSSpairs', 8);
settings.DSSAngleStep = sssSetting(options, 'DSSAngleStep', 4);
settings.DSSPlaneStep = sssSetting(options, 'DSSPlaneStep', 4);
settings.DSSRs = sssSetting(options, 'DSSRs', 25);
settings.sssDetEffExponent = sssSetting(options, 'sssDetEffExponent', 0);
settings.sssMaskOpening = sssSetting(options, 'sssMaskOpening', 6);
% Ring pairs summed per plane (the default); false only if the option is given and false (COMPUTERAWSSS)
settings.sssRingPairs = double(sssSetting(options, 'sssRingPairs', 1) ~= 0);
% Scatter point jitter: empty means on with the double scatter and off otherwise
settings.scatterPointJitter = double(sssSetting(options, 'scatterPointJitter', double(useDSS)) ~= 0);
settings.normalization_correction = double(sssSetting(options, 'normalization_correction', 0) ~= 0);
settings.randoms_correction = double(sssSetting(options, 'randoms_correction', 0) ~= 0);
% The number of TOF bins of the simulation, as in COMPUTERAWSSS
nTOF = sssSetting(options, 'TOF_bins', 1);
tofBinsUsed = sssSetting(options, 'TOF_bins_used', NaN);
if tofBinsUsed < nTOF
    nTOF = tofBinsUsed;
end
settings.nTOF = nTOF;
end

function value = sssSetting(options, name, default)
% The first element of the option as a double, or the default if the option does not exist or is empty
if isfield(options, name) && ~isempty(options.(name))
    value = double(options.(name)(1));
else
    value = default;
end
end

function ScatterC = sssLoadEstimate(estimateFile, estimateFilePath, sssInfo, prompts, verbose)
% Loads the scatter estimate from the file and checks that it was computed from the same data and with the same settings
fixMessage = 'Delete the file or give another file name in options.sssEstimateFile to compute a new estimate.';
stored = load(estimateFilePath);
if ~isfield(stored, 'ScatterC')
    error('The scatter estimate file %s does not contain the variable ScatterC! %s', estimateFile, fixMessage)
end
created = 'unknown date';
differences = {};
if numel(stored.ScatterC) ~= numel(prompts)
    differences{end + 1} = sprintf('  number of elements of the estimate: stored %d, current %d', numel(stored.ScatterC), numel(prompts));
end
if isfield(stored, 'sssInfo') && isstruct(stored.sssInfo)
    storedInfo = stored.sssInfo;
    if isfield(storedInfo, 'created') && ischar(storedInfo.created)
        created = storedInfo.created;
    end
    differences = [differences sssCompareInfo(estimateFile, storedInfo, sssInfo)];
else
    warning('computePETScatterEstimate: the scatter estimate file %s has no sssInfo record (was it written by OMEGA?). Only the number of elements can be checked.', estimateFile)
end
if ~isempty(differences)
    lineBreak = char(10);
    error('%s', ['The scatter estimate file ' estimateFile ' was computed from other data or with other scatter settings:' lineBreak ...
        strjoin(differences, lineBreak) lineBreak fixMessage])
end
ScatterC = reshape(single(stored.ScatterC), size(prompts));
if verbose > 0
    fprintf('SSS scatter estimate loaded from %s (saved %s)\n', estimateFile, created);
end
end

function differences = sssCompareInfo(estimateFile, storedInfo, currentInfo)
% The differences (a cell array of lines, empty if none) between the stored and the current information record. A field that is
% missing in the stored record (an older file version) is skipped with a warning.
differences = {};
tolerance = 1e-6;
% The size of the estimate and the counts have to be equal
if sssHasField(estimateFile, storedInfo, 'sinogramSize')
    if ~isequal(double(storedInfo.sinogramSize(:)'), currentInfo.sinogramSize)
        differences{end + 1} = sprintf('  sinogramSize: stored %s, current %s', sssSizeString(storedInfo.sinogramSize), sssSizeString(currentInfo.sinogramSize));
    end
end
if sssHasField(estimateFile, storedInfo, 'dataCount') && ~sssSameValue(sssFirst(storedInfo.dataCount), currentInfo.dataCount, 0)
    differences{end + 1} = sprintf('  dataCount: stored %.10g, current %.10g', sssFirst(storedInfo.dataCount), currentInfo.dataCount);
end
% The attenuation image is on the grid of the reconstruction. With another number of voxels (another image size) it cannot be
% compared: a warning is given and neither its count nor its sum is an error
if sssHasField(estimateFile, storedInfo, 'attenuationCount')
    if sssSameValue(sssFirst(storedInfo.attenuationCount), currentInfo.attenuationCount, 0)
        if sssHasField(estimateFile, storedInfo, 'attenuationSum') && ...
                ~sssSameValue(sssFirst(storedInfo.attenuationSum), currentInfo.attenuationSum, tolerance)
            differences{end + 1} = sprintf('  attenuationSum: stored %.10g, current %.10g', sssFirst(storedInfo.attenuationSum), currentInfo.attenuationSum);
        end
    else
        warning(['computePETScatterEstimate: the attenuation image has another size than when the scatter estimate file %s was saved ' ...
            '(stored %.10g elements, current %.10g), for example because the image size of the reconstruction is different. ' ...
            'The attenuation data are not checked.'], estimateFile, sssFirst(storedInfo.attenuationCount), currentInfo.attenuationCount)
    end
end
% The sums are compared with a relative tolerance
sumFields = {'dataSum', 'randomsSum', 'efficiencySum', 'maskAttenuationSum'};
for ii = 1 : numel(sumFields)
    name = sumFields{ii};
    if sssHasField(estimateFile, storedInfo, name) && ~sssSameValue(sssFirst(storedInfo.(name)), currentInfo.(name), tolerance)
        differences{end + 1} = sprintf('  %s: stored %.10g, current %.10g', name, sssFirst(storedInfo.(name)), currentInfo.(name));
    end
end
% The scatter settings. The double scatter settings do not matter without the double scatter.
if sssHasField(estimateFile, storedInfo, 'settings') && isstruct(storedInfo.settings)
    storedSettings = storedInfo.settings;
    currentSettings = currentInfo.settings;
    dssFields = {'nDSSpairs', 'DSSAngleStep', 'DSSPlaneStep', 'DSSRs'};
    names = fieldnames(currentSettings);
    for ii = 1 : numel(names)
        name = names{ii};
        if any(strcmp(name, dssFields)) && ~(isfield(storedSettings, 'useDSS') && sssFirst(storedSettings.useDSS) ~= 0 && currentSettings.useDSS ~= 0)
            continue
        end
        if ~isfield(storedSettings, name)
            warning('computePETScatterEstimate: the scatter estimate file %s has no setting %s in its sssInfo record (an older file version?). It is not checked.', estimateFile, name)
            continue
        end
        if ~sssSameValue(sssFirst(storedSettings.(name)), currentSettings.(name), tolerance)
            differences{end + 1} = sprintf('  settings.%s: stored %.10g, current %.10g', name, sssFirst(storedSettings.(name)), currentSettings.(name));
        end
    end
end
end

function tf = sssHasField(estimateFile, info, name)
% True if the stored record has the field, otherwise a warning is given
tf = isfield(info, name);
if ~tf
    warning('computePETScatterEstimate: the scatter estimate file %s has no field %s in its sssInfo record (an older file version?). It is not checked.', estimateFile, name)
end
end

function value = sssFirst(v)
% The first element of a stored value as a double (NaN if it is empty)
if isempty(v)
    value = NaN;
else
    value = double(v(1));
end
end

function tf = sssSameValue(stored, current, tolerance)
% True if the values are equal within the relative tolerance (the absolute tolerance if the stored value is 0); NaN equals NaN
if isnan(stored) || isnan(current)
    tf = isnan(stored) && isnan(current);
elseif stored == 0
    tf = abs(current) <= tolerance;
else
    tf = abs(current - stored) <= tolerance * abs(stored);
end
end

function str = sssSizeString(sz)
% A size vector as text, for example [96 168 35]
str = ['[' strtrim(sprintf('%d ', round(double(sz(:)')))) ']'];
end

function sssSaveEstimate(estimateFilePath, ScatterC, sssInfo)
% Saves the estimate (single precision, the size of the data) and its information record
sssInfo.created = datestr(now, 'yyyy-mm-dd HH:MM:SS');
ScatterC = single(ScatterC);
% The file is saved uncompressed (compression is slow). Version 6 is uncompressed and cannot hold a variable of 2 GB or more
if 4 * numel(ScatterC) < 2^31
    save(estimateFilePath, 'ScatterC', 'sssInfo', '-v6')
else
    % (Octave cannot get here: the size is checked before the estimation.) A MATLAB version that does not know the flag
    % -nocompression gets a plain -v7.3 save. A failed first attempt must not leave a partial file behind.
    try
        save(estimateFilePath, 'ScatterC', 'sssInfo', '-v7.3', '-nocompression')
    catch
        if exist(estimateFilePath, 'file') == 2
            delete(estimateFilePath)
        end
        save(estimateFilePath, 'ScatterC', 'sssInfo', '-v7.3')
    end
end
end
