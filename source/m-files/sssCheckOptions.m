function sssCheckOptions(options)
%SSSCHECKOPTIONS Checks the options of the single scatter simulation (SSS) PET scatter correction
% Raises a clear error if the data or the options cannot be used with
% options.computePETScatter. Does nothing if options.computePETScatter is false.
%
% The checks are run from OMEGA_error_check (only with options.errorChecking = true) and,
% always, from reconstructions_main when the SSS scatter estimate is about to be computed, after the
% data has been loaded. The latter is where the data type (list-mode, index-based, dynamic) is
% known. Fields that do not exist yet when OMEGA_error_check runs are only checked if they exist.
%
% The SSS supports static (one time frame) PET sinogram data of one-layer detectors, reconstructed
% with one image of size Nx x Ny x Nz (no extended field of view or multi-resolution volumes),
% all the sinograms of the data (NSinos = TotSinos), implementation 2 with a GPU backend (the SSS
% kernels are built into the SSS_matrixfree MEX file, for CUDA CUDA_SSS_matrixfree, for HIP HIP_SSS_matrixfree).
%
% INPUT:
%   options = The OMEGA options/param struct.
%
% See also COMPUTEPETSCATTERESTIMATE, COMPUTERAWSSS, OMEGA_ERROR_CHECK, RECONSTRUCTIONS_MAIN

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

if ~isfield(options, 'computePETScatter') || ~options.computePETScatter
    return
end

%% Data type
if sssFlag(options, 'CT') || sssFlag(options, 'SPECT')
    error('options.computePETScatter (SSS scatter correction) is only supported with PET data!')
end
if sssFlag(options, 'listmode')
    error('options.computePETScatter (SSS scatter correction) is not supported with list-mode data!')
end
if sssFlag(options, 'useIndexBasedReconstruction')
    error('options.computePETScatter (SSS scatter correction) is not supported with index-based reconstruction!')
end
if sssFlag(options, 'use_raw_data')
    error('options.computePETScatter (SSS scatter correction) is only supported with sinogram data, not with raw (detector pair) data!')
end
% Multi-layer data has three z values per sinogram plane (z1, z2 and the layer combination), which the SSS ring pairs and the
% detector grid cannot represent
if isfield(options, 'nLayers') && ~isempty(options.nLayers) && options.nLayers > 1
    error('options.computePETScatter (SSS scatter correction) is not supported with multi-layer data (options.nLayers > 1)!')
end
% Dynamic data: the simulation is computed for one activity image and one sinogram
nFrames = 1;
if isfield(options, 'partitions') && ~isempty(options.partitions)
    nFrames = max(numel(options.partitions), max(double(options.partitions(:))));
end
if nFrames > 1 || (isfield(options, 'Nt') && ~isempty(options.Nt) && options.Nt > 1) || (isfield(options, 'SinM') && iscell(options.SinM))
    error(['options.computePETScatter (SSS scatter correction) is only supported with static data (one time frame), ' ...
        'not with dynamic data (options.partitions > 1, options.Nt > 1 or SinM as a cell array)!'])
end
% The simulation needs the activity image and the attenuation image as one image of size Nx x Ny x Nz
if sssFlag(options, 'useEFOV') || sssFlag(options, 'useMultiResolutionVolumes')
    error(['options.computePETScatter (SSS scatter correction) is not supported with extended field of view or multi-resolution ' ...
        'reconstruction (options.useEFOV, options.useMultiResolutionVolumes): the simulation needs one image of size Nx x Ny x Nz!'])
end
% The ring pairs and the efficiency are formed for all the sinograms of the data
if isfield(options, 'NSinos') && isfield(options, 'TotSinos') && ~isempty(options.NSinos) && ~isempty(options.TotSinos) ...
        && options.NSinos < options.TotSinos
    error(['options.computePETScatter (SSS scatter correction) needs all the sinograms of the data, but options.NSinos (' ...
        num2str(options.NSinos) ') is less than options.TotSinos (' num2str(options.TotSinos) ')!'])
end

%% Implementation and backend
if ~isfield(options, 'implementation') || options.implementation ~= 2
    error('options.computePETScatter (SSS scatter correction) is only supported with implementation 2!')
end
if sssFlag(options, 'use_CPU')
    error('options.computePETScatter (SSS scatter correction) needs a GPU backend (OpenCL, CUDA or HIP), the CPU backend of implementation 2 does not support it!')
end
% The SSS MEX file is selected as in computeRawSSS: the CUDA build is named CUDA_SSS_matrixfree, the HIP build HIP_SSS_matrixfree (used if it exists) and the OpenCL build SSS_matrixfree
if sssFlag(options, 'use_CUDA')
    sssMex = cudaMexName('SSS_matrixfree');
else
    sssMex = 'SSS_matrixfree';
end
if exist(sssMex, 'file') ~= 3
    error(['options.computePETScatter (SSS scatter correction): the MEX file ' sssMex ' was not found. It is built with install_mex ' ...
        'for the selected GPU backend (OpenCL: SSS_matrixfree, CUDA: CUDA_SSS_matrixfree, HIP: HIP_SSS_matrixfree).'])
end

%% Attenuation
if ~isfield(options, 'attenuation_correction') || ~options.attenuation_correction || ((~isfield(options, 'vaimennus') || isempty(options.vaimennus)) && ...
        (~isfield(options, 'attenuation_datafile') || isempty(options.attenuation_datafile)))
    error(['options.computePETScatter (SSS scatter correction) requires attenuation correction and an attenuation image, ' ...
        'either options.vaimennus or options.attenuation_datafile!'])
end
if ~isfield(options, 'CT_attenuation') || ~options.CT_attenuation
    error(['options.computePETScatter (SSS scatter correction) requires options.CT_attenuation = true: the scatter points ' ...
        'are sampled from an attenuation IMAGE, an attenuation sinogram cannot be used!'])
end

%% Energy window and detector energy resolution
if ~sssPositiveScalar(sssGet(options, 'Delta_E'))
    error('options.computePETScatter requires options.Delta_E (detector energy resolution FWHM in keV) to be a finite positive scalar!')
end
if ~sssPositiveScalar(sssGet(options, 'E_LLD'))
    error('options.E_LLD (lower energy discriminator level in keV) has to be a finite positive scalar!')
end
% An empty or non-positive E_UHD means the default 650 keV in computeRawSSS
E_UHD = sssGet(options, 'E_UHD');
if isempty(E_UHD) || (isnumeric(E_UHD) && isscalar(E_UHD) && E_UHD <= 0)
    E_UHD = 650;
end
if ~sssPositiveScalar(E_UHD)
    error('options.E_UHD (upper energy discriminator level in keV) has to be a finite positive scalar!')
end
if E_UHD <= options.E_LLD
    error(['options.E_UHD (upper energy discriminator level, ' num2str(E_UHD) ' keV) has to be greater than options.E_LLD (lower level, ' ...
        num2str(options.E_LLD) ' keV)!'])
end

%% Estimation and simulation parameters
if ~sssPositiveInteger(sssGet(options, 'nScatterIter'))
    error('options.nScatterIter has to be a positive integer!')
end
scatterScale = sssGet(options, 'scatterScale');
if ~(isnumeric(scatterScale) && isscalar(scatterScale) && (scatterScale == 0 || scatterScale == 1))
    error('options.scatterScale has to be 0 (global scaling) or 1 (per-plane scaling)!')
end
if ~sssPositiveInteger(sssGet(options, 'coarseness_factor'))
    error('options.coarseness_factor has to be a positive integer!')
end
if isfield(options, 'Ndist') && ~isempty(options.Ndist) && options.coarseness_factor >= options.Ndist
    error(['options.coarseness_factor (' num2str(options.coarseness_factor) ') has to be less than the number of radial bins options.Ndist (' ...
        num2str(options.Ndist) ')!'])
end
if ~sssPositiveInteger(sssGet(options, 'nbr'))
    error('options.nbr has to be a positive integer (number of scatter points is at most nbr^3)!')
end
if ~sssEmptyOrPositiveInteger(sssGet(options, 'DSSAngleStep')) || ~sssEmptyOrPositiveInteger(sssGet(options, 'DSSPlaneStep'))
    error('options.DSSAngleStep and options.DSSPlaneStep (double scatter LOR grid steps) have to be positive integers!')
end
% The scatter estimate file: empty (off) or the name of a mat-file
estimateFile = sssGet(options, 'sssEstimateFile');
if exist('isstring') && isstring(estimateFile) && isscalar(estimateFile) %#ok<EXIST>
    estimateFile = char(estimateFile);
end
if ~isempty(estimateFile)
    if ~ischar(estimateFile) || ~isrow(estimateFile)
        error('options.sssEstimateFile has to be empty or a file name (a character row vector or a string scalar)!')
    end
    [~, ~, estimateExt] = fileparts(estimateFile);
    if ~strcmpi(estimateExt, '.mat')
        error('options.sssEstimateFile has to be the name of a mat-file (extension .mat), not %s!', estimateFile)
    end
end
detEffExponent = sssGet(options, 'sssDetEffExponent');
if ~isempty(detEffExponent) && ~(isnumeric(detEffExponent) && isscalar(detEffExponent) && isfinite(detEffExponent))
    error('options.sssDetEffExponent has to be a finite scalar!')
end
if sssFlag(options, 'useDSS')
    if ~sssEmptyOrPositiveInteger(sssGet(options, 'nDSSpairs'))
        error('options.nDSSpairs (double scatter pair multiplicity) has to be a positive integer!')
    end
    DSSRs = sssGet(options, 'DSSRs');
    if ~isempty(DSSRs) && ~(isnumeric(DSSRs) && isscalar(DSSRs) && isfinite(DSSRs) && DSSRs >= 0)
        error('options.DSSRs (double scatter close-pair threshold in mm) has to be a finite scalar that is not negative!')
    end
end
end

function value = sssGet(options, name)
% Returns the option or [] if it does not exist
if isfield(options, name)
    value = options.(name);
else
    value = [];
end
end

function tf = sssFlag(options, name)
% True if the logical option exists and is set
tf = isfield(options, name) && ~isempty(options.(name)) && any(logical(options.(name)(:)));
end

function tf = sssPositiveScalar(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v) && v > 0;
end

function tf = sssPositiveInteger(v)
tf = isnumeric(v) && isscalar(v) && isfinite(v) && v >= 1 && mod(v, 1) == 0;
end

function tf = sssEmptyOrPositiveInteger(v)
% Empty means the default of computeRawSSS
tf = isempty(v) || sssPositiveInteger(v);
end
