function options = loadAttenuationImage(options)
%LOADATTENUATIONIMAGE Load and orient the PET attenuation image
%   options = loadAttenuationImage(options) loads the PET attenuation image
%   into options.vaimennus (from options.attenuation_datafile, a .mat file,
%   or by prompting the user), and then, for a CT-based attenuation image
%   (options.CT_attenuation), resizes/flattens it and applies the
%   orientation corrections (options.rotateAttImage, options.flipAttImageXY,
%   options.flipAttImageZ).
%
%   This function is IDEMPOTENT: calling it more than once with the same
%   options-struct leaves options.vaimennus unchanged after the first call.
%   The load is skipped whenever options.vaimennus is already non-empty, and
%   the orientation step is skipped whenever options.attImageOriented is
%   already true (set by this function at the end of the orientation step).
%   This matters because the function is called from two places: early, by
%   reconstructions_main, before the single scatter simulation (SSS) PET
%   scatter correction samples its scatter points from the attenuation
%   image, and again later from loadCorrections, which is where every other
%   (non-SSS) reconstruction loads the attenuation image. Without the
%   idempotency guard, the second call would re-apply the rotation and
%   flips and silently corrupt the orientation.
%
%   This function only handles the PET (non-SPECT) attenuation branch, the
%   SPECT attenuation image (from DICOM CT) is loaded directly in
%   loadCorrections.
%
% See also LOADCORRECTIONS, COMPUTEPETSCATTERESTIMATE, COMPUTERAWSSS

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

if ~isfield(options,'vaimennus') || isempty(options.vaimennus)
    if ~isempty(options.attenuation_datafile) && strcmp(options.attenuation_datafile(end-2:end), 'mhd')
        [options.vaimennus, apuStruct] = loadMetaImage(options.attenuation_datafile);
        if options.CT_attenuation
            if round(apuStruct.EleSpacing(1)*100)/100 > round(options.FOVa_x(1) / double(options.Nx(1))*100)/100 ||  round(apuStruct.EleSpacing(1)*100)/100 < round(options.FOVa_x(1) / double(options.Nx(1))*100)/100
                options.vaimennus = options.vaimennus .* (apuStruct.EleSpacing(1) / (options.FOVa_x(1) / double(options.Nx(1))));
            end
        end
    elseif ~isempty(options.attenuation_datafile)
        data = load(options.attenuation_datafile);
        variables = fieldnames(data);
        options.vaimennus = double(data.(variables{1}));
        clear data
    else
        [options.file, options.fpath] = uigetfile('*.*','Select attenuation file');
        if isequal(options.file, 0)
            error('No file was selected')
        end
        nimi = [options.fpath options.file];
        if strcmp(nimi(end-2:end), 'mhd')
            [options.vaimennus, ~] = loadMetaImage(nimi);
        elseif strcmp(nimi(end-2:end), 'h33')
            [options.vaimennus] = loadInterfile(nimi);
        else
            data = load(nimi);
            variables = fieldnames(data);
            options.vaimennus = double(data.(variables{1}));
            clear data
        end
    end
end
if options.CT_attenuation && (~isfield(options,'attImageOriented') || ~options.attImageOriented)
    if size(options.vaimennus,1) ~= options.Nx(1) || size(options.vaimennus,2) ~= options.Ny(1) || size(options.vaimennus,3) ~= options.Nz(1)
        if size(options.vaimennus,1) ~= options.N(1)
            warning('Error: Attenuation data is of different size than the reconstructed image. Attempting resize.')
            try
                options.vaimennus = resizeVolume3D(options.vaimennus, [options.Nx(1), options.Ny(1), options.Nz(1)]);
            catch ME
                error('Resize failed!')
            end
        end
    end
    options.vaimennus = options.vaimennus(:);
    if isfield(options,'rotateAttImage') && options.rotateAttImage ~= 0
        atn = reshape(options.vaimennus, options.Nx(1), options.Ny(1), options.Nz(1));
        atn = rot90(atn,options.rotateAttImage);
        options.vaimennus = atn(:);
    end
    if isfield(options,'flipAttImageXY') && options.flipAttImageXY
        atn = reshape(options.vaimennus, options.Nx(1), options.Ny(1), options.Nz(1));
        atn = fliplr(atn);
        options.vaimennus = atn(:);
    end
    if isfield(options,'flipAttImageZ') && options.flipAttImageZ
        atn = reshape(options.vaimennus, options.Nx(1), options.Ny(1), options.Nz(1));
        atn = flip(atn,3);
        options.vaimennus = atn(:);
    end
    options.attImageOriented = true;
end
end
