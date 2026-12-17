function out = cropToMask(options, res, varargin)
%CROPTOMASK Describes a volume cropped to the bounding box of an autoMaskCT or autoMaskAttenuation result
%   The bounding box of the result of autoMaskCT or autoMaskAttenuation is
%   enlarged by pad voxels on every side (clipped to the grid). The options
%   struct is not modified. The voxel size is unchanged. Assign the returned
%   values to the options to reconstruct only the cropped volume.
%
%   The voxel edges along x run from -FOVa_x / 2 + oOffsetX to
%   FOVa_x / 2 + oOffsetX (computePixelSize.m), likewise for y and z, so the
%   offset of the crop is oOffsetX + (0.5 * (lo + hi) - Nx / 2) * dx, where
%   lo and hi are the zero-based start and (exclusive) end of the crop.
%   Examples:
%       out = cropToMask(options, res);
%       out = cropToMask(options, res, 8);
%       options.Nx = out.Nx; options.Ny = out.Ny; options.Nz = out.Nz;
%       options.FOVa_x = out.FOVa_x; options.FOVa_y = out.FOVa_y;
%       options.axial_fov = out.axial_fov; options.oOffsetX = out.oOffsetX;
%       options.oOffsetY = out.oOffsetY; options.oOffsetZ = out.oOffsetZ;
%       options.maskBP = out.maskBP;
%       % With the result of autoMaskAttenuation (PET and SPECT) also
%       options.vaimennus = out.vaimennus;
%       names = fieldnames(out.attenuationOptions);
%       for k = 1 : numel(names), options.(names{k}) = out.attenuationOptions.(names{k}); end
%       % and for SPECT
%       names = fieldnames(out.ellipseOptions);
%       for k = 1 : numel(names), options.(names{k}) = out.ellipseOptions.(names{k}); end
%   Inputs:
%       options = The options struct
%       res = The struct returned by autoMaskCT or autoMaskAttenuation
%       pad = (Optional) Number of voxels added on every side, default 4
%   Outputs:
%       out = Struct with the fields Nx, Ny, Nz, FOVa_x, FOVa_y,
%       axial_fov, oOffsetX, oOffsetY, oOffsetZ (of the cropped volume),
%       maskBP (the mask cropped the same way, 2D or 3D as in res; a
%       transaxial Nx x Ny maskBP, e.g. with largeDim, is cropped in x and y
%       only, while the grid and the attenuation map are cropped in z as well,
%       by the z range of res.bbox), ix, iy, iz (the 1-based index vectors
%       that locate the cropped volume inside the full grid) and fullN (the
%       size [Nx Ny Nz] of the full grid, uncropImage pads a reconstruction
%       of the crop back to it).
%       If res has a non-empty field attenuation (autoMaskAttenuation, PET
%       and SPECT), out also has
%           vaimennus = The processed attenuation map cropped with the same
%           index ranges (single, Nx x Ny x Nz of the crop)
%           attenuationOptions = Struct of option values to assign together
%           with vaimennus so that OMEGA uses the cropped map as it is:
%           CT_attenuation true (the map is an image), attenuation_correction
%           true, rotateAttImage 0, flipAttImageXY false, flipAttImageZ false
%           (the map is already in the orientation of the projector and
%           loadCorrections would rotate or flip it again) and attIncm false
%           (the map is already in 1/mm). No resize happens because the map
%           has the size of the cropped grid. If vaimennus is set OMEGA does
%           not read a file option (attenuation_datafile, fpathCT)
%       For SPECT data (options.SPECT) out also has
%           ellipseOptions = Struct with ellipseRadiusX/Y/Z,
%           ellipseCenterX/Y/Z and ellipseCenterOffsetApplied (false): assign
%           them as well, they keep the ray-clipping box of the full grid
%           (SPECT rays are clipped to the box ellipseCenter +- ellipseRadius,
%           which setMissingValues derives from the FOV and oOffset, a
%           cropped grid alone would change the ray set)
%       For SPECT data the projectorClass constructor rotates (offangle) and
%       flips (flipImageX along dimension 2, flipImageY along dimension 1,
%       flipImageZ along dimension 3) a given options.vaimennus, but the
%       processed map of the result is already in the orientation of the
%       projector. The flips are undone by returning vaimennus flipped the
%       same way once more, so that OMEGA's own flip restores the crop in the
%       orientation of the projector. The rotation about the centre of the
%       cropped grid cannot be undone: for SPECT data with offangle other
%       than 0 an error is given if res has an attenuation field (remove the
%       field from res to get the grid values only)
%       Results without attenuation (CT) return the same fields as before
%       For SPECT data with the rotation-based projector (projector_type 6, or
%       a two-digit type with a digit 6) an error is given for every result:
%       reconstructing a cropped volume with it gives wrong images
%
% See also autoMaskCT, autoMaskAttenuation, uncropImage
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

if nargin >= 3 && ~isempty(varargin{1})
    pad = varargin{1};
else
    pad = 4;
end
if isfield(options, 'SPECT') && ~isempty(options.SPECT) && logical(options.SPECT(1)) && isfield(options, 'projector_type') && ~isempty(options.projector_type)
    pt = double(options.projector_type(1));
    if pt == 6 || (pt >= 10 && pt <= 99 && (floor(pt / 10) == 6 || mod(pt, 10) == 6))
        error('cropToMask does not support the rotation-based SPECT projector (projector_type 6): reconstructing a cropped volume with it gives wrong images.')
    end
end
N = [double(options.Nx(1)), double(options.Ny(1)), double(options.Nz(1))];
FOV = [double(options.FOVa_x(1)), double(options.FOVa_y(1)), double(options.axial_fov(1))];
off = [0 0 0];
names = {'oOffsetX', 'oOffsetY', 'oOffsetZ'};
for k = 1 : 3
    if isfield(options, names{k}) && ~isempty(options.(names{k}))
        off(k) = double(options.(names{k})(1));
    end
end
b = res.bbox;
lo = zeros(1, 3);
hi = zeros(1, 3);
for k = 1 : 3
    lo(k) = max(1, b(2 * k - 1) - pad);
    hi(k) = min(N(k), b(2 * k) + pad);
end
d = FOV ./ N;
Nn = hi - lo + 1;
offNew = off + (0.5 * ((lo - 1) + hi) - N / 2) .* d;
if ndims(res.maskBP) == 3 && size(res.maskBP, 3) > 1
    maskBP = res.maskBP(lo(1) : hi(1), lo(2) : hi(2), lo(3) : hi(3));
else
    maskBP = res.maskBP(lo(1) : hi(1), lo(2) : hi(2));
end
out = struct('Nx', Nn(1), 'Ny', Nn(2), 'Nz', Nn(3), 'FOVa_x', Nn(1) * d(1), 'FOVa_y', Nn(2) * d(2), ...
    'axial_fov', Nn(3) * d(3), 'oOffsetX', offNew(1), 'oOffsetY', offNew(2), 'oOffsetZ', offNew(3), ...
    'maskBP', maskBP, 'ix', lo(1) : hi(1), 'iy', lo(2) : hi(2), 'iz', lo(3) : hi(3), 'fullN', N);
if isfield(res, 'attenuation') && ~isempty(res.attenuation)
    isSPECT = isfield(options, 'SPECT') && ~isempty(options.SPECT) && logical(options.SPECT(1));
    va = res.attenuation(lo(1) : hi(1), lo(2) : hi(2), lo(3) : hi(3));
    if isSPECT
        if isfield(options, 'offangle') && ~isempty(options.offangle) && options.offangle(1) ~= 0
            error(['cropToMask: the cropped attenuation map would be rotated a second time by the projectorClass constructor (offangle = ' ...
                num2str(options.offangle(1)) ') about the centre of the cropped grid, which cannot be undone, so the attenuation crop is not ' ...
                'supported for SPECT data with offangle other than 0. Remove the attenuation field from the result to get the grid values only.'])
        end
        % The constructor flips a given options.vaimennus (projectorClass.m) but the processed map is already in the projector
        % orientation: flip the crop once more (a flip is its own inverse) so that the constructor restores it
        if isfield(options, 'flipImageX') && ~isempty(options.flipImageX) && logical(options.flipImageX(1))
            va = flip(va, 2);
        end
        if isfield(options, 'flipImageY') && ~isempty(options.flipImageY) && logical(options.flipImageY(1))
            va = flip(va, 1);
        end
        if isfield(options, 'flipImageZ') && ~isempty(options.flipImageZ) && logical(options.flipImageZ(1))
            va = flip(va, 3);
        end
    end
    out.vaimennus = single(va);
    out.attenuationOptions = struct('CT_attenuation', true, 'attenuation_correction', true, 'rotateAttImage', 0, ...
        'flipAttImageXY', false, 'flipAttImageZ', false, 'attIncm', false);
    if isSPECT
        % setMissingValues derives the radii FOV / 2 of the (cropped) grid if they are missing and adds oOffset to the centre
        % if ellipseCenterOffsetApplied is not true. The cropped grid must keep the box of the full grid, otherwise the ray set
        % changes: radii of the full grid, centre = full-grid centre - new offset (OMEGA adds the new offset again)
        rad = FOV / 2;
        if isfield(options, 'ellipseRadiusX') && isfield(options, 'ellipseRadiusY') && isfield(options, 'ellipseRadiusZ')
            rad = [firstPositive(options.ellipseRadiusX, rad(1)), firstPositive(options.ellipseRadiusY, rad(2)), ...
                firstPositive(options.ellipseRadiusZ, rad(3))];
        end
        cen = [0 0 0];
        cn = {'ellipseCenterX', 'ellipseCenterY', 'ellipseCenterZ'};
        for k = 1 : 3
            if isfield(options, cn{k}) && ~isempty(options.(cn{k}))
                cen(k) = double(options.(cn{k})(1));
            end
        end
        if ~(isfield(options, 'ellipseCenterOffsetApplied') && ~isempty(options.ellipseCenterOffsetApplied) && logical(options.ellipseCenterOffsetApplied(1)))
            cen = cen + off;
        end
        out.ellipseOptions = struct('ellipseRadiusX', rad(1), 'ellipseRadiusY', rad(2), 'ellipseRadiusZ', rad(3), ...
            'ellipseCenterX', cen(1) - offNew(1), 'ellipseCenterY', cen(2) - offNew(2), 'ellipseCenterZ', cen(3) - offNew(3), ...
            'ellipseCenterOffsetApplied', false);
    end
end
end


function v = firstPositive(x, default)
% First element of x if it is positive, otherwise default
if isempty(x) || double(x(1)) <= 0
    v = default;
else
    v = double(x(1));
end
end
