function out = uncropImage(image, crop, varargin)
%UNCROPIMAGE Pads an image of the cropped grid of cropToMask back to the full grid
%   Returns an array of the size of the full grid (crop.fullN) filled with
%   fillValue (default 0, which is air for CT), where image is placed at the
%   index ranges crop.ix, crop.iy and crop.iz. Use it with cropToMask:
%   reconstruct the cropped grid, then call uncropImage to get the image on
%   the original grid.
%
%   The image can be a flat vector with Nx * Ny * Nz of the crop elements (or
%   a multiple of that, k volumes one after another), an array Nx x Ny x Nz
%   of the crop or an array with extra trailing dimensions, Nx x Ny x Nz x k
%   (e.g. several iterations or time steps). A flat vector gives a flat
%   vector of the same orientation (column or row), otherwise the output has
%   the size [full Nx, Ny, Nz, trailing dimensions of the image]. The class
%   of the image is kept. An error is given if the size of the image does
%   not match the crop.
%   Examples:
%       crop = cropToMask(options, res, 4);
%       % ... reconstruct the cropped grid ...
%       pz = uncropImage(pz, crop);
%       pz = uncropImage(pz, crop, NaN);
%   Inputs:
%       image = The reconstructed image of the cropped grid
%       crop = The struct returned by cropToMask
%       fillValue = (Optional) Value of the voxels outside the crop, default 0
%   Outputs:
%       out = The image on the full grid
%
% See also cropToMask, autoMaskCT, autoMaskAttenuation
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
    fillValue = varargin{1};
else
    fillValue = 0;
end
if ~isstruct(crop) || ~all(isfield(crop, {'ix', 'iy', 'iz', 'fullN'}))
    error('uncropImage: crop must be the struct returned by cropToMask (fields ix, iy, iz and fullN).')
end
n = [numel(crop.ix), numel(crop.iy), numel(crop.iz)];
full = double(crop.fullN(:))';
nCrop = prod(n);
sz = size(image);
if numel(sz) >= 3 && isequal(sz(1 : 3), n)
    isFlat = false;
    trailing = sz(4 : end);
    vol = image;
elseif isvector(image) && numel(image) >= nCrop && mod(numel(image), nCrop) == 0
    isFlat = true;
    k = numel(image) / nCrop;
    trailing = k;
    vol = reshape(image, [n k]);
else
    error(['uncropImage: the size of the image [' num2str(sz) '] does not match the cropped grid [' num2str(n) ...
        '] (expected a flat vector, Nx x Ny x Nz or Nx x Ny x Nz x ... of the cropped grid).'])
end
if islogical(image)
    out = false([full trailing]);
else
    out = zeros([full trailing], class(image));
end
if fillValue ~= 0 || isnan(fillValue)
    out(:) = fillValue;
end
out(crop.ix, crop.iy, crop.iz, :) = vol(:, :, :, :);
if isFlat
    if size(image, 1) == 1
        out = reshape(out, 1, []);
    else
        out = reshape(out, [], 1);
    end
end
end
