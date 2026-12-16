function zRing = sssRingPositions(options)
%SSSRINGPOSITIONS Axial position (mm) of every detector ring, exactly as OMEGA places them
% The single scatter simulation needs the axial coordinate of each individual ring. It is taken
% from OMEGA's own span-1 sinogram coordinates (SINOGRAM_COORDINATES_3D with span = 1 and one
% plane per ring pair, which includes the ring gaps). For span 1 the plane m = (t-1)*rings + j has
% z1 = ring t and z2 = ring j, so planes 1 .. rings (t = 1) have z2 = ring 1 .. rings.
%
% INPUT:
%   options = OMEGA options struct (rings, cr_pz, ringGaps, cryst_per_block_axial, nLayers).
%
% OUTPUT:
%   zRing   = rings x 1 axial ring coordinates in the same coordinate system as options.z.
%
% See also SINOGRAM_COORDINATES_3D, SINOGRAMRINGPAIRS, SSSCHECKRINGPAIRS, COMPUTERAWSSS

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

rings = double(options.rings);
opt1 = options;
opt1.span = 1;
opt1.TotSinos = rings^2;
opt1.NSinos = rings^2;
zs1 = sinogram_coordinates_3D(opt1);
zRing = double(zs1(1 : rings, 2));
end
