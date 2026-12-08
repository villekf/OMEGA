function maxDev = sssCheckRingPairs(zRing, ringPairs, pairStart, pairCount, z, cr_pz)
%SSSCHECKRINGPAIRS Verify that the ring pairs reproduce the axial coordinates of the sinogram planes
% The single scatter simulation sums over the individual ring pairs of every sinogram plane and
% attaches the first pair column to detector A = (x1, y1), which carries z1, and the second to
% detector B = (x2, y2) with z2. For every plane the mean of zRing over column 1 has therefore to
% equal that plane's z1, and over column 2 its z2. A mismatch means that the plane order or the
% axial layout of the data is not OMEGA's own (or that the pairs are swapped), and the scatter
% would silently be simulated at the wrong axial positions. The coordinates z have to be given in
% the natural plane order of the sinograms: the subset order of subset_type >= 8, in which
% projectorClass permutes options.z, is undone by the caller (see reconstructions_main).
%
% INPUTS:
%   zRing     = rings x 1 ring positions (SSSRINGPOSITIONS).
%   ringPairs = M x 2 ring pairs (SINOGRAMRINGPAIRS), column 1 at z1, column 2 at z2.
%   pairStart = NSinos x 1, 1-based index of each plane's first pair in ringPairs.
%   pairCount = NSinos x 1, number of ring pairs of each plane.
%   z         = Interleaved plane coordinates [z1 z2 z1 z2 ...] (options.z).
%   cr_pz     = Axial crystal pitch (mm), the tolerance is 1e-3 * cr_pz.
%
% OUTPUT:
%   maxDev    = Largest deviation (mm) over the planes with a finite coordinate.
%
% Raises an error if maxDev exceeds the tolerance.
%
% See also SINOGRAMRINGPAIRS, SSSRINGPOSITIONS, COMPUTERAWSSS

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

pairStart = double(pairStart(:));
pairCount = double(pairCount(:));
nPl = numel(pairCount);
z = double(z(:));
z1 = z(2 * (0 : nPl - 1)' + 1);
z2 = z(2 * (0 : nPl - 1)' + 2);
% Plane of each pair (the pairs of a plane are contiguous)
plane = zeros(size(ringPairs, 1), 1);
for p = 1 : nPl
    plane(pairStart(p) : pairStart(p) + pairCount(p) - 1) = p;
end
mA = accumarray(plane, zRing(ringPairs(:, 1)), [nPl 1]) ./ pairCount;
mB = accumarray(plane, zRing(ringPairs(:, 2)), [nPl 1]) ./ pairCount;
% Planes without ring pairs are Inf in z and carry no information
ok = isfinite(z1) & isfinite(z2);
if any(ok)
    maxDev = max(max(abs(mA(ok) - z1(ok)), abs(mB(ok) - z2(ok))));
else
    maxDev = 0;
end
tol = 1e-3 * double(cr_pz);
if maxDev > tol
    error(['computeRawSSS: the axial ring pairs do not reproduce the sinogram plane coordinates ' ...
        '(max deviation %.4g mm, tolerance %.4g mm). The ring pairs assume the plane order and axial layout of ' ...
        'OMEGA''s own sinograms (natural plane order, not the subset order of subset_type >= 8), so the SSS cannot be used with ' ...
        'sinograms that have another plane order or axial layout.'], ...
        maxDev, tol)
end
end
