function [spWorld, spMu] = sampleScatterPoints(mu, nbr, mu_limit, d, b, N, jitter, shuffle)
%SAMPLESCATTERPOINTS Distributes single scatter simulation (SSS) scatter points
% Overlays a regular nbr x nbr x nbr grid on the attenuation image, places one
% randomly jittered point inside each grid cell, and keeps the points that fall
% in attenuating material (mu > mu_limit). Port of ScaP_3D.m / PixelValues_3D.m
% generalized to OMEGA's (possibly anisotropic) voxel sizes and coordinate
% system.
%
% INPUTS:
%   mu       = Attenuation image (mu at 511 keV, 1/mm), Nx x Ny x Nz (or vector).
%   nbr      = Grid resolution per dimension, up to nbr^3 candidate points.
%   mu_limit = Lowest accepted attenuation coefficient (1/mm). Points below are
%              rejected (i.e. outside the object).
%   d        = [dx dy dz] voxel size (mm).
%   b        = [bx by bz] coordinates of the lower FOV corner (mm), i.e. the
%              same origin the reconstruction/projector uses.
%   N        = [Nx Ny Nz] image size.
%   jitter   = (Optional) true to place the point at a deterministic pseudo-random position inside its
%              grid cell instead of the cell center. Default false (cell centers). The position is a
%              hash of the grid index (no rand), so MATLAB and Python give identical points.
%   shuffle  = (Optional) true to return the points in a fixed pseudo-random order instead of
%              the raster order (used by the double scatter). Default false.
%
% OUTPUTS:
%   spWorld  = Scatter point coordinates in the reconstruction (world) coordinate
%              system, nPoints x 3 (mm). These are directly usable as the s
%              endpoint of the SSS ray sums.
%   spMu     = Attenuation coefficient (mu at 511 keV) at each scatter point,
%              nPoints x 1.
%
% See also COMPUTERAWSSS, COMPUTEPETSCATTERESTIMATE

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

Nx = double(N(1)); Ny = double(N(2)); Nz = double(N(3));
mu = reshape(double(mu), Nx, Ny, Nz);
% All arithmetic below is done in double, whatever the class of d and b (single inputs would otherwise
% make MATLAB compute in single precision while Python computes in double)
dx = double(d(1)); dy = double(d(2)); dz = double(d(3));
nbr = double(nbr);

% Grid cell edges in image space [0, N*d] for each dimension. linspace is deliberately NOT used: MATLAB and numpy
% round it differently, and the cell centers very often fall exactly on voxel boundaries, so a one ulp
% difference changes the floor() below and hence which voxel (and how many points) is picked. The edges are
% formed with the same plain operations ((k * L) / nbr) in MATLAB and Python, so they are equal.
xEdges = (0 : nbr) * (Nx * dx) / nbr;
yEdges = (0 : nbr) * (Ny * dy) / nbr;
zEdges = (0 : nbr) * (Nz * dz) / nbr;

[XX, YY, ZZ] = meshgrid(xEdges(1:end-1), yEdges(1:end-1), zEdges(1:end-1));
XX = XX(:); YY = YY(:); ZZ = ZZ(:);

% One point per grid cell. Deterministic cell centers by default: with only a few
% thousand scatter points, random jitter makes the contribution of each point differ
% between neighboring LORs, which shows up as Monte-Carlo style mottling in the
% estimated sinogram. Pass jitter = true to place the points at jittered positions in their cells.
%
% The jitter is deterministic and RNG free: the offset of candidate grid point i (0-based, in the raster
% order of the meshgrid below, i.e. before the points outside the object are removed) along axis a (0, 1, 2)
% is u = H(3*i + a + 1 xor 0x9E3779B9) / 2^32, where H is the same bijective 32-bit mixer ("lowbias32") as
% in the shuffle below. This makes MATLAB and Python (scatterSSS.py) produce exactly the same points, which
% rand / numpy's random generator cannot do, and the xor constant decorrelates the jitter from the order of
% the shuffle. The jitter is needed for the double scatter: on a regular grid every scatter point pair is
% separated by a lattice vector, so the pair directions S1 -> S2 are quantized and the 1/R^2 weighted double
% scatter picks up an angular (harmonics 2 and 4) artifact. Jittering the points makes the directions
% continuous. u lies in [0, 1), so each point stays inside its own cell and hence inside the image.
if nargin < 7 || isempty(jitter)
    jitter = false;
end
cx = (Nx * dx) / nbr;
cy = (Ny * dy) / nbr;
cz = (Nz * dz) / nbr;
np = numel(XX);
if jitter
    idx3 = 3 * uint64((0 : np - 1)');
    px = XX + cx * jitterUnit(idx3 + uint64(1));
    py = YY + cy * jitterUnit(idx3 + uint64(2));
    pz = ZZ + cz * jitterUnit(idx3 + uint64(3));
else
    px = XX + cx * 0.5;
    py = YY + cy * 0.5;
    pz = ZZ + cz * 0.5;
end

% Nearest-voxel indices for the attenuation lookup (image space, origin at 0)
ix = floor(px / dx) + 1;
iy = floor(py / dy) + 1;
iz = floor(pz / dz) + 1;
inside = ix >= 1 & ix <= Nx & iy >= 1 & iy <= Ny & iz >= 1 & iz <= Nz;
ix = ix(inside); iy = iy(inside); iz = iz(inside);
px = px(inside); py = py(inside); pz = pz(inside);

% mu at each point. Keep only attenuating points
vals = mu(sub2ind([Nx, Ny, Nz], ix, iy, iz));
keep = vals > mu_limit;

% Convert to world coordinates (image space + lower FOV corner)
spWorld = [px(keep) + double(b(1)), py(keep) + double(b(2)), pz(keep) + double(b(3))];
spMu    = vals(keep);

% Optional deterministic shuffle. The order is given by sorting a bijective 32-bit integer hash
% (the "lowbias32" mixer) of the point index. It is RNG free and uses only integer operations, so it
% does not depend on rng/randperm or on numpy's RandomState: MATLAB and Python (scatterSSS.py)
% produce exactly the same order and hence the same double scatter pairs. Each product stays below
% 2^64 (no uint64 saturation) and the mixer is a bijection, so the keys are unique and the sort order is
% unambiguous. Do NOT use a multiplicative (Fibonacci) hash, i.e. sorting by mod(i*2654435761, 2^32):
% it is a low-discrepancy sequence, whose neighbors in the list are at near-constant raster offsets. The double
% scatter pairs a point with partners a fixed stride away in the list and needs effectively random
% partners. With the Fibonacci order the pairs had near-constant displacement vectors (95 distinct
% ones instead of ~950) and the double scatter was biased by about 45%.
if nargin >= 8 && ~isempty(shuffle) && shuffle && size(spWorld, 1) > 1
    nSp = size(spWorld, 1);
    key = uint64(0 : nSp - 1);
    key = bitxor(key, bitshift(key, -16)); key = mod(key .* uint64(2146121005), uint64(2^32));   % 0x7feb352d
    key = bitxor(key, bitshift(key, -15)); key = mod(key .* uint64(2221713035), uint64(2^32));   % 0x846ca68b
    key = bitxor(key, bitshift(key, -16));
    [~, perm] = sort(key, 'ascend');
    spWorld = spWorld(perm, :);
    spMu = spMu(perm);
end
end

function u = jitterUnit(k)
% Deterministic uniform numbers in [0, 1) from the integer keys k (uint64, below 2^32): the lowbias32 mixer
% applied to bitxor(k, 0x9E3779B9), divided by 2^32. Each product stays below 2^64 (no uint64 saturation).
key = bitxor(k, uint64(2654435769));                                                         % 0x9E3779B9
key = bitxor(key, bitshift(key, -16)); key = mod(key .* uint64(2146121005), uint64(2^32));   % 0x7feb352d
key = bitxor(key, bitshift(key, -15)); key = mod(key .* uint64(2221713035), uint64(2^32));   % 0x846ca68b
key = bitxor(key, bitshift(key, -16));
u = double(key) / 2^32;
end
