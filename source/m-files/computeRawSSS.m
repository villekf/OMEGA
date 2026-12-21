function [scatterScaled, scatterRaw, tailMask] = computeRawSSS(options, image, x, z, prompts, randoms, tailMargin, eff)
%COMPUTERAWSSS Single scatter simulation (SSS) scatter sinogram
% Simulates the single scatter distribution for the given activity image and
% the attenuation image (options.vaimennus), scales it to the measured data in
% the scatter tails, and returns the scaled estimate as a full sinogram
% together with the raw (unscaled) estimate and the scatter-tail mask.
%
% This is the GPU-accelerated core of the SSS scatter correction. It reuses
% OMEGA's projector assets:
%   - the detector coordinates x and z already set up for the reconstruction,
%     which are passed to the device as-is and turned into LOR endpoints inside
%     the kernel (OMEGA's own getDetectorCoordinatesFullSinogram),
%   - the existing Siddon ray tracer, through the SSS device kernels
%     (projectorTypeSSS.cl, compiled from the shared OpenCL/CUDA/HIP sources with
%     the SSS preprocessor definition) launched by ProjectorClass::computeSSS.
%
% Everything that scales with the sinogram size is done on the device: the
% scatter is simulated for every options.coarseness_factor:th RADIAL bin (all
% angles and planes), the expansion of that coarse estimate to the full
% sinogram plus the construction of the scatter-tail mask are done by a second
% kernel, and the tail scaling itself (see SCALESCATTERESTIMATE for the
% algorithm) is performed on the device with ArrayFire. Only the final
% sinogram(s) are transferred back.
%
% The host is left with the work that does not scale with the sinogram: the
% scatter point sampling (options.nbr^3 candidates, i.e. a few thousand points)
% and a handful of scalars. Moving those to the device would cost more in
% transfers and launches than it could save.
%
% INPUTS:
%   options    = OMEGA options/param struct (geometry, options.vaimennus and the
%                SSS parameters coarseness_factor, nbr, E_LLD, Delta_E,
%                scatterScale, use_device, use_CUDA, verbose).
%                options.scatterScale selects the tail fit: 0 = one global tail
%                least-squares factor, 1 = a separate factor per axial (direct)
%                plane (planes grouped by the axial midpoint of their ring pairs),
%                smoothed. See SCALESCATTERESTIMATE.
%                options.mu_limit = lowest attenuation coefficient (1/mm) accepted
%                as scattering material, default 1e-3.
%                options.sssMaskOpening = radius (mm) of the morphological opening
%                that removes thin structures (the patient bed) from the attenuation
%                image used for the scatter-tail MASK, default 6. 0 = off: the tail
%                mask is built from the full options.vaimennus. The scatter
%                simulation itself always uses the full options.vaimennus. See
%                SSSMASKATTENUATION.
%                options.sssMaskAttenuation = (optional) attenuation image used only
%                for the tail mask, e.g. the mu-map without the bed. Same number of
%                voxels as options.vaimennus. Takes precedence over sssMaskOpening.
%                options.sssDetEffExponent = exponent p of the energy-dependent
%                detection efficiency (511/E)^p, relative to 511 keV, that multiplies
%                the energy-window acceptance of every photon (the photopeak
%                efficiency rises at lower energy, Ollinger 1996, Watson TOF-SSS),
%                default 0 = off (no energy dependence beyond the energy window).
%                options.DSSAngleStep, options.DSSPlaneStep = angle/plane step of the
%                double scatter LOR grid (default 4 for both, only used with
%                options.useDSS). The double scatter (sampled pairs and the analytic
%                near field) is evaluated on every DSSAngleStep:th sinogram angle and
%                every DSSPlaneStep:th plane of each segment and interpolated in
%                between (linearly in angle and plane, on per-ring-pair values). 1 =
%                every angle/plane. The radial dimension is never thinned.
%   image      = The current activity image (Nx x Ny x Nz).
%   x          = Transaxial detector coordinates (4 per transaxial sinogram bin).
%   z          = Axial detector coordinates (2 per sinogram plane).
%   prompts    = Measured prompt sinogram (same size as options.SinM), used for
%                the on-device tail scaling.
%   randoms    = Randoms/delayed estimate or empty when no randoms correction is
%                used. Either the size of prompts or, with TOF data, the NON-TOF
%                size Ndist*Nang*NSinos (the usual delayed-coincidence sinogram),
%                which is then spread uniformly over the TOF bins.
%   tailMargin = (Optional) Radial guard band (in bins) between the object edge
%                and the tail. Default 4.
%   eff        = (Optional) Per-LOR detector efficiency e, Ndist*Nang*NSinos
%                entries (NOT TOF dimensioned), or empty (default, no
%                efficiency). e is the factor that multiplies the forward
%                projection in OMEGA's reconstruction model,
%                ybar = e .* (A x) + scatter + randoms, see SSSEFFICIENCY. When
%                given, the tail fit is done on e .* s (s = the raw estimate)
%                and the scaled estimate is lambda * e .* s.
%
% OUTPUTS:
%   scatterScaled = SSS scatter sinogram, scaled to the measured data in the
%                   scatter tails (same size as options.SinM). It is in
%                   MEASURED units: it includes the detector efficiency when
%                   eff is given (and then must not be divided by the
%                   normalization again), and is the plain scaled estimate
%                   without efficiency otherwise.
%   scatterRaw    = (Optional) The unscaled SSS scatter sinogram. It never
%                   includes the efficiency, whether or not eff is given.
%   tailMask      = (Optional) Logical scatter-only mask (same size as
%                   options.SinM).
%
% See also COMPUTEPETSCATTERESTIMATE, SAMPLESCATTERPOINTS, SCALESCATTERESTIMATE, SSSEFFICIENCY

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

if nargin < 8
    eff = [];
end
if nargin < 7 || isempty(tailMargin)
    tailMargin = 4;
end
if nargin < 6
    randoms = [];
end

% ---- Geometry ----
Nx = double(options.Nx(1)); Ny = double(options.Ny(1)); Nz = double(options.Nz(1));
dx = double(options.dx(1)); dy = double(options.dy(1)); dz = double(options.dz(1));
bx = double(options.bx(1)); by = double(options.by(1)); bz = double(options.bz(1));
Ndist  = double(options.Ndist);
Nang   = double(options.Nang);
NSinos = double(options.NSinos);
coarse = double(options.coarseness_factor);
nbr    = double(options.nbr);

nVoxels = Nx * Ny * Nz;
if numel(options.vaimennus) ~= nVoxels
    error('computeRawSSS: the attenuation image options.vaimennus has %d elements, expected Nx*Ny*Nz = %d.', numel(options.vaimennus), nVoxels)
end
if numel(image) ~= nVoxels
    error('computeRawSSS: the activity image has %d elements, expected Nx*Ny*Nz = %d.', numel(image), nVoxels)
end
mu = reshape(double(options.vaimennus), Nx, Ny, Nz);
if any(~isfinite(mu(:))) || any(mu(:) < 0)
    error(['computeRawSSS: the attenuation image options.vaimennus contains negative or non-finite (NaN, Inf) values ' ...
        '(minimum %g 1/mm). The attenuation coefficients have to be non-negative.'], min(mu(:)))
end

% ---- Scatter points (host: small, does not scale with the sinogram) ----
% Attenuating-material threshold (1/mm). A threshold relative to the maximum is
% fragile: a few dense voxels (bone, a metal insert, or reconstruction noise) drag
% the maximum well above soft tissue and the limit then admits near-air voxels as
% scatter points, which spreads the estimate too far radially. Prefer an explicit
% absolute value. The default is 1e-3 1/mm: safely below any tissue (water at 511 keV is
% 0.0096 1/mm, lung about 0.0025 1/mm) but well above air (about 1e-5 1/mm). 
if isfield(options, 'mu_limit') && ~isempty(options.mu_limit) && options.mu_limit > 0
    mu_limit = double(options.mu_limit);
else
    mu_limit = 1e-3;
end
if max(mu(:)) <= mu_limit
    % Nothing would be kept (e.g. an attenuation map in unexpected units), fall back
    % to the relative threshold so the simulation still has scatter points.
    mu_limit = 0.02 * max(mu(:));
    warning(['computeRawSSS: no voxel exceeds the attenuation threshold, falling back to a relative limit. ' ...
        'Check that options.vaimennus is in 1/mm (water at 511 keV is about 0.0096 1/mm).'])
end
% Attenuation image for the scatter-tail mask only (thin structures such as the patient bed removed, see
% SSSMASKATTENUATION). Empty = the kernel builds the tail mask from mu itself.
muMask = sssMaskAttenuation(mu, options, mu_limit);
if ~isempty(muMask) && ~any(muMask(:))
    % An all-zero mask image would leave no object, so every LOR would be a tail LOR. Without a mask image the kernel builds the
    % tail mask from the physics image mu itself.
    warning(['computeRawSSS: the attenuation image of the scatter-tail mask (options.sssMaskAttenuation or the opening of ' ...
        'options.vaimennus with options.sssMaskOpening) is all zero. Calling the simulation without a mask image: ' ...
        'the tail is defined by the attenuation image options.vaimennus.'])
    muMask = [];
end
maskIn = single(muMask(:));
% Exponent of the energy-dependent detection efficiency (511/E)^p; 0 = off (the old behavior).
sssDetEff = 0;
if isfield(options, 'sssDetEffExponent') && ~isempty(options.sssDetEffExponent)
    sssDetEff = double(options.sssDetEffExponent);
end
if ~isscalar(sssDetEff) || ~isfinite(sssDetEff)
    error('computeRawSSS: options.sssDetEffExponent must be a finite scalar.')
end
useDSS = isfield(options, 'useDSS') && ~isempty(options.useDSS) && options.useDSS;
% Scatter point jitter: unset (empty) means on for the double scatter and off otherwise. An explicit
% true/false wins. On a regular grid all scatter point pair directions are lattice vectors, which gives the
% double scatter an angular artifact. The (deterministic) jitter makes the directions continuous. The
% single scatter alone keeps the cell centers, so its output is unchanged.
if isfield(options, 'scatterPointJitter') && ~isempty(options.scatterPointJitter)
    spJitter = logical(options.scatterPointJitter);
else
    spJitter = logical(useDSS);
end
% Optional double scatter (Watson et al. 2020). The scatter points are generated in raster
% order, so they are shuffled (last argument): the double scatter pairs a point with partners a
% fixed stride away in the list, and only a shuffled list makes those partners spread through the
% volume rather than being immediate neighbors. The shuffle is a deterministic, RNG-free
% permutation (see SAMPLESCATTERPOINTS) so that repeated runs, and MATLAB and Python, agree exactly.
[spWorld, spMu] = sampleScatterPoints(mu, nbr, mu_limit, [dx dy dz], [bx by bz], [Nx Ny Nz], spJitter, useDSS);
nScatter = size(spWorld, 1);
if nScatter == 0
    error(['computeRawSSS: no scatter point was found: no sampled voxel of the attenuation image exceeds mu_limit = %g 1/mm ' ...
        '(the maximum of the attenuation image is %g 1/mm, water at 511 keV is about 0.0096 1/mm). Check the units of the ' ...
        'attenuation image (options.attIncm = true is needed if it is in 1/cm), its orientation and size, and options.mu_limit and ' ...
        'options.nbr (the points are sampled on an nbr x nbr x nbr grid).'], mu_limit, max(mu(:)))
end
if isfield(options, 'nDSSpairs') && ~isempty(options.nDSSpairs)
    nDSSpairs = double(options.nDSSpairs);
else
    nDSSpairs = 8;
end
if isfield(options, 'DSSRs') && ~isempty(options.DSSRs)
    DSSRs = double(options.DSSRs);
else
    DSSRs = 25;                                              % 2.5 cm, the value used in the paper
end
% Angle/plane step of the thinned LOR grid of the double scatter (the double scatter is interpolated in between)
if isfield(options, 'DSSAngleStep') && ~isempty(options.DSSAngleStep)
    DSSAngleStep = double(options.DSSAngleStep);
else
    DSSAngleStep = 4;
end
if isfield(options, 'DSSPlaneStep') && ~isempty(options.DSSPlaneStep)
    DSSPlaneStep = double(options.DSSPlaneStep);
else
    DSSPlaneStep = 4;
end
if ~isscalar(DSSAngleStep) || ~isscalar(DSSPlaneStep) || ~(DSSAngleStep >= 1) || ~(DSSPlaneStep >= 1) ...
        || DSSAngleStep ~= round(DSSAngleStep) || DSSPlaneStep ~= round(DSSPlaneStep)
    error('computeRawSSS: options.DSSAngleStep and options.DSSPlaneStep must be integers >= 1.')
end

% ---- Sampled LORs and the deduplicated detector grid ----
% The LORs are sampled by taking every coarse:th RADIAL bin (all angles and all
% planes are kept). The endpoints of those LORs are then deduplicated into a
% small set of distinct detector positions: a transaxial list T and an axial
% list Zc, whose product is the sampled detector grid used by the ray-sum lookup
% tables (Werling et al. 2002, sec. 2.2.1). This is where the speed-up comes
% from: a detector is shared by very many LORs, so each scatter point -> detector
% ray sum is computed once instead of once per LOR.
nRadial = ceil(Ndist / coarse);
% Sample the radial bins endpoint-inclusive: the last sample must land on the LAST
% radial bin, not on (nRadial-1)*coarse. With a plain stride the trailing
% Ndist-1-(nRadial-1)*coarse bins lie beyond the final sample and the interpolation
% kernel can only clamp them to a constant, which visibly flattens the sinogram edges
% - exactly where the scatter tail used for the scaling lives.
if nRadial > 1
    rows = round(linspace(0, Ndist - 1, nRadial))';           % 0-based sampled radial bins
else
    rows = 0;
end
[Rg, Ag] = ndgrid(rows, 0:Nang-1);                           % sBin = r + ang*nRadial (r fastest)
tb = Rg(:) + Ag(:) * Ndist;                                  % 0-based transaxial bin index into x
nBins = numel(tb);
x = double(x(:));
z = double(z(:));
% Transaxial endpoints of every sampled bin, then deduplicated
[T, ~, ic] = unique([x(4*tb+1) x(4*tb+2); x(4*tb+3) x(4*tb+4)], 'rows', 'stable');
idxTA = uint32(ic(1:nBins) - 1);
idxTB = uint32(ic(nBins+1:end) - 1);
% Axial endpoints. With span > 1 a sinogram plane is the SUM of the LORs of several
% ring pairs, and sinogram_coordinates_3D only keeps their mean coordinate, which
% throws away the plane-to-plane multiplicity structure. Recover the individual ring
% pairs and hand them all to the kernel, which sums over them (see SINOGRAMRINGPAIRS).
%
% This assumes the measured sinogram is ordered the way OMEGA's segment table orders it (and
% that z is given in that natural plane order, see reconstructions_main). Data binned with a
% different plane ordering or axial layout is rejected by SSSCHECKRINGPAIRS below. Setting
% options.sssRingPairs = false uses the single mean coordinate pair per plane of z instead
% (the model of the forward projector, no multiplicity).
if isfield(options, 'sssRingPairs') && ~isempty(options.sssRingPairs) && ~options.sssRingPairs
    useRingPairs = false;
else
    useRingPairs = true;
end
if useRingPairs
	[ringPairs, pairStart, pairCount] = sinogramRingPairs(options);
	ringPairs = ringPairs(pairStart(1) : pairStart(min(NSinos, numel(pairStart))) + pairCount(min(NSinos, numel(pairCount))) - 1, :);
	pairStart = pairStart(1:NSinos);
	pairCount = pairCount(1:NSinos);
	% Per-ring axial coordinate, taken exactly from OMEGA's own span-1 coordinates (ring gaps
	% included). The earlier shortcut z(4*(1:rings)-3), i.e. z1 of the direct planes 1, 3, 5, ...,
	% is only right for the span > 1 plane layout. With span 1 it returned [ring 1 x R/2, ring 2 x R/2]
	% and collapsed every LOR onto two rings (see SSSRINGPOSITIONS).
	zRing  = sssRingPositions(options);
	% The ring pairs are returned as (ring at z1, ring at z2) and column 1 is attached to detector A =
	% (x1, y1) below, so the pair means must reproduce the plane's z1/z2 exactly. If they do not (a
	% sinogram order or axial layout other than OMEGA's own), every LOR would silently be simulated at
	% the wrong axial position, so fail loudly instead (see SSSCHECKRINGPAIRS).
	sssCheckRingPairs(zRing, ringPairs, pairStart, pairCount, z, double(options.cr_pz));
	zPairA = zRing(ringPairs(:,1));
	zPairB = zRing(ringPairs(:,2));
	[Zc, ~, icz] = unique([zPairA; zPairB], 'stable');
	nPairs = size(ringPairs, 1);
	idxZA = uint32(icz(1:nPairs) - 1);
	idxZB = uint32(icz(nPairs+1:end) - 1);
	zPairStart = uint32(pairStart - 1);          % 0-based for the kernel
	zPairCount = uint32(pairCount);
else
    % Fallback: one mean coordinate pair per plane, as sinogram_coordinates_3D provides it.
    slc = (0:NSinos-1)';
    [Zc, ~, icz] = unique([z(2*slc+1); z(2*slc+2)], 'stable');
    nPairs = NSinos;
    idxZA = uint32(icz(1:NSinos) - 1);
    idxZB = uint32(icz(NSinos+1:end) - 1);
    zPairStart = uint32((0:NSinos-1)');
    zPairCount = uint32(ones(NSinos,1));
end
nT = size(T, 1);
nZ = numel(Zc);

% ---- Scalars ----
% The kernels use detDim*detDim as the detector face area. The face is cr_p (transaxial) times
% cr_pz (axial) and the two differ in general, so pass the side of the equal-area square.
detDim = single(sqrt(double(options.cr_p) * double(options.cr_pz)));   % equal-area square side (mm)
% Object volume integral divided by the number of scatter points used, so that
% the per-point volume represented by spVolume is normalized to the actual
% chunk of scatter points passed to the kernel.
spVolume = single(dx * dy * dz * nnz(mu > mu_limit) / max(nScatter, 1));
% Total Klein-Nishina cross section at 511 keV (gamma = E/m_e c^2 = 1)
g = 1;
sigmaKN511 = single(2*pi*((1+g)/g^2*((2+2*g)/(1+2*g) - 1/g*log(1+2*g)) + 1/(2*g)*log(1+2*g) - (1+3*g)/(1+2*g)^2));
E_LLD = single(options.E_LLD);
% Upper energy discriminator (keV)
if isfield(options, 'E_UHD') && ~isempty(options.E_UHD) && options.E_UHD > 0
    E_UHD = single(options.E_UHD);
else
    E_UHD = single(650);
end
Delta_E = single(options.Delta_E);

% ---- Time of flight ----
% A TOF sinogram carries the bin as its slowest dimension. OMEGA's projectorClass has already
% turned TOF_width/TOF_FWHM into the bin centers as signed positions along the LOR (TOFCenter,
% mm, center bin first then +1, -1, ...) and the spatial resolution sigma_x, so reuse those
% rather than recomputing them: the scatter then lands in exactly the bins the projector uses.
if isfield(options, 'TOF_bins') && ~isempty(options.TOF_bins)
    nTOF = double(options.TOF_bins);
else
    nTOF = 1;
end
if isfield(options, 'TOF_bins_used') && ~isempty(options.TOF_bins_used) && options.TOF_bins_used < nTOF
    nTOF = double(options.TOF_bins_used);          % the user may collapse the data to fewer bins
end
if nTOF > 1
    cmm = 299792458 * 1e3;                          % speed of light in mm/s
    uBinW = single(cmm * double(options.TOF_width) / 2);      % one TOF bin as a distance (mm)
    sigmaTOF = single(options.sigma_x);
    TOFCenter = single(options.TOFCenter(:));
    if numel(TOFCenter) ~= nTOF
        error('computeRawSSS: options.TOFCenter has %d entries but %d TOF bins are used.', numel(TOFCenter), nTOF)
    end
    % The emission profile along a ray has to span the longest scatter point to detector distance
    % that can occur, nUbins is that length counted in steps of uBinW. ProjectorClass::computeSSS
    % samples the profile at the finer step min(uBinW, sigma_x / 4) (the TOF bin response is
    % convolved in, so the sampling step is independent of the bin width) and rescales nUbins itself.
    % Safe upper bound by the triangle inequality: no scatter point to detector distance can
    % exceed the largest |detector| plus the largest |scatter point|, both measured from the
    % origin (OMEGA centers both the ring and the image box there).
    maxDet = hypot(max(sqrt(T(:,1).^2 + T(:,2).^2)), max(abs(double(Zc))));
    maxSp  = max(sqrt(sum(spWorld.^2, 2)));
    maxRay = maxDet + maxSp;
    nUbins = ceil(maxRay / double(uBinW)) + 2;
    % No upper limit here: ProjectorClass::computeSSS builds the kernels with -DSSSTOFMAXU = the rescaled
    % profile length (and -DSSSTOFMAXBINS = nTOF, -DSSSTOFHALFW from sigma_x / the profile step), so nothing is capped.
    nUbins = uint32(nUbins);
else
    uBinW = single(1); sigmaTOF = single(0); TOFCenter = single([]); nUbins = uint32(1);
end

% ---- Randoms ----
% computeSSS wraps the randoms as exactly as many floats as the prompts, i.e. Ndist*Nang*NSinos*nTOF.
% The delayed randoms are normally NON-TOF (Ndist*Nang*NSinos) so passing them as they are with TOF
% data would be read nTOF times past the end of the array. Spread them uniformly over the TOF
% bins instead: each bin gets randoms / nTOF (the convention of loadCorrections.m), replicated
% along the slowest, TOF dimension.
if isempty(randoms)
    randomsIn = single([]);
else
    randomsIn = single(randoms(:));
    if nTOF > 1 && numel(randomsIn) == Ndist * Nang * NSinos
        randomsIn = repmat(randomsIn / nTOF, nTOF, 1);
    elseif numel(randomsIn) ~= numel(prompts)
        error(['computeRawSSS: the randoms have %d elements, which is neither the size of the prompts (%d) ' ...
            'nor, for TOF data, the non-TOF sinogram size Ndist*Nang*NSinos (%d).'], ...
            numel(randomsIn), numel(prompts), Ndist * Nang * NSinos)
    end
end

% ---- Detector efficiency ----
% One value per sinogram bin (Ndist*Nang*NSinos), the MEX tiles it over the TOF bins. Empty = none.
if isempty(eff)
    effIn = single([]);
else
    effIn = single(eff(:));
    if numel(effIn) ~= Ndist * Nang * NSinos
        error('computeRawSSS: eff has %d elements, expected Ndist*Nang*NSinos = %d.', numel(effIn), Ndist * Nang * NSinos)
    end
end

% ---- Element counts handed to the MEX ----
% The MEX reads the arrays by these sizes without any check of its own, so a mismatch would read past the end of an array.
nPrompts = Ndist * Nang * NSinos * nTOF;
if numel(prompts) ~= nPrompts
    error(['computeRawSSS: the prompts have %d elements, expected Ndist*Nang*NSinos*(number of TOF bins used) = ' ...
        '%d*%d*%d*%d = %d.'], numel(prompts), Ndist, Nang, NSinos, nTOF, nPrompts)
end
if numel(image) ~= nVoxels || numel(mu) ~= nVoxels
    error('computeRawSSS: the activity image (%d elements) and the attenuation image (%d elements) must both have Nx*Ny*Nz = %d elements.', ...
        numel(image), numel(mu), nVoxels)
end
if ~isempty(maskIn) && numel(maskIn) ~= nVoxels
    error('computeRawSSS: the mask attenuation image has %d elements, expected Nx*Ny*Nz = %d.', numel(maskIn), nVoxels)
end
if ~isempty(randomsIn) && numel(randomsIn) ~= nPrompts
    error('computeRawSSS: the randoms have %d elements, expected %d (the size of the prompts).', numel(randomsIn), nPrompts)
end
if ~isempty(effIn) && numel(effIn) ~= Ndist * Nang * NSinos
    error('computeRawSSS: the efficiency has %d elements, expected Ndist*Nang*NSinos = %d.', numel(effIn), Ndist * Nang * NSinos)
end

% ---- GPU: launch the SSS kernels through the dedicated MEX ----
% Directory containing the .cl/.h kernel sources (same derivation as computeImplementation23)
kernel_path = strrep(which('projectorType123.cl'), '\', '/');
kernel_path = strrep(kernel_path, '.cl', '');
header_directory = strrep(kernel_path, 'projectorType123', '');
device = uint32(options.use_device);
% The SSS MEX is compiled per backend (CUDA build named CUDA_SSS_matrixfree, HIP build HIP_SSS_matrixfree,
% OpenCL build named SSS_matrixfree; the HIP build is used if it exists), mirroring computeImplementation23.
nOut = max(nargout, 1);
if isfield(options, 'use_CUDA') && options.use_CUDA
    sssMexFun = str2func(cudaMexName('SSS_matrixfree'));
    switch nOut
        case 1
            scatterScaled = sssMexFun(options, single(image(:)), single(mu(:)), single(prompts(:)), randomsIn, ...
                single(spWorld'), single(spMu), single(T'), single(Zc(:)), ...
                idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, uint32(nPairs), ...
                uint32(nScatter), uint32(nT), uint32(nZ), uint32(Ndist), uint32(Nang), uint32(NSinos), uint32(coarse), ...
                E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511, int32(tailMargin), uint32(options.scatterScale), ...
                uint32(useDSS), uint32(nDSSpairs), single(DSSRs), ...
                uint32(nTOF), nUbins, uBinW, sigmaTOF, TOFCenter, device, uint32(options.verbose), header_directory, effIn, maskIn, single(sssDetEff), ...
                uint32(DSSAngleStep), uint32(DSSPlaneStep));
        case 2
            [scatterScaled, scatterRaw] = sssMexFun(options, single(image(:)), single(mu(:)), single(prompts(:)), randomsIn, ...
                single(spWorld'), single(spMu), single(T'), single(Zc(:)), ...
                idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, uint32(nPairs), ...
                uint32(nScatter), uint32(nT), uint32(nZ), uint32(Ndist), uint32(Nang), uint32(NSinos), uint32(coarse), ...
                E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511, int32(tailMargin), uint32(options.scatterScale), ...
                uint32(useDSS), uint32(nDSSpairs), single(DSSRs), ...
                uint32(nTOF), nUbins, uBinW, sigmaTOF, TOFCenter, device, uint32(options.verbose), header_directory, effIn, maskIn, single(sssDetEff), ...
                uint32(DSSAngleStep), uint32(DSSPlaneStep));
        otherwise
            [scatterScaled, scatterRaw, tailMask] = sssMexFun(options, single(image(:)), single(mu(:)), single(prompts(:)), randomsIn, ...
                single(spWorld'), single(spMu), single(T'), single(Zc(:)), ...
                idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, uint32(nPairs), ...
                uint32(nScatter), uint32(nT), uint32(nZ), uint32(Ndist), uint32(Nang), uint32(NSinos), uint32(coarse), ...
                E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511, int32(tailMargin), uint32(options.scatterScale), ...
                uint32(useDSS), uint32(nDSSpairs), single(DSSRs), ...
                uint32(nTOF), nUbins, uBinW, sigmaTOF, TOFCenter, device, uint32(options.verbose), header_directory, effIn, maskIn, single(sssDetEff), ...
                uint32(DSSAngleStep), uint32(DSSPlaneStep));
    end
else
    switch nOut
        case 1
            scatterScaled = SSS_matrixfree(options, single(image(:)), single(mu(:)), single(prompts(:)), randomsIn, ...
                single(spWorld'), single(spMu), single(T'), single(Zc(:)), ...
                idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, uint32(nPairs), ...
                uint32(nScatter), uint32(nT), uint32(nZ), uint32(Ndist), uint32(Nang), uint32(NSinos), uint32(coarse), ...
                E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511, int32(tailMargin), uint32(options.scatterScale), ...
                uint32(useDSS), uint32(nDSSpairs), single(DSSRs), ...
                uint32(nTOF), nUbins, uBinW, sigmaTOF, TOFCenter, device, uint32(options.verbose), header_directory, effIn, maskIn, single(sssDetEff), ...
                uint32(DSSAngleStep), uint32(DSSPlaneStep));
        case 2
            [scatterScaled, scatterRaw] = SSS_matrixfree(options, single(image(:)), single(mu(:)), single(prompts(:)), randomsIn, ...
                single(spWorld'), single(spMu), single(T'), single(Zc(:)), ...
                idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, uint32(nPairs), ...
                uint32(nScatter), uint32(nT), uint32(nZ), uint32(Ndist), uint32(Nang), uint32(NSinos), uint32(coarse), ...
                E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511, int32(tailMargin), uint32(options.scatterScale), ...
                uint32(useDSS), uint32(nDSSpairs), single(DSSRs), ...
                uint32(nTOF), nUbins, uBinW, sigmaTOF, TOFCenter, device, uint32(options.verbose), header_directory, effIn, maskIn, single(sssDetEff), ...
                uint32(DSSAngleStep), uint32(DSSPlaneStep));
        otherwise
            [scatterScaled, scatterRaw, tailMask] = SSS_matrixfree(options, single(image(:)), single(mu(:)), single(prompts(:)), randomsIn, ...
                single(spWorld'), single(spMu), single(T'), single(Zc(:)), ...
                idxTA, idxTB, idxZA, idxZB, zPairStart, zPairCount, uint32(nPairs), ...
                uint32(nScatter), uint32(nT), uint32(nZ), uint32(Ndist), uint32(Nang), uint32(NSinos), uint32(coarse), ...
                E_LLD, E_UHD, Delta_E, detDim, spVolume, sigmaKN511, int32(tailMargin), uint32(options.scatterScale), ...
                uint32(useDSS), uint32(nDSSpairs), single(DSSRs), ...
                uint32(nTOF), nUbins, uBinW, sigmaTOF, TOFCenter, device, uint32(options.verbose), header_directory, effIn, maskIn, single(sssDetEff), ...
                uint32(DSSAngleStep), uint32(DSSPlaneStep));
    end
end

sinoSize = [Ndist Nang NSinos];
if nTOF > 1
    sinoSize = [sinoSize nTOF];
end
scatterScaled = reshape(single(scatterScaled), sinoSize);
if nargout > 1
    scatterRaw = reshape(single(scatterRaw), sinoSize);
end
if nargout > 2
    tailMask = reshape(logical(tailMask), [Ndist Nang NSinos]);
end
end
