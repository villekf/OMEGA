function scatterScaled = scaleScatterEstimate(rawScatter, prompts, randoms, tailMask, scatterScale, verbose, eff)
%SCALESCATTERESTIMATE Scales a raw SSS scatter estimate to the measured data
% The single scatter simulation (SSS) reproduces the SHAPE of the scatter
% distribution but not its absolute magnitude. This function fits the estimate
% to the measured data in the scatter-only "tails" of the sinogram (LORs that
% miss the object, where the measured signal is scatter + randoms only).
%
% NOTE: This is a host-side fallback / offline-use function. The default SSS
% path (computePETScatterEstimate -> computeRawSSS) does NOT call this
% function: ProjectorClass::computeSSS performs the same tail least-squares
% fit on the device (scaleSSSTails), so the scaled estimate is already returned
% by computeRawSSS. This function is kept for host-side rescaling of a raw
% (unscaled) scatter estimate obtained outside that path.
%
% The fit is an UNCLAMPED least squares of s against d = prompts - randoms in
% the tail. Clamping d at zero per bin (max(d, 0)) keeps the positive noise and
% drops the negative, which with a smooth randoms estimate doubles the scatter
% (sum(max(p - r, 0)) was 4x sum(p - r) in the validation). 
%
% Unlike ProjectorClass::scaleSSSTails, this function has no ring-pair
% information, so scatterScale = 1 uses one factor per plane along dimension 3
% instead of one per axial group of planes (for span 1 the two differ: a group
% pools all planes that share the axial midpoint of their ring pairs).
%
% INPUTS:
%   rawScatter  = Raw (unscaled) SSS scatter estimate. Any shape and the third
%                 dimension is treated as the sinogram plane for per-plane
%                 scaling. A column vector is treated as a single plane.
%   prompts     = Measured prompt sinogram (same size as rawScatter).
%   randoms     = Randoms/delayed estimate (same size as rawScatter) or empty.
%                 The tail fit is done against (prompts - randoms).
%   tailMask    = Logical mask, true in the scatter-only region (same size as
%                 rawScatter). If empty, all finite positive-estimate bins are
%                 used.
%   scatterScale= 0 = one global tail least-squares factor,
%                 lambda = sum(s.*(p-r)) / sum(s.^2) over the tail,
%                 1 = a separate factor per plane along dimension 3, smoothed:
%                 per-plane least squares where the plane's tail holds at
%                 least 20 prompts (the global factor elsewhere), limited to
%                 [0.25, 4] x the global factor, then a 5-tap moving average
%                 over the planes (edges replicated, if there are >= 5 planes).
%   verbose     = (Optional) If > 1, prints the resulting factor(s).
%   eff         = (Optional) Per-LOR detector efficiency e, the factor that
%                 multiplies the forward projection in OMEGA's reconstruction
%                 model (see SSSEFFICIENCY). Either the size of rawScatter or the
%                 size of one non-TOF sinogram (it is then replicated over the
%                 remaining, e.g. TOF, dimension). When given, the fit (both
%                 scatterScale modes) is done on s .* eff instead of s, so the
%                 returned lambda .* s .* eff is in measured units (detector
%                 efficiency included). Empty (default) = no efficiency.
%
% OUTPUT:
%   scatterScaled = The scaled scatter estimate, same size as rawScatter. With
%                   eff it is lambda .* rawScatter .* eff, i.e. it includes the
%                   detector efficiency.
%
% See also COMPUTEPETSCATTERESTIMATE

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

if nargin < 7
    eff = [];
end
if nargin < 6 || isempty(verbose)
    verbose = 0;
end
if nargin < 5 || isempty(scatterScale)
    scatterScale = 0;
end

siz = size(rawScatter);
s   = double(rawScatter);
if ~isempty(eff)
    % Fit on the estimate in measured units, e .* s. A one-sinogram eff is replicated over the slow (TOF) dimension.
    nEff = numel(eff);
    if mod(numel(s), nEff) ~= 0
        error('scaleScatterEstimate: eff has %d elements, which does not divide the %d elements of rawScatter.', nEff, numel(s))
    end
    effFull = reshape(repmat(double(eff(:)), numel(s) / nEff, 1), siz);
    s = s .* effFull;
end
p   = double(prompts);
if isempty(randoms) || isscalar(randoms)
    r = zeros(siz);
else
    r = double(randoms);
end
if isempty(tailMask)
    tailMask = isfinite(s) & (s > 0);
else
    tailMask = logical(tailMask) & isfinite(s) & (s > 0);
end

% Measured scatter-only signal in the tail: prompts minus randoms, NOT clamped at
% zero (see the note at the top).
d = p - r;

nPlanes = size(s, 3);
% With TOF data the slowest dimension(s) beyond the planes are the TOF bins: every plane sum below runs over all of them. Indexing a
% 4-D array with three subscripts would only reach the first TOF bin. The tail mask is the same for every TOF bin (a mask of the
% size of one non-TOF sinogram is repeated over them).
nBin = numel(s) / (size(s, 1) * size(s, 2) * nPlanes);
s4 = reshape(s, size(s, 1), size(s, 2), nPlanes, nBin);
d4 = reshape(d, size(s, 1), size(s, 2), nPlanes, nBin);
p4 = reshape(p, size(s, 1), size(s, 2), nPlanes, nBin);
m4 = reshape(tailMask, size(s, 1), size(s, 2), nPlanes, nBin);   % tailMask has been expanded to the size of s above
Ssd = zeros(nPlanes, 1);      % per-plane sums over the tail of s.*d, s.^2 and the prompts
Sss = zeros(nPlanes, 1);
Sp  = zeros(nPlanes, 1);
for pl = 1 : nPlanes
    m  = m4(:,:,pl,:);
    sp = s4(:,:,pl,:);
    dp = d4(:,:,pl,:);
    pp = p4(:,:,pl,:);
    Ssd(pl) = sum(sp(m) .* dp(m));
    Sss(pl) = sum(sp(m) .^ 2);
    Sp(pl)  = sum(pp(m));
end
if sum(Sss) <= 0
    warning('scaleScatterEstimate: empty or all-zero scatter tail! Returning unscaled estimate.')
    if isempty(eff)
        scatterScaled = rawScatter;
    else
        scatterScaled = cast(s, 'like', rawScatter);    % unscaled, but in measured units (efficiency included)
    end
    return
end
lambda0 = sum(Ssd) / sum(Sss);

if scatterScale == 1
    % --- Per-plane tail least squares, limited and smoothed ---
    if ~isfinite(lambda0) || lambda0 <= 0
        warning('scaleScatterEstimate: tail data contain no positive scatter evidence. Scatter set to zero')
        scalePlane = zeros(nPlanes, 1);
    else
        % A plane's own fit needs enough prompts in its tail (20), otherwise it takes the
        % global value. The limits keep a noisy plane from straying far from the global scale.
        minTailCounts = 20;
        scalePlane = repmat(lambda0, nPlanes, 1);
        ok = Sp >= minTailCounts & Sss > 0;
        scalePlane(ok) = Ssd(ok) ./ Sss(ok);
        scalePlane = min(max(scalePlane, 0.25 * lambda0), 4 * lambda0);
        if nPlanes >= 5
            % 5-tap moving average, edges replicated
            padded = scalePlane([1; 1; (1 : nPlanes).' ; nPlanes; nPlanes]);
            scalePlane = conv(padded, ones(5, 1) / 5, 'valid');
        end
    end
    scatterScaled = s .* reshape(scalePlane, 1, 1, nPlanes);
    if verbose > 1
        fprintf('Per-plane scatter tail scaling (tail least squares): global lambda = %.6g, %d planes\n', lambda0, nPlanes);
        fprintf('Per-plane scatter tail scaling: factors min / median / max = %.4g / %.4g / %.4g\n', ...
            min(scalePlane), median(scalePlane), max(scalePlane));
    end
else
    % --- One global tail least-squares factor ---
    lambda = lambda0;
    if ~isfinite(lambda) || lambda <= 0
        warning('scaleScatterEstimate: tail data contain no positive scatter evidence; scatter set to zero')
        lambda = 0;
    end
    scatterScaled = s * lambda;
    if verbose > 0
        fprintf('Global scatter scale (tail least squares): lambda = %.6g\n', lambda);
    end
end

scatterScaled = reshape(scatterScaled, siz);
if isa(rawScatter, 'single')
    scatterScaled = single(scatterScaled);
end
end
