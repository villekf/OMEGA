function muMask = sssMaskAttenuation(mu, options, mu_limit)
%SSSMASKATTENUATION Attenuation image used only for the SSS scatter-tail mask
% The single scatter simulation is scaled to the measured data in the scatter
% tails, i.e. in the sinogram bins whose LOR attenuation line integral is a tiny
% fraction of the maximum (see COMPUTERAWSSS and SCALESCATTERESTIMATE). On real
% PET/CT data the attenuation image options.vaimennus is the full CT mu-map, which
% also contains the patient bed (thin carbon-fiber shells below the patient) and
% other thin, non-emitting structures such as head rests or straps. Every LOR that
% crosses such a structure then counts as "object", which pushes the tail away from
% the patient by the width of the bed, to LORs where the single scatter is
% negligible and unmodeled components (multiple scatter, scatter from outside the
% field of view, mismodeled randoms) dominate. The global tail fit then
% over-scales the scatter. With measured Siemens Vision Derenzo phantom data the
% fitted scatter fraction was 0.61 with the full mu-map and 0.37 when the tail
% mask was built without the bed.
%
% This function builds the attenuation image for the tail mask only: the
% attenuation coefficients are restricted to the morphological opening (erosion
% followed by dilation, box structuring element) of the binary image mu > mu_limit.
% The opening removes every structure that is thinner than the structuring element
% (the bed) and keeps the bulk of the patient or phantom. The scatter simulation
% itself (the scatter points, the attenuation along the rays) keeps using the full
% mu-map, i.e. only the tail mask changes. In tests the result was the same for opening
% radii of 3 to 20 mm.
%
% INPUTS:
%   mu       = Attenuation image (Nx x Ny x Nz, 1/mm).
%   options  = OMEGA options/param struct. Uses dx, dy and dz (the first element of
%              each, mm) and the optional fields
%                options.sssMaskOpening = radius (mm) of the box structuring element
%                    of the opening, default 6. A value <= 0 switches the
%                    separate mask image off: the tail mask is then built from the
%                    full mu (the behavior before this option existed). The radius
%                    is converted to voxels per axis as max(1, round(r / d)). The
%                    element is (2 h + 1) voxels wide along each axis.
%                options.sssMaskAttenuation = user-supplied attenuation image used
%                    for the tail mask only (e.g. the mu-map without the bed). It must
%                    have numel(mu) elements and is used as given (it takes
%                    precedence over sssMaskOpening).
%   mu_limit = Lowest attenuation coefficient (1/mm) accepted as scattering
%              material (the threshold of the binary image that is opened).
%
% OUTPUT:
%   muMask   = single attenuation image of the same size as mu, or [] when the
%              separate mask image is switched off (sssMaskOpening <= 0) the SSS
%              kernel then uses mu itself for the tail mask.
%
% See also COMPUTERAWSSS, SCALESCATTERESTIMATE, SAMPLESCATTERPOINTS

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

if isfield(options, 'sssMaskAttenuation') && ~isempty(options.sssMaskAttenuation)
    if numel(options.sssMaskAttenuation) ~= numel(mu)
        error(['sssMaskAttenuation: options.sssMaskAttenuation has %d elements but the attenuation image ' ...
            'has %d; it must have the same number of voxels.'], numel(options.sssMaskAttenuation), numel(mu))
    end
    muMask = single(reshape(options.sssMaskAttenuation, size(mu)));
    return
end
if isfield(options, 'sssMaskOpening') && ~isempty(options.sssMaskOpening)
    r = double(options.sssMaskOpening);
else
    r = 6;
end
if r <= 0
    muMask = [];
    return
end
d = [double(options.dx(1)) double(options.dy(1)) double(options.dz(1))];
h = max(1, round(r ./ d));
B = single(mu > mu_limit);
% Erosion with the box (running minimum along each axis in turn. Samples outside the volume are ignored)
E = B;
for dim = 1:3
    E = movmin(E, [h(dim) h(dim)], dim);
end
% Dilation
O = E;
for dim = 1:3
    O = movmax(O, [h(dim) h(dim)], dim);
end
O = O > 0.5 & B > 0.5;
muMask = single(mu) .* single(O);
end
