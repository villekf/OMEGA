function [ringPairs, pairStart, pairCount] = sinogramRingPairs(options)
%SINOGRAMRINGPAIRS Ring pairs that the span compression sums into each sinogram plane
% With span > 1 a sinogram plane is the SUM of the LORs of several ring pairs.
% SINOGRAM_COORDINATES_3D accumulates the axial coordinates of those pairs and then
% divides by their number, so the projector only ever sees one mean coordinate pair
% per plane. Anything that has to model the plane as a sum (the single scatter
% simulation, for instance) needs the individual pairs instead. This function returns
% them, mirroring exactly the same accumulation ranges. Ring differences above options.ring_difference are
% left out, as the loader and SINOGRAM_COORDINATES_3D do.
%
% INPUT:
%   options = OMEGA options struct. Requires rings, span, TotSinos, ring_difference
%             and, for span > 1, segment_table.
%
% OUTPUTS:
%   ringPairs = M x 2 list of 1-based ring index pairs, grouped by sinogram plane.
%               Column 1 is the ring at z1, i.e. the axial position of transaxial point 1
%               (x1, y1) of the plane's LORs, and column 2 the ring at z2 (point 2): the same
%               assignment as options.z = [z1 z2 z1 z2 ...] and the projector use
%               (getDetectorCoordinatesFullSinogram pairs (x1, y1) with z1).
%   pairStart = TotSinos x 1, 1-based index of the plane's first pair in ringPairs.
%   pairCount = TotSinos x 1, number of ring pairs summed into that plane.
%
% See also SINOGRAM_COORDINATES_3D, COMPUTERAWSSS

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

rings    = double(options.rings);
span     = double(options.span);
TotSinos = double(options.TotSinos);

% Per-plane accumulation of (ring1, ring2) pairs
acc = cell(TotSinos, 1);
    function add(planes, r1, r2)
        % planes, r1, r2 are equal-length vectors: plane planes(k) gains pair (r1(k), r2(k))
        n = numel(planes);
        if numel(r1) ~= n || numel(r2) ~= n
            n = min([n, numel(r1), numel(r2)]);
            planes = planes(1:n); r1 = r1(1:n); r2 = r2(1:n);
        end
        for kk = 1 : n
            p = planes(kk);
            if p >= 1 && p <= TotSinos
                acc{p} = [acc{p}; r1(kk), r2(kk)];
            end
        end
    end

if span <= 1
    % No axial compression: the michelogram is stored ring pair by ring pair,
    % z_ring being reshape of an (rings x rings) grid in column-major order.
    m = (1 : min(TotSinos, rings^2))';
    add(m, mod(m-1, rings) + 1, floor((m-1)/rings) + 1);
else
    segment_table = double(options.segment_table(:))';
    offset2 = cumsum(segment_table);
    nkk = floor((double(options.ring_difference) - ceil(span/2)) / span) + 1;
    kkj = ceil(span/2) + span * ((1:nkk) - 1);

    % Perpendicular rings: plane 2k-1 is the direct ring pair (k, k)
    k = (1 : rings)';
    add(2*k - 1, k, k);

    % Detectors on adjacent rings, within floor(span/2) of the diagonal
    for jh = 1 : floor(span/2)
        tgt = (jh+1 : 2 : offset2(1)-jh)';
        k = (1 : numel(tgt))';
        add(tgt, k, k + jh);          % z_ring(jh*rings+1 : rings+1 : rings^2)
        add(tgt, k + jh, k);          % z_ring(jh+1   : rings+1 : (rings-jh)*rings)
    end

    % The remaining segments, span ring differences combined per segment
    for ih = 1 : floor(numel(segment_table)/2)
        for jh = 1 : span
            d = kkj(ih) + jh - 1;                      % ring difference of this contribution
            % Ring differences larger than ring_difference are not stored by the loader (nor by sinogram_coordinates_3D)
            if d > double(options.ring_difference)
                continue
            end
            tgt = (offset2(2*ih-1)+jh : 2 : offset2(2*ih)-jh+1)';
            k = (1 : numel(tgt))';
            add(tgt, k, k + d);
            tgt2 = (offset2(2*ih)+jh : 2 : offset2(2*ih+1)-jh+1)';
            k2 = (1 : numel(tgt2))';
            add(tgt2, k2 + d, k2);
        end
    end
end

pairCount = cellfun(@(c) size(c,1), acc);
pairCount = pairCount(:);
% Planes with no contribution (should not happen for a well formed segment table)
% fall back to the direct pair so that the caller always has one LOR per plane.
empty = find(pairCount == 0);
for ii = 1 : numel(empty)
    r = min(max(round((empty(ii)+1)/2), 1), rings);
    acc{empty(ii)} = [r r];
    pairCount(empty(ii)) = 1;
end
pairStart = cumsum([1; pairCount(1:end-1)]);
ringPairs = vertcat(acc{:});
% The accumulation above lists each pair as (ring at z2, ring at z1) (SINOGRAM_COORDINATES_3D reports
% the first and second column of z the other way round than the loops above index the rings). The
% projector, and the SSS caller, attach column 1 to the detector at (x1, y1) which carries z1, so
% swap the columns. If returned unswapped, every oblique LOR would be taken as its axial mirror image.
ringPairs = ringPairs(:, [2 1]);
end
