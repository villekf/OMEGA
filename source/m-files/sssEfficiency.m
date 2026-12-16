function eff = sssEfficiency(options)
%SSSEFFICIENCY Plane-averaged detector efficiency used by the SSS scatter estimate
% OMEGA's PET reconstruction model is ybar = e .* (A x) + scatter + randoms,
% where e is the per-LOR normalization factor that MULTIPLIES the forward
% projection. The single scatter simulation (COMPUTERAWSSS) produces a scatter
% distribution s without any detector efficiency, so, to be added to ybar as it
% is, the estimate has to be multiplied by a scatter efficiency, and the tail fit
% against the measured data has to be done on that product.
%
% The scatter efficiency is NOT the full per-LOR normalization: it is the
% normalization averaged over each sinogram plane, i.e. the axial sensitivity only.
% The radial and angular part of the normalization is dominated by geometric
% factors (solid angle, crystal interference, arc effects) that apply to trues
% but not to the scatter, so applying it to the scatter estimate would put
% geometry into it that the scatter does not share. Within a plane the mean is
% taken over the entries with a finite, positive efficiency. The zeros of the
% normalization (gaps, dead LORs) are kept as zeros, and the other entries of the
% plane are set to the mean.
%
% Ring-pair multiplicity: with span > 1 a sinogram plane is the SUM of pairCount(p)
% ring pairs (1 or 2 for span 3, see SINOGRAMRINGPAIRS), and COMPUTERAWSSS (default
% options.sssRingPairs = true) sums those ring pairs itself. OMEGA's forward projector,
% on the other hand, models only ONE mean LOR per plane, so a normalization that is
% consistent with OMEGA's model carries the plane multiplicity pairCount(p), and the
% plane mean of e contains it. Multiplying the SSS plane (already the ring-pair sum) by
% that mean would apply the multiplicity twice, so the plane mean is divided by
% pairCount(p) (planes without any ring pair count as 1, as in COMPUTERAWSSS). With
% options.sssRingPairs = false the SSS plane is a single mean-LOR simulation like the
% forward model, and no division is done.
%
% The per-LOR efficiency e that is averaged is the factor that multiplies the
% forward projection in the reconstruction, whichever way the normalization is stored:
%
%   options.normalization given (prefilled):
%     corrections_during_reconstruction = true : used as it is by the
%         reconstruction (it multiplies the forward projection), so e = normalization.
%     corrections_during_reconstruction = false: the normalization multiplies the
%         measured data (it is a correction coefficient c), so e = 1 ./ c.
%         Entries <= 0 or non-finite are set to 0.
%   options.normalization empty (or a single value), normalization_correction on:
%     loaded by LOADCORRECTIONS itself, i.e. the machine file
%     (<machine_name>_normalization_<Ndist>x<Nang>_span<span>.mat), or, with
%     options.use_user_normalization, the file options.normalization_datafile
%     (.nrm, .n/.ptd Biograph or .mat). LOADCORRECTIONS is called on a copy of the
%     options in which everything else is switched off (randoms, scatter,
%     attenuation, arc correction, increased sampling, the measurement data) and
%     corrections_during_reconstruction is true, so that the normalization it
%     returns is the efficiency form that the reconstruction multiplies the forward
%     projection with, exactly as in the reconstruction (zero coefficients give
%     zero, and so on, as LOADCORRECTIONS produces them, only non-finite values are
%     set to 0 here). A user file needs options.normalization_datafile: a file
%     dialog is never opened here. Index-based data is not supported.
%   No normalization (options.normalization_correction false): e = 1, empty output.
%   Whichever case, entries <= 0 are left out of the plane mean below.
%
% Only the first Ndist*Nang*NSinos entries are used when the normalization holds
% more (NSinos < TotSinos), as LOADCORRECTIONS does.
%
% Override: if options.sssEfficiency is non-empty it is used AS GIVEN (also when
% options.normalization_correction is false), instead of the plane average above, i.e.
% without any division by the ring-pair count: it multiplies the SSS plane as computed
% (the ring-pair sum when options.sssRingPairs is true):
%   numel = NSinos                : one value per sinogram plane (each plane of
%                                   Ndist*Nang entries gets a constant value)
%   numel >= Ndist*Nang*NSinos    : one value per LOR (the first Ndist*Nang*NSinos
%                                   entries are used)
% Any other size is an error.
%
% INPUT:
%   options = The OMEGA options/param struct (normalization_correction,
%             normalization, use_user_normalization,
%             corrections_during_reconstruction, sssEfficiency, sssRingPairs,
%             Ndist, Nang, NSinos and, with span > 1 and sssRingPairs, the fields
%             that SINOGRAMRINGPAIRS needs: rings, span, TotSinos, ring_difference,
%             segment_table).
%
% OUTPUT:
%   eff     = Empty ([]) when options.normalization_correction is false and
%             options.sssEfficiency is empty (no normalization in the model,
%             e = 1), otherwise a single precision column vector of
%             Ndist*Nang*NSinos entries.
%
% See also COMPUTERAWSSS, COMPUTEPETSCATTERESTIMATE, SCALESCATTERESTIMATE, LOADCORRECTIONS, SINOGRAMRINGPAIRS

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

eff = [];
% User-given scatter efficiency: used as it is (see the header)
if isfield(options, 'sssEfficiency') && ~isempty(options.sssEfficiency)
    ov = double(options.sssEfficiency(:));
    nPlane = double(options.Ndist) * double(options.Nang);
    nSino = double(options.NSinos);
    if numel(ov) == nSino
        % one value per plane: plane p holds entries p*nPlane ... (p+1)*nPlane-1 (0-based) of the sinogram vector
        ov = repelem(ov, nPlane);
    elseif numel(ov) >= nPlane * nSino
        ov = ov(1 : nPlane * nSino);
    else
        error(['sssEfficiency: options.sssEfficiency has %d elements, but it has to have either NSinos = %d (one value per sinogram plane) ' ...
            'or at least Ndist*Nang*NSinos = %d (one value per LOR) elements.'], numel(ov), nSino, nPlane * nSino)
    end
    eff = single(ov(:));
    return
end
if ~isfield(options, 'normalization_correction') || ~options.normalization_correction
    return
end
if isfield(options, 'use_raw_data') && options.use_raw_data
    error('sssEfficiency: the SSS scatter estimate needs sinogram data; a list-mode (raw data) normalization cannot be applied to it.')
end
NN = double(options.Ndist) * double(options.Nang) * double(options.NSinos);
duringRec = options.corrections_during_reconstruction;

if isfield(options, 'normalization') && numel(options.normalization) > 1
    % User-prefilled normalization (the same vector the reconstruction would use)
    if numel(options.normalization) < NN
        error('sssEfficiency: options.normalization has %d elements, but at least Ndist*Nang*NSinos = %d are needed.', ...
            numel(options.normalization), NN)
    end
    nrm = double(options.normalization(1 : NN));
    nrm = nrm(:);
    if duringRec
        % used as it is by the reconstruction: it multiplies the forward projection
        eff = nrm;
    else
        % a precorrection coefficient c (it multiplies the measured data), so e = 1 ./ c
        eff = zeros(NN, 1);
        ok = isfinite(nrm) & nrm > 0;
        eff(ok) = 1 ./ nrm(ok);
    end
else
    % Not prefilled: the machine file or the user file, loaded by loadCorrections itself
    eff = sssLoadedEfficiency(options, NN);
end
% Reduce the per-LOR efficiency to the plane average (axial sensitivity only, see the header). The Ndist*Nang
% entries of a plane are consecutive in the sinogram vector. Non-finite and non-positive entries are zeroed
% BEFORE the sum so that they cannot leak into it, and stay zero.
eff = reshape(double(eff(:)), double(options.Ndist) * double(options.Nang), []);
ok = isfinite(eff) & eff > 0;
eff(~ok) = 0;
planeMean = sum(eff, 1) ./ max(sum(ok, 1), 1);      % 0 for a plane without any valid entry
% Divide by the ring-pair multiplicity of the plane (see the header): the SSS (computeRawSSS) already sums the ring pairs.
% The condition is the one of computeRawSSS.
if ~(isfield(options, 'sssRingPairs') && ~isempty(options.sssRingPairs) && ~options.sssRingPairs)
    [~, ~, pairCount] = sinogramRingPairs(options);
    pairCount = double(pairCount(1 : size(eff, 2)));
    planeMean = planeMean ./ pairCount(:)';
end
eff = double(ok) .* planeMean;
eff = single(eff(:));
end

function eff = sssLoadedEfficiency(options, NN)
% The per-LOR efficiency (NN x 1) that the reconstruction multiplies the forward projection with, from the normalization that
% LOADCORRECTIONS loads (machine file, options.normalization_datafile .nrm/.n/.ptd/.mat). loadCorrections is called on a copy of the
% options that makes it do nothing else.
if (isfield(options, 'useIndexBasedReconstruction') && options.useIndexBasedReconstruction) || (isfield(options, 'listmode') && options.listmode)
    error('sssEfficiency: the SSS scatter estimate does not support index-based or list-mode data.')
end
if options.use_user_normalization && (~isfield(options, 'normalization_datafile') || isempty(options.normalization_datafile))
    error(['sssEfficiency: options.use_user_normalization is true and options.normalization is empty, but options.normalization_datafile ' ...
        'is not set. Set options.normalization_datafile (a file dialog is not opened for the SSS efficiency) or prefill options.normalization.'])
end
s = options;
% The normalization is loaded in the efficiency form (inverted, the multiplier of the forward projection) only with corrections during
% the reconstruction (loadCorrections 224 and 257)
s.corrections_during_reconstruction = true;
s.normalization_correction = true;
s.normalization = [];
% No randoms or scatter: the branches at loadCorrections 359 and 808 are not reached, only the final else (883)
s.randoms_correction = false;
s.scatter_correction = false;
s.ScatterC = [];
s.reconstruct_trues = false;
s.reconstruct_scatter = false;
% No attenuation (111-169, attIncm 170-192): vaimennus becomes 0 and is not touched
s.attenuation_correction = false;
% No arc correction (1048) and no increased sampling (792, 902, 1051): the normalization stays on the Ndist x Nang grid of the sinograms
s.arc_correction = false;
s.sampling = 1;
% The measurement data is not needed (only numel(SinM) in a size warning at 1038 and the .mat size checks of the precorrection branch,
% which is not reached)
s.SinM = [];
s.SinDelayed = [];
s.listmode = false;
s.use_raw_data = false;
s = loadCorrections(s, [], []);
if ~isfield(s, 'normalization') || numel(s.normalization) <= 1
    error('sssEfficiency: loadCorrections did not return normalization coefficients.')
end
eff = double(s.normalization(:));
if numel(eff) < NN
    error('sssEfficiency: the normalization has %d elements, but at least Ndist*Nang*NSinos = %d are needed.', numel(eff), NN)
end
% loadCorrections returns the NSinos first sinograms of the natural plane order (it crops a TotSinos normalization to NSinos); the
% first NN entries are the sinograms the SSS uses
eff = eff(1 : NN);
eff(~isfinite(eff)) = 0;
end
