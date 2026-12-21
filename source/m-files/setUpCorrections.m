function options = setUpCorrections(options)
%SETUPCORRECTIONS Performs the necessary steps for multi-resolution
%reconstruction and offset correction
%   Computes the volume sizes for the multi-resolution volumes, adjust the
%   FOVs accordingly and resizes the initial value when using
%   multi-resolution reconstruction. For extended FOV adjusts the masks for
%   prior computations to ensure that the priors are only computed for the
%   original volume size. For offset correction, computes the indices
%   affected by the offset correction and computes the offset weights. Both
%   the input and output variables are the param struct from the
%   projectorClass class object.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%
% Copyright (C) 2023-2025 Ville-Veikko Wettenhovi
%
% This program is free software: you can redistribute it and/or modify it
% under the terms of the GNU General Public License as published by the
% Free Software Foundation, either version 3 of the License, or (at your
% option) any later version.
%
% This program is distributed in the hope that it will be useful, but
% WITHOUT ANY WARRANTY; without even the implied warranty of
% MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the GNU General
% Public License for more details.
%
% You should have received a copy of the GNU General Public License along
% with this program. If not, see <https://www.gnu.org/licenses/>.
%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%%

% Below is the volume ordering for multi-resolution volume cases, assuming
% both extended transaxial and axial volumes
% 0 is the main volume located in the middle
% Volume 1 is in the front, in the negative region assuming the origin is
% is in (0,0,0)
% If only axial FOV is extended, then volumes 3-6 are omitted completely
% Likewise, if only transaxial FOV is extended volumes 1-2 are omitted
%           ________________________________________
%           |                                       |
%           |                                       |
%           |                  4                    |
%           |                                       |
%           |_______________________________________|
%           |           |               |           |
%           |           |               |           |
%           |           |               |           |
%           |     5     |      1/2      |     6     |
%           |           |               |           |
%           |           |               |           |
%           |___________|_______________|___________|
%           |                                       |
%           |                                       |
%           |                  3                    |
%           |                                       |
%           |_______________________________________|


if options.useEFOV
    nx = options.Nx;
    ny = options.Ny;
    nz = options.Nz;
    options.NxFull = nx;
    options.NyFull = ny;
    options.NzFull = nz;
    if options.useMultiResolutionVolumes
        % Preserve the full-FOV fine grid before the emission image is split
        % into multi-resolution slabs. Image-domain attenuation stays on this
        % grid (with symmetric zero padding added later only if shifted slabs
        % extend beyond its centered support).
        options.imageAttenuationFineDims = double([nx, ny, nz]);
        options.imageAttenuationFineFOV = double([options.FOVa_x, options.FOVa_y, options.axial_fov]);
        options.imageAttenuationFineSpacing = options.imageAttenuationFineFOV ./ options.imageAttenuationFineDims;
        if ~isfield(options, 'multiResolutionScale')
            warning('No scale value input for multi-resolution reconstruction. Using default value of 1/4 of the original voxel size.')
            options.multiResolutionScale = .25;
        end

        NxM = max(1, round(double(options.NxOrig) * options.multiResolutionScale));
        NyM = max(1, round(double(options.NyOrig) * options.multiResolutionScale));
        NzM = max(1, round(double(options.NzOrig) * options.multiResolutionScale));
        dxM = options.FOVxOrig / NxM; % Multiresolution voxel sizes
        dyM = options.FOVyOrig / NyM;
        dzM = options.axialFOVOrig / NzM;
        type6MultiRes = isfield(options, 'projector_type') && options.projector_type == 6;
        legacyEFOV = isfield(options, 'legacyEFOV') && options.legacyEFOV;
        coarseSlabSpacing = type6MultiRes || legacyEFOV;
        if legacyEFOV
            sideVoxels = @(len, d) round(double(len) / double(d));
        else
            sideVoxels = @(len, d) max(0, ceil(double(len) / double(d) - 1e-6));
        end

        % A shifted EFOV can leave one side with zero or negative thickness
        % at the active coarse resolution. Disable that EFOV direction before
        % constructing slab dimensions so no zero-sized volume reaches the
        % projector.
        if options.axialEFOV
            zLow = (options.axial_fov - options.axialFOVOrig) / 2 - options.eFOVShift(3);
            zHigh = (options.axial_fov - options.axialFOVOrig) / 2 + options.eFOVShift(3);
            if coarseSlabSpacing
                sideCounts = [sideVoxels(zLow, dzM), sideVoxels(zHigh, dzM)];
            else
                sideCounts = [round(zLow / dzM), round(zHigh / dzM)];
            end
            if min(sideCounts) <= 0
                warning('Axial extended FOV is smaller than one multi-resolution voxel on a shifted side; disabling axial EFOV.')
                options.axialEFOV = false;
                options.Nz = options.NzOrig;
                options.axial_fov = options.axialFOVOrig;
            end
        end
        if options.transaxialEFOV
            xLow = (options.FOVa_x - options.FOVxOrig) / 2 - options.eFOVShift(1);
            xHigh = (options.FOVa_x - options.FOVxOrig) / 2 + options.eFOVShift(1);
            yLow = (options.FOVa_y - options.FOVyOrig) / 2 - options.eFOVShift(2);
            yHigh = (options.FOVa_y - options.FOVyOrig) / 2 + options.eFOVShift(2);
            if coarseSlabSpacing
                sideCounts = [sideVoxels(xLow, dxM), sideVoxels(xHigh, dxM), ...
                    sideVoxels(yLow, dyM), sideVoxels(yHigh, dyM)];
            else
                sideCounts = [round(xLow / dxM), round(xHigh / dxM), ...
                    round(yLow / dyM), round(yHigh / dyM)];
            end
            if min(sideCounts) <= 0
                warning('Transaxial extended FOV is smaller than one multi-resolution voxel on a shifted side; disabling transaxial EFOV.')
                options.transaxialEFOV = false;
                options.Nx = options.NxOrig;
                options.Ny = options.NyOrig;
                options.FOVa_x = options.FOVxOrig;
                options.FOVa_y = options.FOVyOrig;
            end
        end

        if options.axialEFOV || options.transaxialEFOV
            
        FOVxM0 = options.FOVxOrig; % Size of FOV 0 (main volume)
        FOVyM0 = options.FOVyOrig;
        FOVzM0 = options.axialFOVOrig;

        NxM0 = options.NxOrig;
        NyM0 = options.NyOrig;
        NzM0 = options.NzOrig;

        if options.axialEFOV
            FOVxM1 = options.FOVxOrig;
            FOVxM2 = options.FOVxOrig;
            NxM1 = round(FOVxM1 / dxM);
            NxM2 = round(FOVxM2 / dxM);

            FOVyM1 = options.FOVyOrig;
            FOVyM2 = options.FOVyOrig;
            NyM1 = round(FOVyM1 / dyM);
            NyM2 = round(FOVyM2 / dyM);

            requestedZLow = (options.axial_fov - options.axialFOVOrig) / 2 - options.eFOVShift(3);
            requestedZHigh = (options.axial_fov - options.axialFOVOrig) / 2 + options.eFOVShift(3);
            if coarseSlabSpacing
                NzM1 = sideVoxels(requestedZLow, dzM);
                NzM2 = sideVoxels(requestedZHigh, dzM);
                FOVzM1 = NzM1 * dzM;
                FOVzM2 = NzM2 * dzM;
            else
                FOVzM1 = requestedZLow;
                FOVzM2 = requestedZHigh;
                NzM1 = round(FOVzM1 / dzM);
                NzM2 = round(FOVzM2 / dzM);
            end
        end

        if options.transaxialEFOV
            requestedXLow = (options.FOVa_x - options.FOVxOrig) / 2 - options.eFOVShift(1);
            requestedXHigh = (options.FOVa_x - options.FOVxOrig) / 2 + options.eFOVShift(1);
            requestedYLow = (options.FOVa_y - options.FOVyOrig) / 2 - options.eFOVShift(2);
            requestedYHigh = (options.FOVa_y - options.FOVyOrig) / 2 + options.eFOVShift(2);
            FOVxM5 = options.FOVxOrig;
            FOVxM6 = options.FOVxOrig;
            NxM5 = NxM;
            NxM6 = NxM;
            if coarseSlabSpacing
                NxM3 = sideVoxels(requestedXLow, dxM);
                NxM4 = sideVoxels(requestedXHigh, dxM);
                FOVxM3 = NxM3 * dxM;
                FOVxM4 = NxM4 * dxM;
                NyM5 = sideVoxels(requestedYLow, dyM);
                NyM6 = sideVoxels(requestedYHigh, dyM);
                FOVyM5 = NyM5 * dyM;
                FOVyM6 = NyM6 * dyM;
                NyM3 = NyM + NyM5 + NyM6;
                NyM4 = NyM3;
                FOVyM3 = NyM3 * dyM;
                FOVyM4 = FOVyM3;
            else
                FOVxM3 = requestedXLow;
                FOVxM4 = requestedXHigh;
                NxM3 = round(FOVxM3 / dxM);
                NxM4 = round(FOVxM4 / dxM);
                FOVyM3 = options.FOVa_y;
                FOVyM4 = options.FOVa_y;
                FOVyM5 = requestedYLow;
                FOVyM6 = requestedYHigh;
                NyM3 = round(FOVyM3 / dyM);
                NyM4 = round(FOVyM4 / dyM);
                NyM5 = round(FOVyM5 / dyM);
                NyM6 = round(FOVyM6 / dyM);
            end
        end

        if options.axialEFOV && options.transaxialEFOV % Both transaxial and axial FOVs are extended.
            options.nMultiVolumes = 6;

            options.FOVa_x = ([FOVxM0, FOVxM1, FOVxM2, FOVxM3, FOVxM4, FOVxM5, FOVxM6]);
            options.Nx = uint32([NxM0, NxM1, NxM2, NxM3, NxM4, NxM5, NxM6]);

            options.FOVa_y = [FOVyM0, FOVyM1, FOVyM2, FOVyM3, FOVyM4, FOVyM5, FOVyM6];
            options.Ny = uint32([NyM0, NyM1, NyM2, NyM3, NyM4, NyM5, NyM6]);

            if coarseSlabSpacing
                NzM3 = NzM + NzM1 + NzM2;
                FOVzM3 = NzM3 * dzM;
            else
                FOVzM3 = options.axial_fov;
                NzM3 = round(FOVzM3 / dzM);
            end
            FOVzM4 = FOVzM3;
            FOVzM5 = FOVzM3;
            FOVzM6 = FOVzM3;
            options.axial_fov = [FOVzM0, FOVzM1, FOVzM2, FOVzM3, FOVzM4, FOVzM5, FOVzM6];
            NzM4 = NzM3;
            NzM5 = NzM3;
            NzM6 = NzM3;
            options.Nz = uint32([NzM0, NzM1, NzM2, NzM3, NzM4, NzM5, NzM6]);
        elseif options.transaxialEFOV && ~options.axialEFOV % Only the transaxial FOV is extended
            options.nMultiVolumes = 4;

            options.FOVa_x = [FOVxM0, FOVxM3, FOVxM4, FOVxM5, FOVxM6];
            options.Nx = uint32([NxM0, NxM3, NxM4, NxM5, NxM6]);

            options.FOVa_y = [FOVyM0, FOVyM3, FOVyM4, FOVyM5, FOVyM6];
            options.Ny = uint32([NyM0, NyM3, NyM4, NyM5, NyM6]);

            % z: not extended
            options.axial_fov = [options.axialFOVOrig, options.axialFOVOrig, options.axialFOVOrig, options.axialFOVOrig, options.axialFOVOrig];
            options.Nz = uint32([NzM0, NzM, NzM, NzM, NzM]);
        else % Only axial FOV is extended
            options.nMultiVolumes = 2;

            options.FOVa_x = [FOVxM0, FOVxM1, FOVxM2];
            options.Nx = uint32([NxM0, NxM1, NxM2]);

            options.FOVa_y = [FOVyM0, FOVyM1, FOVyM2];
            options.Ny = uint32([NyM0, NyM1, NyM2]);

            options.axial_fov = [FOVzM0, FOVzM1, FOVzM2];
            options.Nz = uint32([NzM0, NzM1, NzM2]);
        end

        if type6MultiRes && ~legacyEFOV
            fineSpacing = double(options.imageAttenuationFineSpacing(:).');
            padLowMm = [0, 0, 0];
            padHighMm = [0, 0, 0];
            if options.transaxialEFOV
                padLowMm(1) = max(FOVxM3 - requestedXLow, 0);
                padHighMm(1) = max(FOVxM4 - requestedXHigh, 0);
                padLowMm(2) = max(FOVyM5 - requestedYLow, 0);
                padHighMm(2) = max(FOVyM6 - requestedYHigh, 0);
            end
            if options.axialEFOV
                padLowMm(3) = max(FOVzM1 - requestedZLow, 0);
                padHighMm(3) = max(FOVzM2 - requestedZHigh, 0);
            end
            options.multiResPadLow = padLowMm ./ fineSpacing;
            options.multiResPadHigh = padHighMm ./ fineSpacing;
            fullDims = double([options.NxFull, options.NyFull, options.NzFull]);
            options.multiResUnionDims = round(fullDims + options.multiResPadLow + options.multiResPadHigh);
            options.multiResPadExact = all(abs(options.multiResPadLow - round(options.multiResPadLow)) < 1e-3) && ...
                all(abs(options.multiResPadHigh - round(options.multiResPadHigh)) < 1e-3);
        end

        if options.axialEFOV
            axialExtension = sum(options.axial_fov(1:3)) / options.axialFOVOrig * 100;
        else
            axialExtension = 100;
        end
        if options.transaxialEFOV
            if options.nMultiVolumes == 6
                transaxialExtensionX = (options.FOVa_x(4) + options.FOVa_x(1) + options.FOVa_x(5)) / options.FOVxOrig * 100;
                transaxialExtensionY = (options.FOVa_y(6) + options.FOVa_y(1) + options.FOVa_y(7)) / options.FOVyOrig * 100;
            else
                transaxialExtensionX = (options.FOVa_x(2) + options.FOVa_x(1) + options.FOVa_x(3)) / options.FOVxOrig * 100;
                transaxialExtensionY = (options.FOVa_y(4) + options.FOVa_y(1) + options.FOVa_y(5)) / options.FOVyOrig * 100;
            end
        else
            transaxialExtensionX = 100;
            transaxialExtensionY = 100;
        end

        disp(['Axial FOV extension is ' num2str(axialExtension) ' % (z) of the original'])
        disp(['Transaxial FOV extension is ' num2str(transaxialExtensionX) ' % (x), ' num2str(transaxialExtensionY) ' % (y) of the original'])

        if options.useMaskBP && isfield(options, 'maskBP') && (iscell(options.maskBP) || numel(options.maskBP) > 1)
            if isfield(options, 'partitions')
                if numel(options.partitions) > 1
                    partitions = numel(options.partitions);
                elseif isempty(options.partitions)
                    partitions = 1;
                else
                    partitions = options.partitions;
                end
            else
                partitions = 1;
            end
            maskBP = options.maskBP;
            if iscell(maskBP)
                for tt = 1 : numel(maskBP)
                    maskVol = maskBP{tt};
                    if size(maskVol, 3) == 1 && options.NzFull > 1
                        maskVol = repmat(maskVol, 1, 1, double(options.NzFull));
                    end
                    options.maskBP{tt} = uint8(multiResReshape(uint8(maskVol), options) > 0);
                end
            else
                maskVol = maskBP;
                if size(maskVol, 3) == 1 && options.NzFull > 1
                    maskVol = repmat(maskVol, 1, 1, double(options.NzFull));
                end
                maskBP = uint8(multiResReshape(uint8(maskVol), options) > 0);
                if partitions > 1
                    options.maskBP = repmat({maskBP}, partitions, 1);
                else
                    options.maskBP = maskBP;
                end
            end
            options.maskBPZ = max(options.Nz);
        end

        if numel(options.x0) == double(options.Nx(1)) * double(options.Ny(1)) * double(options.Nz(1))
            mainX0 = options.x0(:);
            sideCount = sum(double(options.Nx(2:end)) .* double(options.Ny(2:end)) .* double(options.Nz(2:end)));
            options.x0 = [mainX0; repmat(min(mainX0), sideCount, 1)];
        else
            options.x0 = multiResReshape(options.x0, options);
        end

        options.NxPrior = options.Nx(1);
        options.NyPrior = options.Ny(1);
        options.NzPrior = options.Nz(1);
        else
            % Neither direction has a usable extension left: skip
            % multi-resolution volume creation entirely.
            options.useEFOV = false;
            options.useMultiResolutionVolumes = false;
            options.nMultiVolumes = 0;
            options.Nx = options.NxOrig;
            options.Ny = options.NyOrig;
            options.Nz = options.NzOrig;
            options.FOVa_x = options.FOVxOrig;
            options.FOVa_y = options.FOVyOrig;
            options.axial_fov = options.axialFOVOrig;
            originalSize = double([options.Nx, options.Ny, options.Nz]);
            fullSize = double([nx, ny, nz]);
            added = fullSize - originalSize;
            first = 1 + max(0, min(added, round(added / 2 - ...
                double(options.eFOVShift(:).') ./ options.imageAttenuationFineSpacing)));
            if numel(options.x0) == prod(fullSize)
                initialImage = reshape(options.x0, fullSize);
                options.x0 = initialImage(first(1) + (0:originalSize(1)-1), ...
                    first(2) + (0:originalSize(2)-1), first(3) + (0:originalSize(3)-1));
            end
            options.NxFull = options.Nx;
            options.NyFull = options.Ny;
            options.NzFull = options.Nz;
            options.eFOVShift = [0 0 0];
            options.eFOVIndices = ones(options.Nz, 1, 'uint8');
            options.maskPrior = ones(options.Nx, options.Ny, 'uint8');
            if options.useMaskBP && isfield(options, 'maskBP') && ~iscell(options.maskBP) && numel(options.maskBP) > 1
                options.maskPrior = options.maskPrior - uint8(~options.maskBP);
            end
            options.NxPrior = options.Nx;
            options.NyPrior = options.Ny;
            options.NzPrior = options.Nz;
        end
    else
        % This is for non-multiresolution case
        % The idea is that priors/regularization is not computed in the
        % extended region
        fullSize = double([options.Nx, options.Ny, options.Nz]);
        originalSize = double([options.NxOrig, options.NyOrig, options.NzOrig]);
        spacing = double([options.FOVa_x, options.FOVa_y, options.axial_fov]) ./ fullSize;
        added = fullSize - originalSize;
        first = 1 + max(0, min(added, round(added / 2 - double(options.eFOVShift(:).') ./ spacing)));
        options.eFOVCropStart = first;
        if ~isfield(options, 'eFOVIndices') || numel(options.eFOVIndices) < 1
            options.eFOVIndices = zeros(options.Nz,1,'uint8');
            options.eFOVIndices(first(3) + (0 : double(options.NzOrig) - 1)) = 1;
        end
        options.eFOVIndices = uint8(options.eFOVIndices);
        options.NzPrior = sum(options.eFOVIndices);
        options.maskPrior = zeros(options.Nx, options.Ny, 'uint8');
        options.maskPrior(first(1) + (0 : double(options.NxOrig) - 1), ...
            first(2) + (0 : double(options.NyOrig) - 1)) = 1;
        options.NxPrior = options.NxOrig;
        options.NyPrior = options.NyOrig;
        if options.useMaskBP || options.usePriorMask
            options.maskPrior = options.maskPrior - uint8(~options.maskBP);
        end
    end
else
    options.eFOVShift = [0 0 0];
    options.Nx = uint32(options.Nx);
    options.Ny = uint32(options.Ny);
    options.Nz = uint32(options.Nz);
    options.NxFull = options.Nx;
    options.NyFull = options.Ny;
    options.NzFull = options.Nz;
end
if options.offsetCorrection
    nP = options.nProjections;
    s = double(options.x([1 2], 1:nP));
    d = double(options.x([4 5], 1:nP));
    u = double(options.z([1 2], 1:nP));
    % Position along the detector row direction where the central ray crosses the rotation axis.
    t = (s(2,:) .* d(1,:) - s(1,:) .* d(2,:)) ./ (s(1,:) .* u(2,:) - s(2,:) .* u(1,:));
    detectorWidth = double(options.nRowsD) * double(options.dPitchX);
    T = (t(:) + double(options.nRowsD) / 2) * double(options.dPitchX);
    if any(T <= 0 | T >= detectorWidth)
        warning('Offset correction: the central ray is outside the detector for some projections, clamping the offset limit.')
    end
    options.OffsetLimit = cast(min(max(T, 1e-3 * double(options.dPitchX)), ...
        detectorWidth - 1e-3 * double(options.dPitchX)), options.cType);
end
end

function outputVol = multiResReshape(inputVol, options)
    scale = double(options.multiResolutionScale);
    maskInput = islogical(inputVol) || isa(inputVol, 'uint8');
    if ~maskInput && isfield(options, 'multiResPadExact') && options.multiResPadExact
        inputVol = padMultiResVolume(inputVol, options, false);
    end
    if maskInput
        % Rounded coarse voxel counts do not locate the fine tile. Sample
        % the original full-FOV mask at each tile's physical voxel centers.
        tileFOV = double([options.FOVa_x(:), options.FOVa_y(:), options.axial_fov(:)]);
        tileDims = double([options.Nx(:), options.Ny(:), options.Nz(:)]);
        tileOffset = zeros(size(tileFOV));
        if options.nMultiVolumes == 6
            fullFOV = [sum(tileFOV([4 1 5], 1)), sum(tileFOV([6 1 7], 2)), sum(tileFOV([2 1 3], 3))];
            mainOffset = [tileFOV(4, 1), tileFOV(6, 2), tileFOV(2, 3)];
            tileOffset(1, :) = mainOffset;
            tileOffset(2, :) = [mainOffset(1:2), 0];
            tileOffset(3, :) = [mainOffset(1:2), mainOffset(3) + tileFOV(1, 3)];
            tileOffset(5, 1) = mainOffset(1) + tileFOV(1, 1);
            tileOffset(6, 1) = mainOffset(1);
            tileOffset(7, 1:2) = [mainOffset(1), mainOffset(2) + tileFOV(1, 2)];
        elseif options.nMultiVolumes == 4
            fullFOV = [sum(tileFOV([2 1 3], 1)), sum(tileFOV([4 1 5], 2)), tileFOV(1, 3)];
            mainOffset = [tileFOV(2, 1), tileFOV(4, 2), 0];
            tileOffset(1, :) = mainOffset;
            tileOffset(3, 1) = mainOffset(1) + tileFOV(1, 1);
            tileOffset(4, 1) = mainOffset(1);
            tileOffset(5, 1:2) = [mainOffset(1), mainOffset(2) + tileFOV(1, 2)];
        else
            fullFOV = [tileFOV(1, 1:2), sum(tileFOV([2 1 3], 3))];
            tileOffset(1, 3) = tileFOV(2, 3);
            tileOffset(3, 3) = tileFOV(2, 3) + tileFOV(1, 3);
        end
        inputDims = double([size(inputVol, 1), size(inputVol, 2), size(inputVol, 3)]);
        inputFOV = fullFOV;
        inputPadLow = [0, 0, 0];
        if isfield(options, 'imageAttenuationFineFOV')
            inputFOV = double(options.imageAttenuationFineFOV(:).');
        end
        if isfield(options, 'multiResPadLow')
            inputPadLow = double(options.multiResPadLow(:).') .* double(options.imageAttenuationFineSpacing(:).');
        end
        tiles = cell(size(tileDims, 1), 1);
        for volume = 1:numel(tiles)
            index = cell(1, 3);
            for axis = 1:3
                centers = tileOffset(volume, axis) + ...
                    ((0:tileDims(volume, axis)-1) + 0.5) * tileFOV(volume, axis) / tileDims(volume, axis);
                centers = centers - inputPadLow(axis);
                index{axis} = max(1, min(inputDims(axis), floor(centers * inputDims(axis) / inputFOV(axis)) + 1));
            end
            tile = inputVol(index{1}, index{2}, index{3});
            tiles{volume} = uint8(tile(:) > 0);
        end
        outputVol = vertcat(tiles{:});
        return;
    end
    resizeMethod = 'linear';
    if maskInput
        resizeMethod = 'nearest';
    end
    if options.nMultiVolumes == 6
        lowResSize = [
            double(options.Nx(4)) + round(double(options.Nx(1)) * scale) + double(options.Nx(5)), ...
            double(options.Ny(6)) + round(double(options.Ny(1)) * scale) + double(options.Ny(7)), ...
            double(options.Nz(2)) + round(double(options.Nz(1)) * scale) + double(options.Nz(3))
        ];
        lowResSize = max(lowResSize, double([max(options.Nx(2:end)), max(options.Ny(2:end)), max(options.Nz(2:end))]));
        highResSize = [
            round(double(options.Nx(4)) / scale) + double(options.Nx(1)) + round(double(options.Nx(5)) / scale), ...
            round(double(options.Ny(6)) / scale) + double(options.Ny(1)) + round(double(options.Ny(7)) / scale), ...
            round(double(options.Nz(2)) / scale) + double(options.Nz(1)) + round(double(options.Nz(3)) / scale)
        ];

        if exist('imresize3','file') == 2
            highResVol = single(imresize3(inputVol, highResSize, resizeMethod));
            lowResVol = single(imresize3(inputVol, lowResSize, resizeMethod));
        else
            [row, col, plane] = ndgrid( ...
                linspace(1, size(inputVol, 1), highResSize(1)), ...
                linspace(1, size(inputVol, 2), highResSize(2)), ...
                linspace(1, size(inputVol, 3), highResSize(3)));
            highResVol = single(interp3(single(inputVol), col, row, plane, resizeMethod));
            [row, col, plane] = ndgrid( ...
                linspace(1, size(inputVol, 1), lowResSize(1)), ...
                linspace(1, size(inputVol, 2), lowResSize(2)), ...
                linspace(1, size(inputVol, 3), lowResSize(3)));
            lowResVol = single(interp3(single(inputVol), col, row, plane, resizeMethod));
        end

        highStart = [
            round(double(options.Nx(4)) / scale) + 1, ...
            round(double(options.Ny(6)) / scale) + 1, ...
            round(double(options.Nz(2)) / scale) + 1
        ];
        lowStart = [
            double(options.Nx(4)) + 1, ...
            double(options.Ny(6)) + 1, ...
            double(options.Nz(2)) + 1
        ];
        lowMainSize = [
            round(double(options.Nx(1)) * scale), ...
            round(double(options.Ny(1)) * scale), ...
            round(double(options.Nz(1)) * scale)
        ];

        vol0 = highResVol(highStart(1) : highStart(1) + double(options.Nx(1)) - 1, highStart(2) : highStart(2) + double(options.Ny(1)) - 1, highStart(3) : highStart(3) + double(options.Nz(1)) - 1);
        vol1 = lowResVol(lowStart(1) : lowStart(1) + double(options.Nx(2)) - 1, lowStart(2) : lowStart(2) + double(options.Ny(2)) - 1, 1 : double(options.Nz(2)));
        vol2 = lowResVol(lowStart(1) : lowStart(1) + double(options.Nx(3)) - 1, lowStart(2) : lowStart(2) + double(options.Ny(3)) - 1, lowStart(3) + lowMainSize(3) : lowStart(3) + lowMainSize(3) + double(options.Nz(3)) - 1);
        vol3 = lowResVol(1 : double(options.Nx(4)), 1 : double(options.Ny(4)), 1 : double(options.Nz(4)));
        vol4 = lowResVol(lowStart(1) + lowMainSize(1) : lowStart(1) + lowMainSize(1) + double(options.Nx(5)) - 1, 1 : double(options.Ny(5)), 1 : double(options.Nz(5)));
        vol5 = lowResVol(lowStart(1) : lowStart(1) + double(options.Nx(6)) - 1, 1 : double(options.Ny(6)), 1 : double(options.Nz(6)));
        vol6 = lowResVol(lowStart(1) : lowStart(1) + double(options.Nx(7)) - 1, lowStart(2) + lowMainSize(2) : lowStart(2) + lowMainSize(2) + double(options.Ny(7)) - 1, 1 : double(options.Nz(7)));

        outputVol = [vol0(:); vol1(:); vol2(:); vol3(:); vol4(:); vol5(:); vol6(:)];
        if maskInput
            outputVol = uint8(outputVol > 0);
        else
            outputVol = single(outputVol);
        end
    elseif options.nMultiVolumes == 4
        lowResSize = [
            double(options.Nx(2)) + round(double(options.Nx(1)) * scale) + double(options.Nx(3)), ...
            double(options.Ny(4)) + round(double(options.Ny(1)) * scale) + double(options.Ny(5)), ...
            round(double(options.Nz(1)) * scale)
        ];
        lowResSize = max(lowResSize, double([max(options.Nx(2:end)), max(options.Ny(2:end)), max(options.Nz(2:end))]));
        highResSize = [
            round(double(options.Nx(2)) / scale) + double(options.Nx(1)) + round(double(options.Nx(3)) / scale), ...
            round(double(options.Ny(4)) / scale) + double(options.Ny(1)) + round(double(options.Ny(5)) / scale), ...
            double(options.Nz(1))
        ];

        if exist('imresize3','file') == 2
            highResVol = single(imresize3(inputVol, highResSize, resizeMethod));
            lowResVol = single(imresize3(inputVol, lowResSize, resizeMethod));
        else
            [row, col, plane] = ndgrid( ...
                linspace(1, size(inputVol, 1), highResSize(1)), ...
                linspace(1, size(inputVol, 2), highResSize(2)), ...
                linspace(1, size(inputVol, 3), highResSize(3)));
            highResVol = single(interp3(single(inputVol), col, row, plane, resizeMethod));
            [row, col, plane] = ndgrid( ...
                linspace(1, size(inputVol, 1), lowResSize(1)), ...
                linspace(1, size(inputVol, 2), lowResSize(2)), ...
                linspace(1, size(inputVol, 3), lowResSize(3)));
            lowResVol = single(interp3(single(inputVol), col, row, plane, resizeMethod));
        end

        highStart = [
            round(double(options.Nx(2)) / scale) + 1, ...
            round(double(options.Ny(4)) / scale) + 1, ...
            1
        ];
        lowStart = [
            double(options.Nx(2)) + 1, ...
            double(options.Ny(4)) + 1, ...
            1
        ];
        lowMainSize = [
            round(double(options.Nx(1)) * scale), ...
            round(double(options.Ny(1)) * scale), ...
            round(double(options.Nz(1)) * scale)
        ];

        vol0 = highResVol(highStart(1) : highStart(1) + double(options.Nx(1)) - 1, highStart(2) : highStart(2) + double(options.Ny(1)) - 1, 1 : double(options.Nz(1)));
        vol1 = lowResVol(1 : double(options.Nx(2)), 1 : double(options.Ny(2)), 1 : double(options.Nz(2)));
        vol2 = lowResVol(lowStart(1) + lowMainSize(1) : lowStart(1) + lowMainSize(1) + double(options.Nx(3)) - 1, 1 : double(options.Ny(3)), 1 : double(options.Nz(3)));
        vol3 = lowResVol(lowStart(1) : lowStart(1) + double(options.Nx(4)) - 1, 1 : double(options.Ny(4)), 1 : double(options.Nz(4)));
        vol4 = lowResVol(lowStart(1) : lowStart(1) + double(options.Nx(5)) - 1, lowStart(2) + lowMainSize(2) : lowStart(2) + lowMainSize(2) + double(options.Ny(5)) - 1, 1 : double(options.Nz(5)));

        outputVol = [vol0(:); vol1(:); vol2(:); vol3(:); vol4(:)];
        if maskInput
            outputVol = uint8(outputVol > 0);
        else
            outputVol = single(outputVol);
        end
    elseif options.nMultiVolumes == 2
        lowResSize = [
            round(double(options.Nx(1)) * scale), ...
            round(double(options.Ny(1)) * scale), ...
            double(options.Nz(2)) + round(double(options.Nz(1)) * scale) + double(options.Nz(3))
        ];
        lowResSize = max(lowResSize, double([max(options.Nx(2:end)), max(options.Ny(2:end)), max(options.Nz(2:end))]));
        highResSize = [
            double(options.Nx(1)), ...
            double(options.Ny(1)), ...
            round(double(options.Nz(2)) / scale) + double(options.Nz(1)) + round(double(options.Nz(3)) / scale)
        ];

        if exist('imresize3','file') == 2
            highResVol = single(imresize3(inputVol, highResSize, resizeMethod));
            lowResVol = single(imresize3(inputVol, lowResSize, resizeMethod));
        else
            [row, col, plane] = ndgrid( ...
                linspace(1, size(inputVol, 1), highResSize(1)), ...
                linspace(1, size(inputVol, 2), highResSize(2)), ...
                linspace(1, size(inputVol, 3), highResSize(3)));
            highResVol = single(interp3(single(inputVol), col, row, plane, resizeMethod));
            [row, col, plane] = ndgrid( ...
                linspace(1, size(inputVol, 1), lowResSize(1)), ...
                linspace(1, size(inputVol, 2), lowResSize(2)), ...
                linspace(1, size(inputVol, 3), lowResSize(3)));
            lowResVol = single(interp3(single(inputVol), col, row, plane, resizeMethod));
        end

        highStart = round(double(options.Nz(2)) / scale) + 1;
        lowStart = double(options.Nz(2)) + 1;
        lowMainSize = round(double(options.Nz(1)) * scale);

        vol0 = highResVol(1 : double(options.Nx(1)), 1 : double(options.Ny(1)), highStart : highStart + double(options.Nz(1)) - 1);
        vol1 = lowResVol(1 : double(options.Nx(2)), 1 : double(options.Ny(2)), 1 : double(options.Nz(2)));
        vol2 = lowResVol(1 : double(options.Nx(3)), 1 : double(options.Ny(3)), lowStart + lowMainSize : lowStart + lowMainSize + double(options.Nz(3)) - 1);

        outputVol = [vol0(:); vol1(:); vol2(:)];
        if maskInput
            outputVol = uint8(outputVol > 0);
        else
            outputVol = single(outputVol);
        end
    end
end
