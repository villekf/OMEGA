function options = parseInputData(options, index)
%PARSEINPUTDATA Perform subset data division
%   Since certain subset types require the input measurement and correction
%   data to be ordered in a specific way, this function makes sure that the
%   data is correctly ordered. Not all subset types require this reordering
if numel(options.partitions) > 1
    partitions = numel(options.partitions);
elseif isfield(options,'Nt') && options.Nt > 1
    partitions = options.Nt;
else
    partitions = options.partitions;
end
% The measurement data can be empty when only the corrections are reordered (e.g. the projectorClass initCorrections),
% in which case the measurement data reordering is skipped
hasSinM = isfield(options, 'SinM') && ~isempty(options.SinM) && ~(iscell(options.SinM) && all(cellfun(@isempty, options.SinM)));
if options.subsets > 1 && options.subset_type > 0
    if ~options.largeDim && hasSinM
        if partitions > 1
            for ff = 1 : partitions
                if ~options.use_raw_data
                    if iscell(options.SinM)
                        temp = options.SinM{ff};
                    else
                        if options.listmode == 0
                            if options.TOF
                                if ndims(options.SinM) == 6
                                    temp = options.SinM(:,:,:,:,:,ff);
                                else
                                    temp = options.SinM(:,:,:,:,ff);
                                end
                            else
                                if ndims(options.SinM) == 6
                                    temp = options.SinM(:,:,:,:,:,ff);
                                else
                                    temp = options.SinM(:,:,:,ff);
                                end
                            end
                        else
                            temp = options.SinM(:,ff);
                        end
                    end
                    if options.NSinos ~= options.TotSinos && options.listmode == 0
                        temp = temp(:,:,1:options.NSinos,:);
                    end
                else
                    temp = single(full(options.SinM{ff}));
                end
                koko = size(temp);
                if options.TOF && options.listmode == 0
                    if options.subset_type >= 8
                        temp = temp(:,:,index,:);
                    else
                        temp = reshape(temp, numel(temp) / options.TOF_bins, options.TOF_bins);
                        temp = temp(index,:);
                    end
                else
                    if options.subset_type >= 8
                        if iscell(index)
                            temp = temp(:,:,index{ff});
                        else
                            temp = temp(:,:,index);
                        end
                    else
                        if iscell(index)
                            temp = temp(index{ff});
                        else
                            temp = temp(index);
                        end
                    end
                end
                temp = reshape(temp, koko);
                if iscell(options.SinM)
                    options.SinM{ff} = temp(:);
                else
                    if options.listmode == 0
                        if options.TOF
                            if ndims(options.SinM) == 6
                                options.SinM(:,:,:,:,:,ff) = temp;
                            else
                                options.SinM(:,:,:,:,ff) = temp;
                            end
                        else
                            if ndims(options.SinM) == 6
                                options.SinM(:,:,:,:,:,ff) = temp;
                            else
                                options.SinM(:,:,:,ff) = temp;
                            end
                        end
                    else
                        options.SinM(:,ff) = temp(:);
                    end
                end
            end
            clear temp
        else
            if ~options.use_raw_data
                if options.NSinos ~= options.TotSinos && options.listmode == 0
                    if iscell(options.SinM)
                        options.SinM{1} = options.SinM{1}(:,:,1:options.NSinos,:);
                    else
                        options.SinM = options.SinM(:,:,1:options.NSinos,:);
                    end
                end
            else
                options.SinM = single(full(options.SinM{1}));
            end
            if options.subset_type >= 8
                if iscell(options.SinM)
                    options.SinM{1} = reshape(options.SinM{1}, options.nRowsD, options.nColsD, options.nProjections, options.TOF_bins);
                else
                    options.SinM = reshape(options.SinM, options.nRowsD, options.nColsD, options.nProjections, options.TOF_bins);
                end
            end
            if options.TOF && options.listmode == 0
                if options.subset_type >= 8
                    if iscell(options.SinM)
                        options.SinM{1} = options.SinM{1}(:,:,index,:);
                    else
                        options.SinM = options.SinM(:,:,index,:);
                    end
                else
                    if iscell(options.SinM)
                        options.SinM{1} = reshape(options.SinM{1}, numel(options.SinM{1}) / options.TOF_bins, options.TOF_bins);
                        options.SinM{1} = options.SinM{1}(index,:);
                    else
                        options.SinM = reshape(options.SinM, numel(options.SinM) / options.TOF_bins, options.TOF_bins);
                        options.SinM = options.SinM(index,:);
                    end
                end
            else
                if options.subset_type >= 8
                    if iscell(options.SinM)
                        options.SinM{1} = options.SinM{1}(:,:,index);
                    else
                        options.SinM = options.SinM(:,:,index);
                    end
                elseif options.subset_type > 0
                    if iscell(options.SinM)
                        options.SinM{1} = options.SinM{1}(index);
                    else
                        options.SinM = options.SinM(index);
                    end
                end
            end
            if iscell(options.SinM)
                options.SinM{1} = options.SinM{1}(:);
            else
                options.SinM = options.SinM(:);
            end
        end
    end
    if options.normalization_correction && options.corrections_during_reconstruction
        detectorIndexedNorm = options.SPECT && options.normZ == options.nHeads;
        if options.use_raw_data == false && options.NSinos ~= options.TotSinos && ~iscell(options.normalization) && ~detectorIndexedNorm
            options.normalization = options.normalization(1:options.NSinos*options.Ndist*options.Nang);
        end
        if detectorIndexedNorm
            options.normalization = options.normalization(:);
        elseif options.subset_type >= 8
            if iscell(index)
                options.normalization = reorderDynamicProjectionData(options.normalization, index, ...
                    options.Ndist, options.Nang, 'normalization images');
            elseif partitions > 1
                dynamicIndex = repmat({index(:)}, partitions, 1);
                options.normalization = reorderDynamicProjectionData(options.normalization, dynamicIndex, ...
                    options.Ndist, options.Nang, 'normalization images');
            else
                options.normalization = reshape(options.normalization, options.Ndist, options.Nang, []);
                options.normalization = options.normalization(:,:,index,:);
                options.normalization = options.normalization(:);
            end
        else
            options.normalization = options.normalization(index);
        end
    end
    if options.additionalCorrection && isfield(options,'corrVector') && numel(options.corrVector) > 1
        if iscell(options.corrVector)
            % Per-timestep cells: the same (per-frame-identical, see below) index is
            % applied to every cell already, one frame per cell, so no partition loop
            % is needed here.
            if options.subset_type >= 8
                for kk = 1 : numel(options.corrVector)
                    options.corrVector{kk} = reshape(options.corrVector{kk}, options.Ndist, options.Nang, []);
                    if iscell(index)
                        options.corrVector{kk} = options.corrVector{kk}(:,:,index{kk},:);
                    else
                        options.corrVector{kk} = options.corrVector{kk}(:,:,index,:);
                    end
                    options.corrVector{kk} = options.corrVector{kk}(:);
                end
            else
                for kk = 1 : numel(options.corrVector)
                    options.corrVector{kk} = options.corrVector{kk}(index);
                end
            end
        else
            % A non-cell corrVector can either be a single frame that is implicitly
            % reused for every timestep, or a concatenation of `partitions` per-timestep
            % frames (one frame per timestep). The latter must be permuted frame by
            % frame -- mirroring the SinDelayed per-partition loop below -- and matches
            % how the C++ side offsets into corrVector/extraCorr by kokoNonTOF *
            % timestep (ProjectorClass.h: "size_scat is the TOTAL element count ...
            % across all Nt frames ... while kokoNonTOF is exactly one timestep's frame
            % size"). Permuting the whole concatenated array at once (as if it were a
            % single frame), as before, silently kept only one frame's worth of
            % subset-selected data for the per-timestep case.
            oneFrame = 0;
            if isfield(options, 'totMeas')
                oneFrame = options.totMeas;
            end
            if partitions > 1 && oneFrame > 0 && numel(options.corrVector) == oneFrame * partitions
                corrFrames = cell(partitions, 1);
                for ff = 1 : partitions
                    temp = options.corrVector((ff - 1) * oneFrame + 1 : ff * oneFrame);
                    if options.subset_type >= 8
                        temp = reshape(temp, options.Ndist, options.Nang, []);
                        temp = temp(:,:,index,:);
                        temp = temp(:);
                    else
                        temp = temp(index);
                    end
                    corrFrames{ff} = temp(:);
                end
                options.corrVector = cell2mat(corrFrames);
            else
                if options.subset_type >= 8
                    options.corrVector = reshape(options.corrVector, options.Ndist, options.Nang, []);
                    options.corrVector = options.corrVector(:,:,index,:);
                    options.corrVector = options.corrVector(:);
                else
                    options.corrVector = options.corrVector(index);
                end
            end
        end
    end
    if ~options.largeDim
        if (options.randoms_correction || (options.scatter_correction && options.subtract_scatter)) && options.corrections_during_reconstruction ...
                && ~options.reconstruct_trues && ~options.reconstruct_scatter
            if partitions > 1
                for ff = 1 : partitions
                    if ~options.use_raw_data
                        if iscell(options.SinDelayed)
                            temp = options.SinDelayed{ff};
                        else
                            temp = options.SinDelayed(:,:,:,ff);
                        end
                        if options.NSinos ~= options.TotSinos
                            temp = temp(:,:,1:options.NSinos);
                        end
                    else
                        temp = single(full(options.SinDelayed{ff}));
                    end
                    if options.subset_type >= 8
                        temp = reshape(temp, options.nRowsD, options.nColsD, []);
                        if iscell(index)
                            temp = temp(:,:,index{ff});
                        else
                            temp = temp(:,:,index);
                        end
                        % temp = temp(:);
                    else
                        temp = temp(index);
                    end
                    if iscell(options.SinDelayed)
                        options.SinDelayed{ff} = temp;
                    else
                        options.SinDelayed(:,:,:,ff) = temp;
                    end
                end
                clear temp
            else
                if isfield(options, 'randomsTOF') && options.randomsTOF
                    % TOF-resolved additive term, reordered in each TOF bin as the TOF measurements
                    if iscell(options.SinDelayed)
                        options.SinDelayed{1} = reorderTOFAdditive(options.SinDelayed{1}, options, index);
                    else
                        options.SinDelayed = reorderTOFAdditive(options.SinDelayed, options, index);
                    end
                elseif iscell(options.SinDelayed)
                    if options.subset_type >= 8
                        options.SinDelayed{1} = reshape(options.SinDelayed{1}, options.nRowsD, options.nColsD, []);
                        options.SinDelayed{1} = options.SinDelayed{1}(:,:,index);
                        options.SinDelayed{1} = options.SinDelayed{1}(:);
                    else
                        options.SinDelayed{1} = options.SinDelayed{1}(index);
                    end
                else
                    if options.subset_type >= 8
                        options.SinDelayed = reshape(options.SinDelayed, options.nRowsD, options.nColsD, []);
                        options.SinDelayed = options.SinDelayed(:,:,index);
                        options.SinDelayed = options.SinDelayed(:);
                    else
                        options.SinDelayed = options.SinDelayed(index);
                    end
                end
            end
        end
    end
    if options.attenuation_correction && ~options.CT_attenuation
        if numel(options.vaimennus) ~= options.Nx(1) * options.Ny(1) * options.Nz(1) || (options.nRowsD == options.Nx(1) && options.nColsD == options.Ny(1))
            if options.subset_type >= 8
                if iscell(index)
                    options.vaimennus = reorderDynamicProjectionData(options.vaimennus, index, ...
                        options.nRowsD, options.nColsD, 'measurement-based attenuation images');
                elseif partitions > 1
                    dynamicIndex = repmat({index(:)}, partitions, 1);
                    options.vaimennus = reorderDynamicProjectionData(options.vaimennus, dynamicIndex, ...
                        options.nRowsD, options.nColsD, 'measurement-based attenuation images');
                else
                    options.vaimennus = reshape(options.vaimennus, options.nRowsD, options.nColsD, []);
                    options.vaimennus = options.vaimennus(:,:,index);
                    options.vaimennus = options.vaimennus(:);
                end
            else
                options.vaimennus = options.vaimennus(:);
                options.vaimennus = options.vaimennus(index);
            end
        else
            options.CT_attenuation = true;
        end
    end
    if options.SPECT && isfield(options, 'DetectorVector') && options.subset_type >= 8
        if iscell(index)
            projectionCounts = double(options.nProjectionsPerFrame(:));
            detectorOffsets = [0; cumsum(projectionCounts)];
            detectorVector = uint32(options.DetectorVector(:));
            selectedVectors = cell(numel(index), 1);
            hasPerFrameDetectorVector = numel(detectorVector) ~= detectorOffsets(end) ...
                && all(projectionCounts == numel(detectorVector));
            if numel(detectorVector) ~= detectorOffsets(end) && ~hasPerFrameDetectorVector
                error(['Dynamic DetectorVector must contain either one entry per projection across all ' ...
                    'timeframes or one complete frame''s detector mapping when all frames have equal size.']);
            end
            for tt = 1 : numel(index)
                if hasPerFrameDetectorVector
                    % OMEGA_error_check/setMissingValues may provide one shared detector
                    % mapping of length nProjections for every dynamic frame. Dynamic
                    % subset indices are local to each frame, so apply them directly and
                    % repeat the selected mapping for each frame. An offset here would
                    % incorrectly index past the end of that single-frame mapping.
                    selectedVectors{tt} = detectorVector(index{tt});
                else
                    selectedVectors{tt} = detectorVector(detectorOffsets(tt) + index{tt});
                end
            end
            options.DetectorVector = vertcat(selectedVectors{:});
        else
            options.DetectorVector = uint32(options.DetectorVector(index));
        end
    end
    if options.useMaskFP && options.maskFPZ > 1 && options.maskFPZ ~= options.nHeads && options.subset_type >= 8
        if iscell(index)
            options.maskFP = uint8(reorderDynamicProjectionData(options.maskFP, index, ...
                options.nRowsD, options.nColsD, 'forward projection masks'));
        else
            options.maskFP = uint8(options.maskFP(:,:,index));
        end
    elseif options.useMaskFP && options.subset_type == 3
        error('Forward projection mask is not supported with subset type 3!')
    end
end
end

function output = reorderDynamicProjectionData(input, index, nRows, nCols, inputName)
% Apply each timeframe's projection permutation to static or concatenated data.
projectionCounts = cellfun(@numel, index);
staticInput = false;
if iscell(input)
    if numel(input) == numel(index)
        inputFrames = input(:);
    elseif numel(input) == 1
        staticInput = true;
        inputFrames = input(:);
    else
        error('Dynamic %s require one value per timeframe!', inputName)
    end
else
    input = reshape(input, nRows, nCols, []);
    if size(input, 3) == sum(projectionCounts)
        inputFrames = cell(numel(index), 1);
        projectionOffset = 0;
        for kk = 1 : numel(index)
            frameRange = projectionOffset + (1 : projectionCounts(kk));
            inputFrames{kk} = input(:,:,frameRange);
            projectionOffset = projectionOffset + projectionCounts(kk);
        end
    elseif size(input, 3) == projectionCounts(1)
        staticInput = true;
        inputFrames = {input};
    else
        error('Dynamic %s must contain one image per projection!', inputName)
    end
end
if staticInput
    if any(projectionCounts ~= projectionCounts(1))
        error('Static dynamic %s require matching projection counts in every timeframe.', inputName)
    end
    % A static source is shared, but the subset permutation can differ by
    % timeframe (for example, subset type 9 randomizes each frame). Apply
    % every frame's own indices and materialize a frame-concatenated result
    % so the C++ side can use its normal cumulative pituus offsets.
    inputFrames = repmat(inputFrames(1), numel(index), 1);
end
for kk = 1 : numel(inputFrames)
    inputFrames{kk} = reshape(inputFrames{kk}, nRows, nCols, []);
    if size(inputFrames{kk}, 3) ~= projectionCounts(kk)
        error('Each timeframe of dynamic %s must contain one image per projection!', inputName)
    end
    inputFrames{kk} = inputFrames{kk}(:,:,index{kk});
    inputFrames{kk} = inputFrames{kk}(:);
end
output = vertcat(inputFrames{:});
end


function additive = reorderTOFAdditive(additive, options, index)
% Reorders a TOF-resolved additive term (randoms/scatter with the size and order of the TOF measurements, the TOF bin is the slow
% index) to the subset order. Each TOF bin is reordered the same way as the non-TOF additive term and the TOF measurements
additive = additive(:);
if options.subset_type >= 8
    additive = reshape(additive, options.nRowsD, options.nColsD, [], options.TOF_bins);
    additive = additive(:,:,index,:);
else
    additive = reshape(additive, [], options.TOF_bins);
    additive = additive(index,:);
end
additive = additive(:);
end
