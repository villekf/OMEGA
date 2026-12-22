function [promptLimits, delayedLimits] = listmodeFrameLimits(nimi, alku, partitions, nWords, prompts, delayeds, m)
%% Time step limits of Siemens Biograph 64-bit list-mode data
% Finds the number of events before the end of each time step. The time steps
% are obtained from the time tags of the list-mode file.
%
% INPUT:
%   nimi = Full path of the list-mode file
%   alku = Start time of the first time step (s)
%   partitions = Length (s) of each time step (Nt x 1)
%   nWords = Number of 64-bit words in the file
%   prompts = The prompt output of the list-mode MEX-file, before the zeros
%   are removed. It has m elements for each word of the file and zeros where
%   the word is not such an event.
%   delayeds = Same as prompts, but for delayed coincidences. Can be empty.
%   m = Number of elements per word
%
% OUTPUT:
%   promptLimits = Cumulative number of prompts at the time step limits
%   (Nt + 1 x 1), time step k consists of the events
%   promptLimits(k) + 1 : promptLimits(k + 1)
%   delayedLimits = Same as above, but for delayed coincidences. Empty if
%   delayeds is empty.
%
% See also load_data_Vision, load_data_mCT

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

frameLimits = frameWordLimits(nimi, alku, partitions, nWords);
promptLimits = eventLimits(prompts, frameLimits, m);
if isempty(delayeds)
    delayedLimits = [];
else
    delayedLimits = eventLimits(delayeds, frameLimits, m);
end

function frameLimits = frameWordLimits(nimi, alku, partitions, nWords)
% Finds the limits of the time steps as 64-bit word numbers of the list-mode
% file. Time step k consists of the words frameLimits(k) + 1 : frameLimits(k + 1).
% The limit of a time step is the first time tag at or after its end time
Nt = numel(partitions);
edges = alku + cumsum(double(partitions(:)));
frameLimits = zeros(Nt + 1, 1);
fid = fopen(nimi, 'r', 'l');
if fid == -1
    error(['Unable to open file ' nimi])
end
closeFile = onCleanup(@() fclose(fid));
nRead = 0;
prevTag = 0;
k = 1;
while k <= Nt
    data = fread(fid, [2, 2^22], '*uint32');
    if isempty(data)
        break
    end
    a = data(1,:);
    b = data(2,:);
    clear data
    % The data ends at the first invalid word
    invalid = find(a >= 2^31 | b < 2^31, 1);
    if ~isempty(invalid)
        a = a(1 : invalid - 1);
        b = b(1 : invalid - 1);
    end
    tags = find(bitget(a, 31) == 1 & bitand(b, uint32(57344)) == 32768);
    % Time of each time tag in seconds
    t = (double(bitand(b(tags), uint32(8191))) * 65536 + double(bitand(a(tags), uint32(65535)))) / 1000;
    tags = tags + nRead;
    while k <= Nt
        ind = find(t >= edges(k) & tags > prevTag, 1);
        if isempty(ind)
            break
        end
        prevTag = tags(ind);
        frameLimits(k + 1) = prevTag;
        k = k + 1;
    end
    nRead = nRead + numel(a);
    if ~isempty(invalid)
        break
    end
end
% Time steps ending after the data extend to the last word. The limits are
% applied to the element numbers of the MEX outputs: list2sinogram stores the
% event of word w (1-based) in element w + 1 and visionToSinogram in element
% w. Cutting at the element number of the time tag is right for both, since
% neither has an event there. The element of the last valid word can thus be
% one past the number of valid words.
frameLimits(k + 1 : end) = nWords;
frameLimits = min(frameLimits, nWords);

function limits = eventLimits(data, frameLimits, m)
% Cumulative number of events at the time step limits, data has m elements
% for each word of the file and zeros where there is no event
Nt = numel(frameLimits) - 1;
limits = zeros(Nt + 1, 1);
for k = 1 : Nt
    limits(k + 1) = limits(k) + nnz(data(m * frameLimits(k) + 1 : m * frameLimits(k + 1))) / m;
end
