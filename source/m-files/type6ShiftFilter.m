function psf = type6ShiftFilter(filterBank, shift, depthCount)
% Shift the filter bank along depth using linear interpolation and zero padding.
positions = (1:depthCount) - double(shift);
lower = floor(positions);
fraction = positions - lower;
psf = zeros(size(filterBank, 1), size(filterBank, 2), depthCount, 'like', filterBank);
for offset = 0:1
    indices = lower + offset;
    valid = indices >= 1 & indices <= size(filterBank, 3);
    weight = 1 - abs(offset - fraction(valid));
    psf(:, :, valid) = psf(:, :, valid) + ...
        filterBank(:, :, indices(valid)) .* reshape(cast(weight, 'like', filterBank), 1, 1, []);
end
psf = permute(psf, [3 2 1]);
end
