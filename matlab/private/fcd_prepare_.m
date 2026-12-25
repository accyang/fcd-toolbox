function [Z, keep, sz] = fcd_prepare_(data, mask)
%FCD_PREPARE_  Check the input and return normalised time series.
%
%   [Z, KEEP, SZ] = FCD_PREPARE_(DATA, MASK) returns
%     Z     volumes-by-voxels matrix of the time series of the voxels that
%           are analysed, each with zero mean and unit length, so that the
%           correlation of two voxels is the product Z(:, i)' * Z(:, j);
%     KEEP  linear indices of those voxels in the volume;
%     SZ    size of the volume (three numbers).
%
%   A voxel is analysed if it is inside the mask and its series is finite
%   and not constant.

%   FCD toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

if ~(isnumeric(data) || islogical(data)) || ~isreal(data) || ndims(data) ~= 4
    error('fcd:input', 'DATA must be a real 4-D array: x, y, z and time.');
end
if ~(isnumeric(mask) || islogical(mask)) || ~isreal(mask) || ndims(mask) > 3
    error('fcd:input', 'MASK must be a real 3-D array.');
end
sz = [size(mask, 1), size(mask, 2), size(mask, 3)];
if ~isequal(sz, [size(data, 1), size(data, 2), size(data, 3)])
    error('fcd:input', 'MASK must have the size of one volume of DATA.');
end
nt = size(data, 4);
if nt < 3
    error('fcd:input', 'DATA must have at least 3 volumes.');
end
if isnumeric(mask) && any(isnan(mask(:)))
    error('fcd:input', 'MASK must not contain NaN.');
end
keep = find(mask ~= 0);
if isempty(keep)
    error('fcd:input', 'MASK is empty.');
end

X = reshape(data, [], nt);
X = double(X(keep, :)).';                       % volumes-by-voxels
ok = all(isfinite(X), 1) & (max(X, [], 1) > min(X, [], 1));
X = X(:, ok);
keep = keep(ok);
X = X - mean(X, 1);
Z = X ./ sqrt(sum(X .^ 2, 1));
end
