function g = fcd_global(data, mask, varargin)
%FCD_GLOBAL  Global functional connectivity density (gFCD) of every voxel.
%
%   G = FCD_GLOBAL(DATA, MASK) returns, for every voxel inside the mask,
%   the number of other voxels inside the mask whose time series
%   correlates with it above 0.6 (Pearson correlation).
%
%   DATA is a 4-D array of preprocessed fMRI data: x, y, z and time.
%   MASK is a 3-D array of the size of one volume; voxels that are not
%   zero are analysed.  G is a 3-D array of that size, zero outside the
%   mask.
%
%   A voxel whose series contains NaN or Inf, or is constant, is left out:
%   its value is 0 and it is not counted for any other voxel.
%
%   G = FCD_GLOBAL(DATA, MASK, 'Name', value) changes the settings:
%     'Threshold'   correlations greater than this count as connections
%                   (default 0.6)
%     'BlockSize'   number of voxels correlated with all others at a time;
%                   it affects memory and speed, not the result (default:
%                   chosen to use about 250 MB)
%
%   The time needed grows with the square of the number of voxels.
%
%   Example
%     V = niftiread('sub01_rest.nii');
%     M = niftiread('grey_mask.nii') > 0;
%     g = fcd_global(V, M);
%
%   See also FCD_LOCAL, FCD_NIFTI.

%   FCD toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

opt = fcd_options_(varargin, {'threshold', 'blocksize'}, {0.6, []});
[Z, keep, sz] = fcd_prepare_(data, mask);
n = size(Z, 2);
block = opt.blocksize;
if isempty(block)
    block = max(1, floor(2 ^ 28 / (8 * max(n, 1))));
end

k = zeros(n, 1);
Zt = Z.';
for first = 1:block:n
    cols = first:min(first + block - 1, n);
    R = Zt * Z(:, cols);                                % correlations with every voxel
    R(sub2ind(size(R), cols, 1:numel(cols))) = -Inf;    % not with itself
    k(cols) = sum(R > opt.threshold, 1).';
end

g = zeros(sz);
g(keep) = k;
end
