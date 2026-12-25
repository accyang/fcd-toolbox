function l = fcd_local(data, mask, varargin)
%FCD_LOCAL  Local functional connectivity density (lFCD) of every voxel.
%
%   L = FCD_LOCAL(DATA, MASK) returns, for every voxel inside the mask, the
%   size of its local cluster of functionally connected voxels, after
%   Tomasi and Volkow (2010).  The cluster of a voxel x0 is grown from x0:
%
%     1. A neighbour of x0 joins the cluster if its time series correlates
%        with that of x0 above 0.6 (Pearson correlation).
%     2. A neighbour of any voxel in the cluster joins it on the same
%        condition: its correlation with x0 is above 0.6.
%     3. Step 2 is repeated until no voxel can be added.
%
%   L is the number of voxels in the cluster, not counting x0 itself.
%
%   DATA is a 4-D array of preprocessed fMRI data: x, y, z and time.
%   MASK is a 3-D array of the size of one volume; voxels that are not
%   zero are analysed, and a cluster cannot leave the mask.  L is a 3-D
%   array of that size, zero outside the mask.
%
%   A voxel whose series contains NaN or Inf, or is constant, is left out:
%   its value is 0 and it joins no cluster.
%
%   L = FCD_LOCAL(DATA, MASK, 'Name', value) changes the settings:
%     'Threshold'     correlations greater than this count as connections
%                     (default 0.6)
%     'Connectivity'  which voxels are neighbours: 26, those that share a
%                     face, an edge or a corner (default); 18, a face or
%                     an edge; 6, a face only
%     'MaxSteps'      largest number of growth steps, that is, the longest
%                     path from x0 to a voxel of its cluster (default Inf)
%     'BlockSize'     number of voxels whose clusters are grown at a time;
%                     it affects memory and speed, not the result
%                     (default: chosen to use about 250 MB)
%
%   Example
%     V = niftiread('sub01_rest.nii');
%     M = niftiread('grey_mask.nii') > 0;
%     l = fcd_local(V, M);
%
%   See also FCD_GLOBAL, FCD_NIFTI.

%   FCD toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

opt = fcd_options_(varargin, {'threshold', 'connectivity', 'maxsteps', 'blocksize'}, ...
    {0.6, 26, Inf, []});
[Z, keep, sz] = fcd_prepare_(data, mask);
n = size(Z, 2);
nbr = fcd_neighbours_(sz, keep, opt.connectivity);
nk = size(nbr, 2);
block = opt.blocksize;
if isempty(block)
    block = max(1, floor(2 ^ 28 / max(n, 1)));
end

k = zeros(n, 1);
for first = 1:block:n
    seeds = (first:min(first + block - 1, n)).';
    nb = numel(seeds);

    % TESTED(s, v) is true once voxel v has been compared with seed s.
    tested = false(nb, n);
    tested(sub2ind([nb n], (1:nb).', seeds)) = true;

    % The frontier holds the pairs (seed, voxel) added in the last step.
    fs = (1:nb).';
    fv = seeds;
    count = zeros(nb, 1);
    step = 0;
    while ~isempty(fs) && step < opt.maxsteps
        step = step + 1;

        % candidates: neighbours of the frontier, each pair once, not yet tested
        cs = repmat(fs, 1, nk);
        cv = nbr(fv, :);
        in = cv > 0;
        pair = unique(cs(in) + (cv(in) - 1) * nb);
        pair = pair(~tested(pair));
        if isempty(pair)
            break
        end
        tested(pair) = true;
        [cs, cv] = ind2sub([nb n], pair(:));

        % a candidate joins the cluster if it correlates with the seed
        accept = local_corr(Z, seeds(cs), cv) > opt.threshold;
        fs = cs(accept);
        fv = cv(accept);
        if ~isempty(fs)
            count = count + accumarray(fs, 1, [nb 1]);
        end
    end
    k(seeds) = count;
end

l = zeros(sz);
l(keep) = k;
end

% -------------------------------------------------------------------------
function r = local_corr(Z, a, b)
% Correlation of the voxel pairs (a(i), b(i)), computed in pieces.
np = numel(a);
r = zeros(np, 1);
piece = max(1, floor(2 ^ 23 / size(Z, 1)));
for first = 1:piece:np
    p = first:min(first + piece - 1, np);
    r(p) = sum(Z(:, a(p)) .* Z(:, b(p)), 1).';
end
end
