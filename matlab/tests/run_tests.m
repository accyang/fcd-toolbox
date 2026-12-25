function nfail = run_tests()
%RUN_TESTS  Self-test of the FCD toolbox (MATLAB).
%
%   RUN_TESTS runs every check, prints one line per group and raises an
%   error if any check fails.  NFAIL = RUN_TESTS returns the number of
%   failed groups instead of raising an error.
%
%   The expected values in testdata/reference.json were computed pair by
%   pair and voxel by voxel from the definitions (see that file).

%   FCD toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

here = fileparts(mfilename('fullpath'));
addpath(fileparts(here));
td = fullfile(fileparts(fileparts(here)), 'testdata');

nfail = 0;
ntotal = 0;

% ---- 1. Series with known correlations: a line of voxels -------------------
a = [1 -1 1 -1 1 -1 1 -1];              % a and b are uncorrelated,
b = [1 1 -1 -1 1 1 -1 -1];              % c correlates 0.707 with both
c = a + b;
d = [1 1 1 1 -1 -1 -1 -1];              % uncorrelated with a, b and c
[V, M] = line_volume({a, a, c, b, b, a, a}, d);
ok = isequal(on_line(fcd_local(V, M)), [2 2 6 2 2 1 1]) && ...
     isequal(on_line(fcd_global(V, M)), [4 4 6 2 2 4 4]);
% a higher threshold separates c from a and b
ok = ok && isequal(on_line(fcd_local(V, M, 'Threshold', 0.8)), [1 1 0 1 1 1 1]) && ...
     isequal(on_line(fcd_global(V, M, 'Threshold', 0.8)), [3 3 0 1 1 3 3]);
% a negative correlation is not a connection
[V, M] = line_volume({a, -a, a, -a, a, a, -a}, d);
ok = ok && isequal(on_line(fcd_local(V, M)), [0 0 0 0 1 1 0]) && ...
     isequal(on_line(fcd_global(V, M)), [3 2 3 2 3 3 2]);
% the output has the size of the mask, is zero outside it and is double
L = fcd_local(V, M);
ok = ok && isequal(size(L), size(M)) && all(L(~M) == 0) && isa(L, 'double') && ...
     isequal(fcd_local(single(V), M), L) && isequal(fcd_local(V, double(M) * 3), L);
[nfail, ntotal] = report(nfail, ntotal, ok, 'local and global FCD of a line of voxels with known correlations');

% ---- 2. Neighbours: faces, edges, corners -----------------------------------
V = zeros(3, 3, 3, 8);
for i = 1:27
    V(i + (0:7) * 27) = 50 + 2 * d;
end
P = [1 1 1; 2 2 1; 3 3 2];              % P1-P2 share an edge, P2-P3 a corner
for i = 1:3
    V(P(i, 1), P(i, 2), P(i, 3), :) = 10 * i + 3 * a;
end
M = true(3, 3, 3);
pick = @(X) [X(1, 1, 1) X(2, 2, 1) X(3, 3, 2)];
ok = isequal(pick(fcd_local(V, M, 'Connectivity', 6)), [0 0 0]) && ...
     isequal(pick(fcd_local(V, M, 'Connectivity', 18)), [1 1 0]) && ...
     isequal(pick(fcd_local(V, M, 'Connectivity', 26)), [2 2 2]) && ...
     isequal(pick(fcd_local(V, M)), [2 2 2]) && isequal(pick(fcd_global(V, M)), [2 2 2]);
G = fcd_global(V, M);
ok = ok && G(2, 1, 1) == 23 && max(G(:)) == 23;      % the other 24 voxels share one series
[nfail, ntotal] = report(nfail, ntotal, ok, 'neighbours by face, edge and corner');

% ---- 3. Growth steps, mask, voxels without a valid series -------------------
[V, M] = line_volume({a, a, a, a, a, a, d}, d);
ok = isequal(on_line(fcd_local(V, M)), [5 5 5 5 5 5 0]) && ...
     isequal(on_line(fcd_local(V, M, 'MaxSteps', 1)), [1 2 2 2 2 1 0]) && ...
     isequal(on_line(fcd_local(V, M, 'MaxSteps', 2)), [2 3 4 4 3 2 0]) && ...
     isequal(on_line(fcd_local(V, M, 'MaxSteps', 5)), [5 5 5 5 5 5 0]);
[V, M] = line_volume({a, a, a, a, a, a, a}, d);
M(4, 2, 2) = false;                     % a cluster cannot cross a gap in the mask
ok = ok && isequal(on_line(fcd_local(V, M)), [2 2 2 0 2 2 2]) && ...
     isequal(on_line(fcd_global(V, M)), [5 5 5 0 5 5 5]);
[V, M] = line_volume({a, a, a, a, a, a, a}, d);
V(3, 2, 2, :) = 7;                      % a constant series
V(6, 2, 2, 5) = NaN;                    % a series with a missing value
ok = ok && isequal(on_line(fcd_local(V, M)), [1 1 0 1 1 0 0]) && ...
     isequal(on_line(fcd_global(V, M)), [4 4 0 4 4 0 4]);
V(6, 2, 2, 5) = Inf;
ok = ok && isequal(on_line(fcd_global(V, M)), [4 4 0 4 4 0 4]);
[nfail, ntotal] = report(nfail, ntotal, ok, 'growth steps, gaps in the mask, constant and missing series');

% ---- 4. A simulated volume against the definitions ---------------------------
[V, M] = simulated_volume();
ref = jsondecode(fileread(fullfile(td, 'reference.json')));
idx = find(M);
bad = 0;
nvalues = 0;
for q = 1:numel(ref.cases)
    k = ref.cases(q);
    steps = k.max_steps;
    if isempty(steps) || steps == 0
        steps = Inf;
    end
    if strcmp(k.map, 'local')
        got = fcd_local(V, M, 'Threshold', k.threshold, 'Connectivity', k.connectivity, 'MaxSteps', steps);
        want = brute_local(V, M, k.threshold, k.connectivity, steps);
    else
        got = fcd_global(V, M, 'Threshold', k.threshold);
        want = brute_global(V, M, k.threshold);
    end
    nvalues = nvalues + numel(idx);
    if ~isequal(got, want) || ~isequal(got(idx), k.values(:))
        bad = bad + 1;
        fprintf('   case %d (%s) differs\n', q, k.map);
    end
end
ok = bad == 0 && numel(idx) == ref.voxels && isequal(size(M), ref.size(:)');
[nfail, ntotal] = report(nfail, ntotal, ok, ...
    sprintf('simulated volume: %d maps, %d values, equal to a voxel-by-voxel calculation and to the stored values', numel(ref.cases), nvalues));

% ---- 5. Block size does not change the result --------------------------------
L = fcd_local(V, M);
G = fcd_global(V, M);
ok = isequal(fcd_local(V, M, 'BlockSize', 1), L) && isequal(fcd_local(V, M, 'BlockSize', 37), L) && ...
     isequal(fcd_global(V, M, 'BlockSize', 1), G) && isequal(fcd_global(V, M, 'BlockSize', 37), G) && ...
     all(L(:) <= G(:));
L6 = fcd_local(V, M, 'Connectivity', 6);
L18 = fcd_local(V, M, 'Connectivity', 18);
ok = ok && all(L6(:) <= L18(:)) && all(L18(:) <= L(:)) && any(L6(:) < L(:));
[nfail, ntotal] = report(nfail, ntotal, ok, 'block size, and local FCD never above global FCD');

% ---- 6. NIfTI files whose axes are stored differently ------------------------
if exist('niftiwrite', 'file') == 2
    tmp = tempname;
    mkdir(tmp);
    cleanup = onCleanup(@() rmdir(tmp, 's'));
    A = [3 0 0 -30; 0 3 0 -40; 0 0 3 -20; 0 0 0 1];
    write_nifti(fullfile(tmp, 'bold.nii'), single(V), A);
    write_nifti(fullfile(tmp, 'mask.nii'), uint8(M), A);
    [l1, g1] = fcd_nifti(fullfile(tmp, 'bold.nii'), fullfile(tmp, 'mask.nii'), fullfile(tmp, 'same'));
    ok = isequal(l1, single(L)) && isequal(g1, single(G)) && ...
         isequal(niftiread(fullfile(tmp, 'same_lfcd.nii')), single(L)) && ...
         isequal(niftiread(fullfile(tmp, 'same_gfcd.nii')), single(G));
    % the same mask stored right-to-left, and with two axes exchanged
    Af = A * [-1 0 0 size(M, 1) - 1; 0 1 0 0; 0 0 1 0; 0 0 0 1];
    write_nifti(fullfile(tmp, 'mask_flip.nii'), uint8(flip(M, 1)), Af);
    Ap = A * [0 1 0 0; 1 0 0 0; 0 0 1 0; 0 0 0 1];
    write_nifti(fullfile(tmp, 'mask_perm.nii'), uint8(permute(M, [2 1 3])), Ap);
    l2 = fcd_nifti(fullfile(tmp, 'bold.nii'), fullfile(tmp, 'mask_flip.nii'), fullfile(tmp, 'flip'));
    l3 = fcd_nifti(fullfile(tmp, 'bold.nii'), fullfile(tmp, 'mask_perm.nii'), fullfile(tmp, 'perm'));
    ok = ok && isequal(l2, single(L)) && isequal(l3, single(L));
    info = niftiinfo(fullfile(tmp, 'flip_lfcd.nii'));
    ok = ok && isequal(info.ImageSize, size(M)) && strcmp(info.Datatype, 'single') && ...
         max(max(abs(info.Transform.T.' - A))) < 1e-4;
    % normalised maps have a mean of 1 over the mask
    [l4, g4] = fcd_nifti(fullfile(tmp, 'bold.nii'), fullfile(tmp, 'mask.nii'), fullfile(tmp, 'norm'), 'Normalize', true);
    ok = ok && abs(mean(l4(M)) - 1) < 1e-5 && abs(mean(g4(M)) - 1) < 1e-5;
    % a mask with another voxel size is refused
    write_nifti(fullfile(tmp, 'mask_2mm.nii'), uint8(M), diag([2 2 2 1]));
    ok = ok && raises(@() fcd_nifti(fullfile(tmp, 'bold.nii'), fullfile(tmp, 'mask_2mm.nii'), fullfile(tmp, 'x')), 'fcd:');
    label = 'fcd_nifti: maps written, mask stored in another orientation, normalised maps';
else
    ok = true;
    label = 'fcd_nifti: skipped (niftiwrite of the Image Processing Toolbox is not available)';
end
[nfail, ntotal] = report(nfail, ntotal, ok, label);

% ---- 7. Input checking ---------------------------------------------------------
bad_calls = { ...
    @() fcd_local(V(:, :, :, 1), M), ...
    @() fcd_local(V, M(1:end - 1, :, :)), ...
    @() fcd_local(V(:, :, :, 1:2), M), ...
    @() fcd_local(V, false(size(M))), ...
    @() fcd_local('abc', M), ...
    @() fcd_global(V, {M}), ...
    @() fcd_global(V + 1i, M), ...
    @() fcd_local(V, M, 'Threshold', 1), ...
    @() fcd_local(V, M, 'Threshold', [0.5 0.6]), ...
    @() fcd_local(V, M, 'Connectivity', 7), ...
    @() fcd_local(V, M, 'MaxSteps', 0), ...
    @() fcd_local(V, M, 'MaxSteps', 2.5), ...
    @() fcd_local(V, M, 'Treshold', 0.6), ...
    @() fcd_local(V, M, 'Threshold'), ...
    @() fcd_global(V, M, 'Connectivity', 6), ...
    @() fcd_global(V, M, 'BlockSize', 0)};
nerr = 0;
for i = 1:numel(bad_calls)
    nerr = nerr + raises(bad_calls{i}, 'fcd:');
end
[nfail, ntotal] = report(nfail, ntotal, nerr == numel(bad_calls), ...
    sprintf('invalid input is rejected (%d of %d calls)', nerr, numel(bad_calls)));

fprintf('%d of %d groups passed.\n', ntotal - nfail, ntotal);
if nargout == 0
    if nfail > 0
        error('fcd:tests', '%d test group(s) failed.', nfail);
    end
    clear nfail
end
end

% -------------------------------------------------------------------------
function [nfail, ntotal] = report(nfail, ntotal, ok, label)
ntotal = ntotal + 1;
if ok
    fprintf('  ok    %s\n', label);
else
    nfail = nfail + 1;
    fprintf('  FAIL  %s\n', label);
end
end

function yes = raises(f, prefix)
yes = false;
try
    f();
catch err
    yes = strncmp(err.identifier, prefix, numel(prefix));
end
end

function [V, M] = line_volume(series, other)
% A 7-by-3-by-3 volume.  The seven voxels of the middle line carry the given
% series, each with its own level and size; all other voxels carry OTHER and
% are outside the mask.
nt = numel(other);
V = zeros(7, 3, 3, nt);
for i = 1:63
    V(i + (0:nt - 1) * 63) = 20 + other;
end
M = false(7, 3, 3);
for x = 1:7
    V(x, 2, 2, :) = 100 * x + (1 + x) * series{x};
    M(x, 2, 2) = true;
end
end

function v = on_line(X)
v = reshape(X(:, 2, 2), 1, []);
end

function [V, M] = simulated_volume()
% A simulated 10-by-11-by-9 volume with 60 time points, built from whole
% numbers so that MATLAB and Python start from identical values: three
% sources that fade with distance, plus noise.
sz = [10 11 9];
nt = 60;
nvox = prod(sz);
u = lcg(3 * nt + nvox * nt) - 0.5;
s = reshape(u(1:3 * nt), nt, 3);
e = reshape(u(3 * nt + 1:end), [sz nt]);
[x, y, z] = ndgrid(1:sz(1), 1:sz(2), 1:sz(3));
centre = [3 3 3; 7 8 6; 5 6 2];
V = 0.35 * e;
for k = 1:3
    w = 1 ./ (1 + ((x - centre(k, 1)) .^ 2 + (y - centre(k, 2)) .^ 2 + (z - centre(k, 3)) .^ 2) / 4);
    for t = 1:nt
        V(:, :, :, t) = V(:, :, :, t) + w * s(t, k);
    end
end
V = floor(1000 * V + 0.5);
M = (2 * x - 11) .^ 2 * 6400 + (2 * y - 12) .^ 2 * 5184 + (2 * z - 10) .^ 2 * 8100 <= 518400;
M(5, 6, :) = false;                     % a hole through the middle
V(4, 4, 4, :) = 7;                      % a constant series inside the mask
V(6, 7, 5, 10) = NaN;                   % a series with a missing value
end

function u = lcg(n)
% Reproducible uniform numbers in (0, 1): the same sequence in MATLAB and Python.
u = zeros(n, 1);
state = 12345;
for i = 1:n
    state = mod(16807 * state, 2147483647);
    u(i) = state / 2147483647;
end
end

function G = brute_global(V, M, thr)
% Global FCD from the full correlation matrix of MATLAB's corrcoef.
sz = size(M);
X = reshape(V, [], size(V, 4)).';
valid = M(:).' & all(isfinite(X), 1) & (max(X, [], 1) > min(X, [], 1));
R = corrcoef(X(:, valid));
G = zeros(sz);
G(valid) = sum(R > thr, 2) - 1;          % without the voxel itself
end

function L = brute_local(V, M, thr, conn, maxsteps)
% Local FCD grown one voxel at a time, straight from the definition.
sz = size(M);
X = reshape(V, [], size(V, 4)).';
valid = reshape(M(:).' & all(isfinite(X), 1) & (max(X, [], 1) > min(X, [], 1)), sz);
R = corrcoef(X(:, valid(:)));            % every pair of voxels
row = zeros(sz);
row(valid) = 1:nnz(valid);
L = zeros(sz);
for seed = find(valid).'
    member = false(sz);
    member(seed) = true;
    frontier = seed;
    step = 0;
    while ~isempty(frontier) && step < maxsteps
        step = step + 1;
        added = [];
        for f = frontier
            [fx, fy, fz] = ind2sub(sz, f);
            for dx = -1:1
                for dy = -1:1
                    for dz = -1:1
                        shared = (dx ~= 0) + (dy ~= 0) + (dz ~= 0);
                        if shared == 0 || (conn == 6 && shared > 1) || (conn == 18 && shared > 2)
                            continue
                        end
                        p = [fx + dx, fy + dy, fz + dz];
                        if any(p < 1) || any(p > sz) || ~valid(p(1), p(2), p(3)) || member(p(1), p(2), p(3))
                            continue
                        end
                        q = sub2ind(sz, p(1), p(2), p(3));
                        if R(row(seed), row(q)) > thr
                            member(q) = true;
                            added(end + 1) = q; %#ok<AGROW>
                        end
                    end
                end
            end
        end
        frontier = added;
    end
    L(seed) = nnz(member) - 1;
end
end

function write_nifti(name, X, A)
% Write a NIfTI file whose header carries the matrix A (voxel index to mm).
niftiwrite(X, name);
info = niftiinfo(name);
info.TransformName = 'Sform';
info.Transform = affine3d(A.');
info.PixelDimensions(1:3) = sqrt(sum(A(1:3, 1:3) .^ 2, 1));
info.SpaceUnits = 'Millimeter';
niftiwrite(X, name, info);
end
