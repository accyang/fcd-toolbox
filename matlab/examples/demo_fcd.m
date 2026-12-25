%DEMO_FCD  Local and global FCD of a simulated volume.
%
%   The script simulates a 20 x 20 x 12 volume of noise that holds two
%   "networks".  Network A has two parts that lie far apart and share one
%   signal; network B is a single small region with a signal of its own.
%
%   Local FCD counts the connected voxels that can be reached from a voxel
%   through neighbours, so a voxel of network A sees only its own part.
%   Global FCD counts connected voxels anywhere, so it sees both parts.
%   For network B the two are equal.  The difference between global and
%   local FCD is the long-range FCD.
%
%   Run it from any folder: it adds the toolbox to the path itself.

%   FCD toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

addpath(fileparts(fileparts(mfilename('fullpath'))));

rng(1);
sz = [20 20 12];
nt = 150;
[x, y, z] = ndgrid(1:sz(1), 1:sz(2), 1:sz(3));
partA1 = (x - 6) .^ 2 + (y - 6) .^ 2 + (z - 6) .^ 2 <= 9;
partA2 = (x - 15) .^ 2 + (y - 15) .^ 2 + (z - 6) .^ 2 <= 9;
regionB = (x - 15) .^ 2 + (y - 6) .^ 2 + (z - 6) .^ 2 <= 4;

signalA = randn(nt, 1);
signalB = randn(nt, 1);
V = randn([sz nt]);                     % noise in every voxel
for t = 1:nt
    volume = V(:, :, :, t);
    volume(partA1 | partA2) = volume(partA1 | partA2) + 2.5 * signalA(t);
    volume(regionB) = volume(regionB) + 2.5 * signalB(t);
    V(:, :, :, t) = volume;
end
mask = true(sz);

l = fcd_local(V, mask);
g = fcd_global(V, mask);

fprintf('Voxels: network A, part 1: %d; part 2: %d; network B: %d\n\n', nnz(partA1), nnz(partA2), nnz(regionB));
fprintf('%-28s %10s %11s %11s\n', 'voxel', 'local FCD', 'global FCD', 'long-range');
where = {'centre of A, part 1', [6 6 6]; 'centre of A, part 2', [15 15 6]; ...
         'centre of B', [15 6 6]; 'outside the networks', [10 10 3]};
for i = 1:size(where, 1)
    p = where{i, 2};
    fprintf('%-28s %10d %11d %11d\n', where{i, 1}, l(p(1), p(2), p(3)), g(p(1), p(2), p(3)), ...
        g(p(1), p(2), p(3)) - l(p(1), p(2), p(3)));
end
