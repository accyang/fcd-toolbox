function nbr = fcd_neighbours_(sz, keep, conn)
%FCD_NEIGHBOURS_  Table of the neighbours of every analysed voxel.
%
%   NBR = FCD_NEIGHBOURS_(SZ, KEEP, CONN) returns a numel(KEEP)-by-CONN
%   matrix.  Row i lists the neighbours of voxel KEEP(i) as positions in
%   KEEP; an entry is 0 where the neighbour lies outside the volume or is
%   not an analysed voxel.  CONN is 6 (voxels that share a face), 18 (a
%   face or an edge) or 26 (a face, an edge or a corner).

%   FCD toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

[dx, dy, dz] = ndgrid(-1:1);
d = [dx(:), dy(:), dz(:)];
shared = sum(d ~= 0, 2);                % 1 face, 2 edge, 3 corner
switch conn
    case 6
        d = d(shared == 1, :);
    case 18
        d = d(shared == 1 | shared == 2, :);
    otherwise
        d = d(shared >= 1, :);
end

n = numel(keep);
[x, y, z] = ind2sub(sz, keep(:));
position = zeros(sz);
position(keep) = 1:n;
nbr = zeros(n, size(d, 1));
for j = 1:size(d, 1)
    xx = x + d(j, 1);
    yy = y + d(j, 2);
    zz = z + d(j, 3);
    in = xx >= 1 & xx <= sz(1) & yy >= 1 & yy <= sz(2) & zz >= 1 & zz <= sz(3);
    v = zeros(n, 1);
    v(in) = position(sub2ind(sz, xx(in), yy(in), zz(in)));
    nbr(:, j) = v;
end
end
