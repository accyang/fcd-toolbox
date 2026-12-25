function [l, g] = fcd_nifti(boldfile, maskfile, outprefix, varargin)
%FCD_NIFTI  Local and global FCD maps of a 4-D NIfTI file.
%
%   FCD_NIFTI(BOLDFILE, MASKFILE, OUTPREFIX) computes the local and the
%   global functional connectivity density of every voxel inside the mask
%   and writes two images on the grid of BOLDFILE:
%
%       OUTPREFIX_lfcd.nii     local FCD   (FCD_LOCAL)
%       OUTPREFIX_gfcd.nii     global FCD  (FCD_GLOBAL)
%
%   BOLDFILE is a preprocessed 4-D resting-state image (x, y, z, time) and
%   MASKFILE a 3-D image of the same brain space; voxels greater than zero
%   are analysed.  The images are written in single precision, with zero
%   outside the mask.
%
%   The two files must describe the same voxel grid, but they may store
%   its axes in a different order or direction (for example left-to-right
%   against right-to-left): the mask is matched to the data through the
%   orientation in the two headers.  If the grids differ in any other way,
%   resample the mask first.
%
%   FCD_NIFTI(..., 'Name', value) passes 'Threshold', 'Connectivity' and
%   'MaxSteps' on to FCD_LOCAL and 'Threshold' to FCD_GLOBAL.  In
%   addition:
%     'Normalize'   true or false (default).  With true, each map is
%                   divided by its mean over the mask before it is
%                   written, as in the laboratory's studies.
%
%   [L, G] = FCD_NIFTI(...) also returns the two maps as 3-D arrays, as
%   they were written.
%
%   Long-range FCD is the difference of the two maps, G - L, taken before
%   any normalisation.
%
%   Requires the Image Processing Toolbox (niftiread, niftiinfo,
%   niftiwrite).  FCD_LOCAL and FCD_GLOBAL themselves need no toolbox.
%
%   Example
%     addpath('path/to/fcd-toolbox/matlab');
%     fcd_nifti('sub01_rest.nii', 'grey_mask.nii', 'sub01');
%
%   See also FCD_LOCAL, FCD_GLOBAL.

%   FCD toolbox 1.0.0 (2026-12-25)
%   Laboratory of Precision Psychiatry, https://precisionpsychiatry.org/
%   Licence: see the LICENSE file.  How to cite: see README.md.

opt = fcd_options_(varargin, {'threshold', 'connectivity', 'maxsteps', 'normalize'}, ...
    {0.6, 26, Inf, false});
if ~isscalar(opt.normalize) || ~(islogical(opt.normalize) || ...
        (isnumeric(opt.normalize) && any(opt.normalize == [0 1])))
    error('fcd:input', 'Normalize must be true or false.');
end
for name = {boldfile, maskfile, outprefix}
    if ~(ischar(name{1}) || (isstring(name{1}) && isscalar(name{1})))
        error('fcd:input', 'BOLDFILE, MASKFILE and OUTPREFIX must be text.');
    end
end
outprefix = char(outprefix);

boldinfo = niftiinfo(boldfile);
V = niftiread(boldinfo);
maskinfo = niftiinfo(maskfile);
mask = niftiread(maskinfo) > 0;
if ndims(V) ~= 4 || ndims(mask) > 3
    error('fcd:input', 'BOLDFILE must be a 4-D image and MASKFILE a 3-D image.');
end
% The two files may store their axes in a different order or direction.
mask = fcd_maskongrid_(mask, maskinfo.Transform.T.', ...
    [size(V, 1) size(V, 2) size(V, 3)], boldinfo.Transform.T.');
if ~any(mask(:))
    error('fcd:input', 'No voxel of MASKFILE lies inside BOLDFILE.');
end

l = fcd_local(V, mask, 'Threshold', opt.threshold, 'Connectivity', opt.connectivity, ...
    'MaxSteps', opt.maxsteps);
g = fcd_global(V, mask, 'Threshold', opt.threshold);
if opt.normalize
    l = l / mean(l(mask));
    g = g / mean(g(mask));
end
l = single(l);
g = single(g);

% Write the maps on the grid of the data.
outinfo = boldinfo;
outinfo.ImageSize = size(mask);
outinfo.PixelDimensions = boldinfo.PixelDimensions(1:3);
outinfo.Datatype = 'single';
outinfo.BitsPerPixel = 32;
outinfo.MultiplicativeScaling = 1;
outinfo.AdditiveOffset = 0;
outinfo.Description = sprintf('lFCD r>%.2f conn %d, FCD toolbox %s', ...
    opt.threshold, opt.connectivity, fcd_version_());
niftiwrite(l, [outprefix '_lfcd.nii'], outinfo);
outinfo.Description = sprintf('gFCD r>%.2f, FCD toolbox %s', opt.threshold, fcd_version_());
niftiwrite(g, [outprefix '_gfcd.nii'], outinfo);

if nargout == 0
    clear l g
end
end
