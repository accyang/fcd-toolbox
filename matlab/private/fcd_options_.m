function opt = fcd_options_(args, names, defaults)
%FCD_OPTIONS_  Parse name-value options.
%
%   OPT = FCD_OPTIONS_(ARGS, NAMES, DEFAULTS) returns a structure with one
%   field per entry of NAMES (lower case), filled from the name-value pairs
%   in ARGS or, failing that, from DEFAULTS.  Names are matched without
%   regard to case.  An unknown name is an error.

%   FCD toolbox 1.0.0 (2026-12-25).  Licence: see the LICENSE file.

opt = cell2struct(defaults(:), names(:), 1);
if mod(numel(args), 2) ~= 0
    error('fcd:input', 'Options must be given as name-value pairs.');
end
for i = 1:2:numel(args)
    name = args{i};
    if ~(ischar(name) || (isstring(name) && isscalar(name)))
        error('fcd:input', 'Option names must be text.');
    end
    key = lower(char(name));
    if ~any(strcmp(key, names))
        error('fcd:input', 'Unknown option "%s". The options are: %s.', ...
            char(name), strjoin(names, ', '));
    end
    opt.(key) = args{i + 1};
end

% checks shared by the functions
if isfield(opt, 'threshold')
    t = opt.threshold;
    if ~isnumeric(t) || ~isreal(t) || ~isscalar(t) || ~(t >= -1 && t < 1)
        error('fcd:input', 'Threshold must be a number from -1 to less than 1.');
    end
    opt.threshold = double(t);
end
if isfield(opt, 'connectivity')
    c = opt.connectivity;
    if ~isnumeric(c) || ~isscalar(c) || ~any(c == [6 18 26])
        error('fcd:input', 'Connectivity must be 6, 18 or 26.');
    end
    opt.connectivity = double(c);
end
if isfield(opt, 'maxsteps')
    s = opt.maxsteps;
    if ~isnumeric(s) || ~isscalar(s) || ~(s >= 1) || (isfinite(s) && s ~= fix(s))
        error('fcd:input', 'MaxSteps must be a positive whole number or Inf.');
    end
    opt.maxsteps = double(s);
end
if isfield(opt, 'blocksize') && ~isempty(opt.blocksize)
    b = opt.blocksize;
    if ~isnumeric(b) || ~isscalar(b) || ~(b >= 1) || ~isfinite(b) || b ~= fix(b)
        error('fcd:input', 'BlockSize must be a positive whole number.');
    end
    opt.blocksize = double(b);
end
end
