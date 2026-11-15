function out = testInterfacePlaneWaveLamb(kinds, opts)
%TESTINTERFACEPLANEWAVELAMB  Plane wave on a planar interface, Lamb engine (LambModel), against the
%   plane-wave energy coefficients; the interface-wave share must stay zero.
%   out = testInterfacePlaneWaveLamb()                          % free surface, solid-fluid, solid-solid
%   out = testInterfacePlaneWaveLamb({'free'}, struct('N', 5e4)) % a subset, with options
%   Media in lambCaseMedia. Figures stay open; opts.SaveFigs / opts.SaveGif (default false)
%   write PNGs and x-z GIFs to opts.OutDir (default ./figs).
if nargin < 1 || isempty(kinds), kinds = {'free', 'solid-fluid', 'solid-solid'}; end
if nargin < 2, opts = struct; end
opts = applyDefaults(opts, struct('SaveFigs', false, 'SaveGif', false, 'OutDir', fullfile(pwd, 'figs')));
pass = false(size(kinds));
for k = 1:numel(kinds)
    c = lambCaseMedia(kinds{k});
    pass(k) = planeWaveCase([c.name '_PlaneWaveLamb'], '[pw-L]', kinds{k}, c.media, 'lamb', c.thetas, opts);
end
out = struct('kind', kinds, 'pass', num2cell(pass));
end
