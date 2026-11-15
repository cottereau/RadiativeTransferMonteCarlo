function out = testInterfacePointSourceStranded(kinds, opts)
%TESTINTERFACEPOINTSOURCESTRANDED  Vertical point force near a planar interface, interface wave removed
%   at emission (body waves only, Zoeppritz-like transport): the body channels show the deficit
%   and the stranded energy equals the interface-wave power.
%   out = testInterfacePointSourceStranded()                          % free surface, solid-fluid, solid-solid
%   out = testInterfacePointSourceStranded({'free'}, struct('N', 5e4)) % a subset, with options
%   Media in lambCaseMedia. Figures stay open; opts.SaveFigs / opts.SaveGif (default false)
%   write PNGs and x-z GIFs to opts.OutDir (default ./figs).
if nargin < 1 || isempty(kinds), kinds = {'free', 'solid-fluid', 'solid-solid'}; end
if nargin < 2, opts = struct; end
opts = applyDefaults(opts, struct('SaveFigs', false, 'SaveGif', false, 'OutDir', fullfile(pwd, 'figs')));
pass = false(size(kinds));
for k = 1:numel(kinds)
    c = lambCaseMedia(kinds{k});
    pass(k) = pointSourceCase([c.name '_PointSourceStranded'], '[ps-S]', kinds{k}, c.media, c.depths, true, opts);
end
out = struct('kind', kinds, 'pass', num2cell(pass));
end
