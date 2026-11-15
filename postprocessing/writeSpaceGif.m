function writeSpaceGif(file, frames, t, xEdges, zEdges, lambdaIW, figTitle, res, zInterface, gopts)
%WRITESPACEGIF  Animated GIF of the energy density on the (x, z) plane, one frame per time step
%   (y integrated out) -- the movie counterpart of plotDensitySurfSpaceSnapshot.
%
%   writeSpaceGif(file, frames, t, xEdges, zEdges, lambdaIW, figTitle, res, zInterface, gopts)
%
%   frames     cell of density structs, one per time step (energyDensity on (x, z); see
%              spaceFrames)
%   t          time of each frame (s), shown in the title
%   lambdaIW   optional (default 1): z is shown as z/lambdaIW, as in plotDensitySurfSpaceSnapshot
%   res        optional (default 72): rendering resolution in dpi (GIF pixel size scales with it)
%   zInterface optional (default 0): depth (m) of the interface, drawn as a white line
%   gopts      optional: .panels (1: total density; 4: total, P, S (SV + SH) and interface
%              (interface-wave + leaky channels), each with its own colour scale),
%              .clip (1: colour scale up to the max; 0.999: that quantile of all frames),
%              .reverseZ (false; true: depth down)
%
%   The colour scales are fixed over the whole movie so the propagation is readable. Body
%   channels are told apart by name (P*, S*); an engine without interface waves leaves that
%   panel at zero.
if nargin < 6 || isempty(lambdaIW), lambdaIW = 1; end
if nargin < 8 || isempty(res), res = 72; end
if nargin < 9 || isempty(zInterface), zInterface = 0; end
if nargin < 10, gopts = struct; end
if ~isfield(gopts, 'panels'), gopts.panels = 1; end
if ~isfield(gopts, 'clip'), gopts.clip = 1; end
if ~isfield(gopts, 'reverseZ'), gopts.reverseZ = false; end
xc = (xEdges(1:end-1) + xEdges(2:end))/2;
zc = (zEdges(1:end-1) + zEdges(2:end))/2 / lambdaIW;

D = cellfun(@(d) splitDensity(d, lambdaIW), frames, 'UniformOutput', false);
if gopts.panels == 4
    names = {'total', 'P', 'S (SV+SH)', 'interface'};  fld = {'tot', 'P', 'S', 'IW'};
    pos = [100 100 1100 900];
else
    names = {''};  fld = {'tot'};  pos = [100 100 720 600];
end
cmax = zeros(1, numel(fld));
for k = 1:numel(fld)
    v = sort(cell2mat(cellfun(@(d) d.(fld{k})(:), D, 'UniformOutput', false)));
    cmax(k) = v(max(1, ceil(gopts.clip*numel(v))));      % clip-quantile (1: the max)
    if ~(cmax(k) > 0), cmax(k) = 1; end
end

yl = 'z (m)';
if lambdaIW ~= 1, yl = 'z / \lambda_{IW}'; end
outDir = fileparts(file);
if ~isempty(outDir) && ~isfolder(outDir), mkdir(outDir); end

fig = figure('Color', 'w', 'Visible', 'off', 'Position', pos);
cleanup = onCleanup(@() close(fig));
for i = 1:numel(frames)
    clf(fig);
    tl = tiledlayout(fig, sqrt(numel(fld)), sqrt(numel(fld)), 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s,  t = %.4g s', figTitle, t(i)), 'Interpreter', 'none');
    for k = 1:numel(fld)
        ax = nexttile(tl);
        surf(ax, xc, zc, D{i}.(fld{k}).', 'EdgeColor', 'none');
        view(ax, 2); shading(ax, 'interp'); axis(ax, 'tight'); caxis(ax, [0 cmax(k)]); colorbar(ax);
        hold(ax, 'on'); plot3(ax, xEdges([1 end]), [1 1]*zInterface/lambdaIW, [1 1]*10*cmax(k), 'w-', 'LineWidth', 1.5); hold(ax, 'off');
        if gopts.reverseZ, set(ax, 'YDir', 'reverse'); end
        xlabel(ax, 'x (m)'); ylabel(ax, yl); title(ax, names{k});
    end
    img = print(fig, '-RGBImage', sprintf('-r%d', res));
    [ind, map] = rgb2ind(img, 256, 'nodither');
    if i == 1
        imwrite(ind, map, file, 'gif', 'LoopCount', inf, 'DelayTime', 0.1);
    else
        imwrite(ind, map, file, 'gif', 'WriteMode', 'append', 'DelayTime', 0.1);
    end
end
fprintf('    gif written: %s\n', file);
end

function d = splitDensity(dens, lambdaIW)
% total / P / S / interface densities (nx-by-nz)
chFields = setdiff(fieldnames(dens), {'iw', 'leaky'});
sz = size(dens.(chFields{1}));
d.P = zeros(sz);  d.S = zeros(sz);  d.IW = zeros(sz);
for n = chFields.'
    a = dens.(n{1})*lambdaIW;
    if startsWith(n{1}, 'P'), d.P = d.P + a; else, d.S = d.S + a; end
end
for f = {'iw', 'leaky'}
    if isfield(dens, f{1})
        for j = 1:size(dens.(f{1}), 1), d.IW = d.IW + squeeze(dens.(f{1})(j,:,:))*lambdaIW; end
    end
end
d.tot = d.P + d.S + d.IW;
end
