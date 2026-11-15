function plotDensitySurfSpaceSnapshot(figTitle, dens, xEdges, zEdges, lambdaIW)
%PLOTDENSITYSURFSPACESNAPSHOT  Surf of energy density on (x, z) at ONE instant: total + one
%   per channel (y is ignored / integrated out).
%
%   plotDensitySurfSpaceSnapshot(figTitle, dens, xEdges, zEdges, lambdaIW)
%
%   dens  an energyDensity result on (x, z) (channel fields + .iw + .leaky)
%         (.P, .SV, .SH only) result, taken at the instant you want to inspect -- call this
%         again with a density built from a different particle snapshot (a different point
%         in time) "to see the propagation": that choice of WHEN is the variable left to the
%         caller, on purpose, since a single call is already a full tiled figure (one
%         subplot per channel) and stacking many times side by side as well would make an
%         unreadable grid.
%
%   lambdaIW  optional (default 1, i.e. metres): the interface wave's own wavelength
%             (Rayleigh / Scholte / Stoneley, NOT the shear wavelength) -- the DEPTH axis
%             (z) is shown as z/lambdaIW, x stays in metres (it is a horizontal distance
%             along the interface, not the length scale the interface wave decays over).
%
%   Every case file in this folder offers this behind its own boolean option (default
%   false), separate from plotDensitySurfDepthTime's option.
%
%   See also ENERGYDENSITY, PLOTDENSITYSURFDEPTHTIME.
if nargin < 5 || isempty(lambdaIW), lambdaIW = 1; end
xc = (xEdges(1:end-1) + xEdges(2:end))/2;
zc = (zEdges(1:end-1) + zEdges(2:end))/2 / lambdaIW;

chFields = setdiff(fieldnames(dens), {'iw', 'leaky'});
rows = {};
for n = chFields.'
    rows{end+1} = struct('name', n{1}, 'data', dens.(n{1})*lambdaIW); %#ok<AGROW>
end
if isfield(dens, 'iw')
    for j = 1:size(dens.iw, 1)
        rows{end+1} = struct('name', sprintf('iw%d', j), 'data', squeeze(dens.iw(j,:,:))*lambdaIW); %#ok<AGROW>
    end
end
if isfield(dens, 'leaky')
    for l = 1:size(dens.leaky, 1)
        rows{end+1} = struct('name', sprintf('leaky%d', l), 'data', squeeze(dens.leaky(l,:,:))*lambdaIW); %#ok<AGROW>
    end
end
total = zeros(size(rows{1}.data));
for k = 1:numel(rows), total = total + rows{k}.data; end

yl = 'z (m)';
if lambdaIW ~= 1, yl = 'z / \lambda_{IW}'; end

figure('Name', figTitle, 'Color', 'w', 'Position', [80 40 1300 850]);
tl = tiledlayout(ceil((numel(rows)+1)/2), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, figTitle, 'Interpreter', 'none');

nexttile(tl);
surf(xc, zc, total.', 'EdgeColor', 'none');
view(2); shading interp; colorbar;
xlabel('x (m)'); ylabel(yl); title('total energy density');

for k = 1:numel(rows)
    nexttile(tl);
    surf(xc, zc, rows{k}.data.', 'EdgeColor', 'none');
    view(2); shading interp; colorbar;
    xlabel('x (m)'); ylabel(yl);
    title(strrep(rows{k}.name, '_', '\_'), 'Interpreter', 'none');
end
end
