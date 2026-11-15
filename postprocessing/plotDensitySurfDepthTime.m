function plotDensitySurfDepthTime(figTitle, out, zEdges, lambdaIW)
%PLOTDENSITYSURFDEPTHTIME  Surf of energy density vs (depth, time): total + one per channel.
%
%   plotDensitySurfDepthTime(figTitle, out, zEdges, lambdaIW) where out is a
%   energyTimeSeries result WITH density tracking
%   (out.density, a 1-by-nTime cell of energyDensity structs
%   built with these zEdges, in METRES -- the binning itself must stay physical, since
%   particle positions are in metres). One subplot per channel (+ one for the running
%   total): x = t, y = depth-bin centre, z = energy density -- shows the wavefront moving
%   through depth and splitting/reflecting at z = 0 over time.
%
%   lambdaIW  optional (default 1, i.e. metres): the interface wave's own wavelength
%             (Rayleigh / Scholte / Stoneley, NOT the shear wavelength) -- the y-axis is
%             shown as z/lambdaIW and the density values are rescaled to energy per
%             lambdaIW so the plot stays dimensionally consistent at the new axis scale.
%
%   Every case file in this folder offers this behind its own boolean option (default
%   false) -- it is a propagation diagnostic, not part of the pass/fail comparison, and
%   building the density history is noticeably slower than the plain energy-fraction one.
%
%   See also ENERGYTIMESERIES, ENERGYDENSITY,
%   PLOTDENSITYSURFSPACESNAPSHOT.
if nargin < 4 || isempty(lambdaIW), lambdaIW = 1; end
zc = (zEdges(1:end-1) + zEdges(2:end))/2 / lambdaIW;
nTime = numel(out.t);
nz = numel(zc);
names = fieldnames(out.density{1});

rows = {};
for n = names.'
    v0 = out.density{1}.(n{1});
    for r = 1:size(v0, 1)
        data = zeros(nz, nTime);
        for it = 1:nTime
            d = out.density{it}.(n{1});
            data(:, it) = d(r, :).';
        end
        lbl = n{1};
        if size(v0, 1) > 1, lbl = sprintf('%s %d', lbl, r); end
        rows{end+1} = struct('name', lbl, 'data', data*lambdaIW); %#ok<AGROW>
    end
end
total = zeros(nz, nTime);
for k = 1:numel(rows), total = total + rows{k}.data; end

yl = 'z (m)';
if lambdaIW ~= 1, yl = 'z / \lambda_{IW}'; end

figure('Name', figTitle, 'Color', 'w', 'Position', [80 40 1300 850]);
tl = tiledlayout(ceil((numel(rows)+1)/2), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, figTitle, 'Interpreter', 'none');

nexttile(tl);
surf(out.t, zc, total, 'EdgeColor', 'none');
view(2); shading interp; colorbar;
xlabel('t'); ylabel(yl); title('total energy density');

for k = 1:numel(rows)
    nexttile(tl);
    surf(out.t, zc, rows{k}.data, 'EdgeColor', 'none');
    view(2); shading interp; colorbar;
    xlabel('t'); ylabel(yl);
    title(strrep(rows{k}.name, '_', '\_'), 'Interpreter', 'none');
end
end
