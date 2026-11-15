function sem_vs_mc_gif(depthLambda, opts)
%SEM_VS_MC_GIF  Side-by-side GIF of the energy density, SEM 2D (left) versus one or more 2D Monte
%   Carlo RTE variants, same times, same grid, same units and colour scale, plus a PNG of three
%   instants (rows: SEM and each RTE; columns: 30 / 55 / 80 % of the movie).
%
%   opts.Emission may be a cell array, one RTE panel each, e.g. {'hybrid', 'far'}:
%     'hybrid'  RTE with the Lamb interface wave (image-source body + theory interface share)
%     'far'     RTE without it (whole-space source + Zoeppritz only: the interface-wave energy
%               stays in the body waves -- the 'wrong' baseline)
%
%   sem_vs_mc_gif(1)
%   sem_vs_mc_gif(depthLambda, opts)
%
%   Both panels show the energy per unit area as a fraction of the radiated energy [1/m^2]:
%   SEM  kinetic + strain density (sem_gll_energy_density) integrated over each MC bin with
%        the GLL weights, divided by the bin area and by E_tot (sem_gll.mat, plateau value);
%   MC   rte2d_lamb_line_force frames (particle counts / N / bin area).
%   Frames: every opts.FrameStep-th SEM snapshot (default 4, ~67 frames). Colour scale: the
%   opts.Clip quantile (default 0.98) of the occupied bins (> 1e-3 of the max) of both movies
%   together, so a missing or extra wave shows as a brightness difference. White line: free surface; star: source.
%
%   opts: SemDir ('/Volumes/Data/RTELamb/SEM'), DataDir ('/Volumes/Data/RTELamb/SEMvsRTE'),
%         Interface ('free' | 'solid-solid': SEM_Stoneley runs, *_solidsolid folders, hybrid MC),
%         FrameStep (4), Clip (0.98), GifResolution (72), FrameDelay (0.1), Emission ('auto';
%         passed to rte2d_lamb_line_force, a non-auto value is appended to the file name)
if nargin < 2, opts = struct; end
def = struct('Clip', 0.98, 'GifResolution', 72, 'FrameDelay', 0.1);
for f = fieldnames(def).'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = def.(f{1}); end
end
D = sem_mc_density_frames(depthLambda, opts);
S = D.S;  tF = D.tF;  xE = D.xE;  zE = D.zE;  area = D.area;  semF = D.semF;  mcF = D.mcF;
em = D.em;  MC = D.MC;  name = D.name;  tag = D.tag;  opts = D.opts;  nm = numel(MC);
ks = 1:numel(tF);
allv = [cell2mat(cellfun(@(a) a(:), semF(:), 'UniformOutput', false)); ...
        cell2mat(cellfun(@(a) a(:), mcF(:), 'UniformOutput', false))];
allv = sort(allv(allv > 1e-3*max(allv)));                % occupied bins only: the fronts are thin
cmax = allv(max(1, ceil(opts.Clip*numel(allv))));
mid = round(numel(ks)/2);
fprintf('%s: energy in the grid at t = %.1f ms (fractions of E_tot): SEM %.3f', tag, tF(mid)*1e3, ...
    sum(semF{mid}, 'all')*area);
for m = 1:nm, fprintf(', MC %s %.3f', em{m}, sum(mcF{m, mid}, 'all')*area); end
fprintf('; colour max %.3g\n', cmax);
label = @(e, r) sprintf('RTE 2D, %s', r);
lab = cell(1, nm);
for m = 1:nm
    switch em{m}
        case 'hybrid', lab{m} = 'RTE 2D with Lamb interface wave';
        case 'hybrid+I', lab{m} = 'RTE 2D with Lamb + surface interference';
        case 'far',    lab{m} = 'RTE 2D without Lamb (Zoeppritz only)';
        otherwise,     lab{m} = label(em{m}, [MC(m).regime ' field']);
    end
end

xc = (xE(1:end-1) + xE(2:end))/2;  zc = (zE(1:end-1) + zE(2:end))/2;
sfx = '';  if ~(nm == 1 && strcmp(em{1}, 'auto')), sfx = ['_' strrep(strjoin(em, '_'), '+I', 'I')]; end
file = fullfile(opts.DataDir, sprintf('SEMvsMC_%s_%glambda%s.gif', name, depthLambda, sfx));
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 650*(nm + 1) 500]);
cleanup = onCleanup(@() close(fig));
for i = 1:numel(ks)
    clf(fig);
    tl = tiledlayout(fig, 1, nm + 1, 'TileSpacing', 'compact', 'Padding', 'compact');
    title(tl, sprintf('%s, z_s = %g \\lambda_S = %.1f m, energy density / E_{tot} [1/m^2], t = %.1f ms', ...
        name, depthLambda, S.zs, tF(i)*1e3));
    panel(nexttile(tl), semF{i}, 'SEM 2D');
    for m = 1:nm, panel(nexttile(tl), mcF{m, i}, lab{m}); end
    img = print(fig, '-RGBImage', sprintf('-r%d', opts.GifResolution));
    [ind, map] = rgb2ind(img, 256, 'nodither');
    if i == 1
        imwrite(ind, map, file, 'gif', 'LoopCount', inf, 'DelayTime', opts.FrameDelay);
    else
        imwrite(ind, map, file, 'gif', 'WriteMode', 'append', 'DelayTime', opts.FrameDelay);
    end
end
fprintf('gif written: %s\n', file);

% three instants, rows = SEM and each RTE
pick = round([0.30 0.55 0.80]*numel(ks));
clf(fig);  set(fig, 'Position', [100 100 1500 330*(nm + 1)]);
tl = tiledlayout(fig, nm + 1, 3, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s, z_s = %g \\lambda_S = %.1f m, energy density / E_{tot} [1/m^2]', name, depthLambda, S.zs));
rows = [{semF}; num2cell(mcF, 2)];  rowLab = [{'SEM 2D'}, lab];
for r = 1:nm + 1
    for c = 1:3
        panel(nexttile(tl), rows{r}{pick(c)}, sprintf('%s, t = %.1f ms', rowLab{r}, tF(pick(c))*1e3));
    end
end
png = strrep(file, '.gif', '.png');
print(fig, '-dpng', '-r130', png);
fprintf('png written: %s\n', png);

    function panel(ax, A, ttl)
        imagesc(ax, xc, zc, A.');  axis(ax, 'image');  caxis(ax, [0 cmax]);  colorbar(ax);
        hold(ax, 'on');
        plot(ax, xE([1 end]), [0 0], 'w-', 'LineWidth', 2);            % free surface / interface
        plot(ax, 0, S.zs, 'wp', 'MarkerFaceColor', 'w');
        hold(ax, 'off');
        xlabel(ax, 'x (m)');  ylabel(ax, 'depth z (m)');  title(ax, ttl);
    end
end
