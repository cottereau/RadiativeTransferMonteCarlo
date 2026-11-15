function compare_sem_rte_2d(dataDir, ifName)
%COMPARE_SEM_RTE_2D  Energy fractions versus source depth: 2D theory (band average), 2D Monte
%   Carlo and SEM 2D.
%
%   compare_sem_rte_2d('/Volumes/Data/RTELamb/SEMvsRTE')                        free surface
%   compare_sem_rte_2d('/Volumes/Data/RTELamb/SEMvsRTE_solidsolid', 'Stoneley')  solid-solid
%
%   Reads theory2d.mat (T), rte2d_mc.mat (MC), sem_gll.mat (Rg: body split from div / curl with
%   GLL derivatives, per medium) and sem_rayleigh_surface.mat (RR: interface-wave fraction from
%   the traces at z = 0, two distances). SEM body fractions = (1 - eta_R) * Rg.share.
%   Channels: whatever T(1).band holds -- P, S (medium 1) [, P2, S2 (medium 2)], R (interface
%   wave). SEM eta_R is a point where its two distances agree within 10 %, an upper bound
%   (triangle) otherwise. Writes compare_sem_rte_2d.png and prints the table.
if nargin < 1, dataDir = '/Volumes/Data/RTELamb/SEMvsRTE'; end
if nargin < 2, ifName = 'Rayleigh'; end
load(fullfile(dataDir, 'theory2d.mat'), 'T');
load(fullfile(dataDir, 'rte2d_mc.mat'), 'MC');
load(fullfile(dataDir, 'sem_gll.mat'), 'Rg');
load(fullfile(dataDir, 'sem_rayleigh_surface.mat'), 'RR');
d = [T.depthLambda];
ch = fieldnames(T(1).band).';                       % e.g. {P S R} or {P S P2 S2 R}
body = setdiff(ch, {'R'}, 'stable');
th = cell2mat(cellfun(@(c) arrayfun(@(t) t.band.(c), T), ch.', 'UniformOutput', false));
mc = cell2mat(cellfun(@(c) arrayfun(@(m) m.eta.(c), MC), ch.', 'UniformOutput', false));
semR = arrayfun(@(r) mean(r.etaR), RR);  semRmax = arrayfun(@(r) max(r.etaR), RR);
ok = arrayfun(@(r) abs(diff(r.etaR))/max(r.etaR) < 0.1, RR);
sem = cell2mat(cellfun(@(c) (1 - semR).*arrayfun(@(r) r.share.(c), Rg), body.', 'UniformOutput', false));

fprintf('\n%s: rows theory / MC 2D / SEM 2D, columns %s\n', dataDir, strjoin(ch, ' '));
for i = 1:numel(d)
    if ok(i), rs = sprintf('%.4f', semR(i)); else, rs = sprintf('<=%.4f', semRmax(i)); end
    fprintf(' z_s = %4g lambda_S | %s\n                     | %s\n                     | %s %s\n', d(i), ...
        sprintf('%.4f ', th(:, i)), sprintf('%.4f ', mc(:, i)), sprintf('%.4f ', sem(:, i)), rs);
end

fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 360*numel(ch) 420]);
cleanup = onCleanup(@() close(fig));
tl = tiledlayout(fig, 1, numel(ch), 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('2D vertical line force, Ricker f_0 = 500 Hz: energy fractions (%s)', ifName));
for c = 1:numel(ch)
    ax = nexttile(tl);  hold(ax, 'on');
    if strcmp(ch{c}, 'R')
        floorR = 1e-5;
        plot(ax, d, max(th(c, :), floorR), 'k-o', 'LineWidth', 1.5, 'DisplayName', 'theory 2D (band)');
        plot(ax, d, max(mc(c, :), floorR), 'bs--', 'LineWidth', 1.2, 'DisplayName', 'Monte Carlo 2D');
        plot(ax, d(ok), semR(ok), 'r^', 'MarkerFaceColor', 'r', 'DisplayName', 'SEM 2D (z = 0 traces)');
        plot(ax, d(~ok), semRmax(~ok), 'rv', 'DisplayName', 'SEM 2D upper bound');
        set(ax, 'YScale', 'log');  ylim(ax, [floorR 1]);  ylabel(ax, ['\eta (' ifName ')']);
    else
        plot(ax, d, th(c, :), 'k-o', 'LineWidth', 1.5, 'DisplayName', 'theory 2D (band)');
        plot(ax, d, mc(c, :), 'bs--', 'LineWidth', 1.2, 'DisplayName', 'Monte Carlo 2D');
        plot(ax, d, sem(strcmp(body, ch{c}), :), 'r^-', 'LineWidth', 1.2, 'DisplayName', 'SEM 2D (div/curl, GLL)');
        ylim(ax, [0 1]);  ylabel(ax, ['\eta_{' ch{c} '}']);
    end
    hold(ax, 'off');  grid(ax, 'on');  xlabel(ax, 'z_s / \lambda_S');  legend(ax, 'Location', 'best');
end
print(fig, '-dpng', '-r150', fullfile(dataDir, 'compare_sem_rte_2d.png'));
fprintf('figure: %s\n', fullfile(dataDir, 'compare_sem_rte_2d.png'));
end
