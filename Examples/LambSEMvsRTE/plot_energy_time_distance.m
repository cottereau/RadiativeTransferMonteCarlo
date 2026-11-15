function plot_energy_time_distance(depthLambda, opts)
%PLOT_ENERGY_TIME_DISTANCE  Energy density versus time at a few points, and versus distance at a
%   few times: SEM 2D, RTE 2D with the Lamb interface wave ('hybrid') and RTE 2D without it
%   ('far': whole-space source + Zoeppritz only), same grid, same units.
%
%   plot_energy_time_distance(1)                                       free surface, 1 lambda_S
%   plot_energy_time_distance(1, struct('Interface', 'solid-fluid'))
%   for I = {'free','solid-solid','solid-fluid'}, for d = [1 3 5 10]
%       plot_energy_time_distance(d, struct('Interface', I{1})); end, end    all 12 cases
%
%   Units: energy per unit area / radiated energy [1/m^2] (sem_mc_density_frames).
%   1) vs time, at receivers: boxes of opts.Box (default lambda_S x lambda_S) centred on
%      x = opts.Xr (default [0.2 0.5 0.8]*halfWidth) just below z = 0 (the interface wave lives
%      there), plus one at x = 0.5*halfWidth, z = 0.5*depth (body waves only).
%   2) vs distance, at opts.Tfrac (default [0.3 0.55 0.8]) of the record:
%      top row  the energy per unit x in the band 0 <= z <= lambda_S below the surface /
%               interface (where the interface wave is: the RTE puts it on z = 0, the SEM
%               spreads it over ~lambda, so the band integral is what compares);
%      middle   the density on the line z = 0.5*depth (body waves);
%      bottom   the energy per unit x integrated over the whole depth (the coherent interference
%               only moves energy in z, so this is where RTE and SEM must agree).
%   Writes Energy_vs_time_<name>_<d>lambda.png and Energy_vs_distance_<name>_<d>lambda.png in
%   the case's DataDir.
if nargin < 2, opts = struct; end
if ~isfield(opts, 'Emission'), opts.Emission = {'hybrid', 'far'}; end
if ~isfield(opts, 'Tfrac'), opts.Tfrac = [0.3 0.55 0.8]; end
D = sem_mc_density_frames(depthLambda, opts);
S = D.S;  lamS = S.lambdaS;
xc = (D.xE(1:end-1) + D.xE(2:end))/2;  zc = (D.zE(1:end-1) + D.zE(2:end))/2;
dx = diff(D.xE(1:2));  dz = diff(D.zE(1:2));
W = max(D.xE);  Dp = max(D.zE);
if ~isfield(opts, 'Xr'), opts.Xr = [0.2 0.5 0.8]*W; end
if ~isfield(opts, 'Box'), opts.Box = [lamS lamS]; end

nm = numel(D.MC);
sfx = '';  if any(contains(D.em, '+I')), sfx = '_interference'; end
if isfield(opts, 'Suffix'), sfx = [sfx opts.Suffix]; end
series = [{D.semF}; num2cell(D.mcF, 2)];             % rows: SEM, then each RTE variant
lab = [{'SEM 2D'}, cellfun(@labelOf, D.em, 'UniformOutput', false)];
sty = {'k-', 'b--', 'r:', 'g-', 'c-.', 'm-.', 'y-'};  lw = [1.8 1.3 1.8 1.2 1.4 1.3 1.2];

% ---- 1) energy density vs time at receivers ------------------------------------------------
rec = [opts.Xr(:), repmat(opts.Box(2)/2, numel(opts.Xr), 1); 0.5*W, 0.5*Dp];
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 1400 800]);
cleanup = onCleanup(@() close(fig));
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s, z_s = %g \\lambda_S = %.1f m: energy density vs time (box %.1f x %.1f m)', ...
    D.name, depthLambda, S.zs, opts.Box));
for r = 1:size(rec, 1)
    bx = abs(xc - rec(r,1)) <= opts.Box(1)/2;  bz = abs(zc - rec(r,2)) <= opts.Box(2)/2;
    if r <= numel(opts.Xr), bz = zc >= 0 & zc <= opts.Box(2); end   % band just below z = 0
    ax = nexttile(tl);  hold(ax, 'on');
    for s = 1:numel(series)
        y = cellfun(@(A) mean(A(bx, bz), 'all'), series{s});
        plot(ax, D.tF*1e3, y, sty{s}, 'LineWidth', lw(s), 'DisplayName', lab{s});
    end
    hold(ax, 'off');  grid(ax, 'on');
    xlabel(ax, 't (ms)');  ylabel(ax, 'energy density / E_{tot} [1/m^2]');
    title(ax, sprintf('x = %.1f m, z = %.1f m', rec(r,1), mean(zc(bz))));
    legend(ax, 'Location', 'best');
end
f1 = fullfile(D.opts.DataDir, sprintf('Energy_vs_time_%s_%glambda%s.png', D.name, depthLambda, sfx));
print(fig, '-dpng', '-r140', f1);

% ---- 2) energy vs distance at a few times ------------------------------------------------
pick = max(1, round(opts.Tfrac*numel(D.tF)));
band = zc >= 0 & zc <= lamS;
[~, iDeep] = min(abs(zc - 0.5*Dp));
clf(fig);  set(fig, 'Position', [100 100 1500 800]);
set(fig, 'Position', [100 100 1500 1150]);
tl = tiledlayout(fig, 3, numel(pick), 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s, z_s = %g \\lambda_S = %.1f m: energy vs distance', D.name, depthLambda, S.zs));
for row = 1:3
    for c = 1:numel(pick)
        ax = nexttile(tl);  hold(ax, 'on');
        for s = 1:numel(series)
            A = series{s}{pick(c)};
            switch row
                case 1, y = sum(A(:, band), 2)*dz;
                case 2, y = A(:, iDeep);
                case 3, y = sum(A, 2)*dz;           % whole depth: interference only moves energy in z
            end
            plot(ax, xc, y, sty{s}, 'LineWidth', lw(s), 'DisplayName', lab{s});
        end
        hold(ax, 'off');  grid(ax, 'on');  xlabel(ax, 'x (m)');
        if row == 1
            ylabel(ax, 'energy per unit x, 0 \leq z \leq \lambda_S [1/m]');
            title(ax, sprintf('near-surface band, t = %.1f ms', D.tF(pick(c))*1e3));
        elseif row == 2
            ylabel(ax, 'energy density [1/m^2]');
            title(ax, sprintf('z = %.1f m, t = %.1f ms', zc(iDeep), D.tF(pick(c))*1e3));
        else
            ylabel(ax, 'energy per unit x, whole depth [1/m]');
            title(ax, sprintf('integrated over the whole depth, t = %.1f ms', D.tF(pick(c))*1e3));
        end
        legend(ax, 'Location', 'best');
    end
end
f2 = fullfile(D.opts.DataDir, sprintf('Energy_vs_distance_%s_%glambda%s.png', D.name, depthLambda, sfx));
print(fig, '-dpng', '-r140', f2);
fprintf('written: %s\n         %s\n', f1, f2);
end

function s = labelOf(e)
tk = regexp(e, '\+Ik([\d.]+)$', 'tokens', 'once');
if ~isempty(tk), s = sprintf('RTE + Lamb + interference (exact, evanescent cut at %s \\lambda_S)', tk{1}); return, end
switch e
    case 'hybrid', s = 'RTE with Lamb';
    case 'hybrid+I', s = 'RTE + Lamb + interference (exact elastic)';
    case 'hybrid+Ic', s = 'RTE + Lamb + interference 1+R cos';
    case 'hybrid+Ip', s = 'RTE + Lamb + interference (exact, propagating waves)';
    case 'hybrid+Is', s = 'RTE + Lamb + interference 1+R sin^2 cos';
    case 'far',    s = 'RTE without Lamb';
    case 'hybrid+IcN', s = 'RTE + Lamb + interference 1+2R cos/(1+|R|^2)';
    case 'hybrid+IsN', s = 'RTE + Lamb + interference 1+2R sin^2 cos/(1+|R|^2)';
    case 'far+IcN', s = 'RTE without Lamb + interference 1+2R cos/(1+|R|^2)';
    case 'far+IsN', s = 'RTE without Lamb + interference 1+2R sin^2 cos/(1+|R|^2)';
    case 'far+Ic', s = 'RTE without Lamb + interference 1+R cos';
    case 'far+Is', s = 'RTE without Lamb + interference 1+R sin^2 cos';
    case 'C++ far', s = 'RTE C++ without Lamb';
    case 'C++ hybrid', s = 'RTE C++ with Lamb';
    otherwise,     s = ['RTE ' e];
end
end
