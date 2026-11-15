function R = sem_lamb_energy_windows(matFile, opts)
%SEM_LAMB_ENERGY_WINDOWS  Energy partition P / S / Rayleigh of one sem_lamb_ricker_2d run,
%   measured in space-time windows on the saved displacement snapshots.
%
%   R = sem_lamb_energy_windows('/Volumes/Data/RTELamb/SEM/SEM_Lamb_1lambda.mat')
%
%   Estimand (fixed before looking at any number):
%   eta_c = E_c / E_tot, energy per unit length along y (plane strain, line source).
%     E(t)   kinetic + strain energy in the physical domain, rho/2 |v|^2 + lambda/2 (div u)^2
%            + mu e:e, v by central difference of the snapshots, gradients by finite
%            differences on the GLL grid (both bias the energy by a few % at f0, about equally
%            for every window, so the ratios are less affected; not corrected).
%     E_tot  median of E(t) on its plateau: after the source stops (t > 2 t0 + 1/f0) and
%            before the first wave reaches the PML (E drops below 99.5 % of the plateau start).
%     t_B    the last plateau time (everything still inside the domain).
%     Rayleigh window at time t: z < zR = 2 lambda_R, |x| within c_R (t - t0) +- w,
%            w = 1.2 c_R/f0 (the Ricker main lobes), both sides of the source.
%     E_R    full energy (kinetic + strain) in the Rayleigh window, at t_B and at the late time
%            t_L = t0 + 0.75 W/c_R (W the half width; packet still inside the domain). In 2D a
%            Rayleigh packet neither spreads nor attenuates, so E_R(t_B) = E_R(t_L) if the
%            window holds only Rayleigh energy -- the difference is reported as a check.
%     E_P, E_S  outside the Rayleigh window at t_B: int (lambda + 2 mu)(div u)^2 and
%            int mu (curl u)^2 (twice the potential parts = the total for propagating waves).
%     closure = (E_P + E_S + E_R(t_B)) / E_tot.
%
%   Writes <tag>_energy.png (E(t), the windows on |u| at t_B and t_L) next to the .mat and
%   returns R: .tag .zs .depthLambda .t .E .Etot .tB .tL .eta (.P .S .R .R_late) .closure.
%
%   See also SEM_LAMB_RICKER_2D, SEM_LAMB_PLOTS.
if nargin < 2, opts = struct; end
if ~isfield(opts, 'OutDir') || isempty(opts.OutDir), opts.OutDir = fileparts(matFile); end
S = load(matFile);
[~, tag] = fileparts(matFile);
x = S.x(:).';  z = S.z(:);  t = S.t(:).';
mu = S.rho*S.vs^2;  lam = S.rho*S.vp^2 - 2*mu;
f0 = S.opts.f0;  W = S.opts.halfWidth;
lambdaR = S.cR/f0;  zR = 2*lambdaR;  w = 1.2*S.cR/f0;

nt = numel(t);
E = arrayfun(@(k) integrate(energyDensityOrNaN(S, k, lam, mu, x, z, t), x, z), 1:nt);

tStart = 2*S.t0 + 1/f0;
k0 = find(t >= tStart & ~isnan(E), 1);
kEnd = k0 - 1 + find(E(k0:end) < 0.995*E(k0), 1) - 1;
if isempty(kEnd) || kEnd < k0, kEnd = find(~isnan(E), 1, 'last'); end
Etot = median(E(k0:kEnd));
kB = kEnd;
kL = find(t >= S.t0 + 0.75*W/S.cR, 1);

[eR_B, maskB] = windowEnergy(S, kB, lam, mu, x, z, t, zR, w);
eR_L = windowEnergy(S, kL, lam, mu, x, z, t, zR, w);
[dv, cu] = divCurl(S, kB, x, z);
out = ~maskB;
EP = integrate((lam + 2*mu)*dv.^2.*out, x, z);
ES = integrate(mu*cu.^2.*out, x, z);

R = struct('tag', tag, 'zs', S.zs, 'depthLambda', S.depthLambda, 't', t, 'E', E, ...
    'Etot', Etot, 'tB', t(kB), 'tL', t(kL), ...
    'eta', struct('P', EP/Etot, 'S', ES/Etot, 'R', eR_B/Etot, 'R_late', eR_L/Etot), ...
    'closure', (EP + ES + eR_B)/Etot, 'plateauSpread', (max(E(k0:kEnd)) - min(E(k0:kEnd)))/Etot);
fprintf('%s: eta P %.4f  S %.4f  R %.4f (late %.4f)  closure %.4f  plateau spread %.4f\n', ...
    tag, R.eta.P, R.eta.S, R.eta.R, R.eta.R_late, R.closure, R.plateauSpread);

plotWindows(fullfile(opts.OutDir, [tag '_energy.png']), S, R, k0, kEnd, kB, kL, x, z, zR, w);
end

% ===========================================================================================
function e = energyDensityOrNaN(S, k, lam, mu, x, z, t)
if k == 1 || k == numel(t), e = nan; return, end
e = energyDensity(S, k, lam, mu, x, z, t);
end

function e = energyDensity(S, k, lam, mu, x, z, t)
% kinetic + strain energy density at snapshot k (nz-by-nx)
vx = (double(S.Ux(:,:,k+1)) - double(S.Ux(:,:,k-1)))/(t(k+1) - t(k-1));
vz = (double(S.Uz(:,:,k+1)) - double(S.Uz(:,:,k-1)))/(t(k+1) - t(k-1));
[uxx, uxz] = gradient(double(S.Ux(:,:,k)), x, z);
[uzx, uzz] = gradient(double(S.Uz(:,:,k)), x, z);
exz = 0.5*(uxz + uzx);
e = 0.5*S.rho*(vx.^2 + vz.^2) + 0.5*lam*(uxx + uzz).^2 + mu*(uxx.^2 + uzz.^2 + 2*exz.^2);
end

function [dv, cu] = divCurl(S, k, x, z)
[uxx, uxz] = gradient(double(S.Ux(:,:,k)), x, z);
[uzx, uzz] = gradient(double(S.Uz(:,:,k)), x, z);
dv = uxx + uzz;  cu = uzx - uxz;
end

function [eR, mask] = windowEnergy(S, k, lam, mu, x, z, t, zR, w)
xc = S.cR*(t(k) - S.t0);
mask = (z <= zR) & (abs(abs(x) - xc) <= w);
eR = integrate(energyDensity(S, k, lam, mu, x, z, t).*mask, x, z);
end

function I = integrate(f, x, z)
if isscalar(f) && isnan(f), I = nan; return, end
I = trapz(z, trapz(x, f, 2));
end

function plotWindows(file, S, R, k0, kEnd, kB, kL, x, z, zR, w)
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 1100 900]);
cleanup = onCleanup(@() close(fig));
tl = tiledlayout(fig, 3, 1, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('%s: \\eta_P = %.3f, \\eta_S = %.3f, \\eta_R = %.3f (late %.3f), closure %.3f', ...
    R.tag, R.eta.P, R.eta.S, R.eta.R, R.eta.R_late, R.closure), 'Interpreter', 'tex');
ax = nexttile(tl);
plot(ax, R.t*1e3, R.E/R.Etot, 'k-');  hold(ax, 'on');
plot(ax, R.t([k0 kEnd])*1e3, [1 1], 'r-', 'LineWidth', 3);
xline(ax, R.tB*1e3, 'b--', 't_B');  xline(ax, R.tL*1e3, 'm--', 't_L');  hold(ax, 'off');
xlabel(ax, 't (ms)');  ylabel(ax, 'E(t) / E_{tot}');  title(ax, 'energy in the physical domain (red: plateau)');
for k = [kB kL]
    ax = nexttile(tl);
    imagesc(ax, x, z, hypot(double(S.Ux(:,:,k)), double(S.Uz(:,:,k))));  axis(ax, 'image');  colorbar(ax);
    hold(ax, 'on');
    xc = S.cR*(S.t(k) - S.t0);
    for sgn = [-1 1]
        rectangle(ax, 'Position', [sgn*xc - w, 0, 2*w, zR], 'EdgeColor', 'w', 'LineWidth', 1.5);
    end
    plot(ax, 0, S.zs, 'wp', 'MarkerFaceColor', 'w');  hold(ax, 'off');
    xlabel(ax, 'x (m)');  ylabel(ax, 'depth z (m)');
    title(ax, sprintf('|u| at t = %.1f ms, Rayleigh windows (white)', S.t(k)*1e3));
end
print(fig, '-dpng', '-r130', file);
end
