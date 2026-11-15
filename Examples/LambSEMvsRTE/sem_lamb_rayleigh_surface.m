function R = sem_lamb_rayleigh_surface(matFile, Etot, opts)
%SEM_LAMB_RAYLEIGH_SURFACE  Rayleigh energy of one sem_lamb_ricker_2d run, from the surface
%   vertical displacement in a time window around x/c_R.
%
%   R = sem_lamb_rayleigh_surface(matFile, Etot)
%
%   Etot: total radiated energy per unit length (the plateau value of
%   sem_lamb_energy_windows, R.Etot). For each station x = +-X (opts.X, default [100 115] m):
%     u_z(t) on the surface, windowed on t0 + X/c_R +- 1/f0 with a 0.2/f0 cosine taper,
%     E(X) = (2/pi) int_0^inf C(w) |U_z(w)|^2 dw,
%     C(w) = Rayleigh power per unit width per |u_z(0)|^2 (pole null vector of the free-surface
%     matrix + lamb.energy.interfaceFlux2D, the normalisation of lamb.energyPartition2D).
%   eta_R(X) = (E(+X) + E(-X)) / Etot. In 2D the packet keeps its energy, so eta_R must not
%   depend on X: the spread over opts.X is the check.
%
%   R: .tag .X .etaR (one per X) .tS_minus_tR (S lead at each X, s) .uxuzRatio (check:
%   |u_x/u_z| of the Rayleigh eigenfunction at the surface)
if nargin < 3, opts = struct; end
if ~isfield(opts, 'X') || isempty(opts.X), opts.X = [100 115]; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'lamb'));
S = load(matFile);                                       % surface (interface) traces + media
[~, tag] = fileparts(matFile);
f0 = S.opts.f0;
iface = lamb.Interface(lamb.Medium(S.rho, S.vp, S.vs));
if isfield(S, 'vp2'), iface = lamb.Interface(lamb.Medium(S.rho, S.vp, S.vs), lamb.Medium(S.rho2, S.vp2, S.vs2)); end

% C(w): power law checked on a few frequencies, then interpolated in log-log
fC = [0.1 0.25 0.5 1 2 4]*f0;
Cw = zeros(size(fC));
for j = 1:numel(fC)
    [Cw(j), ratio] = rayleighC(iface, 2*pi*fC(j));
end
pfit = polyfit(log(fC), log(Cw), 1);
fprintf('%s: C(w) ~ w^%.4f (max log residual %.2e), |u_x/u_z| = %.4f\n', tag, pfit(1), ...
    max(abs(polyval(pfit, log(fC)) - log(Cw))), ratio);

t = S.t(:).';  dt = mean(diff(t));  N = 2^nextpow2(8*numel(t));
w = 2*pi*(0:N/2)/(N*dt);
Cgrid = exp(polyval(pfit, log(max(w, eps)/(2*pi))));  Cgrid(1) = 0;
etaR = zeros(size(opts.X));  lead = etaR;
for i = 1:numel(opts.X)
    X = opts.X(i);
    tR = S.t0 + X/S.cR;
    lead(i) = tR - (S.t0 + hypot(X, S.zs)/S.vs);
    win = taperWindow(t, tR, 1/f0, 0.2/f0);
    E = 0;
    for sgn = [-1 1]
        [~, ix] = min(abs(S.x - sgn*X));
        U = dt*fft(double(S.surfUz(ix, :)).*win, N);
        E = E + (2/pi)*sum(Cgrid.*abs(U(1:N/2+1)).^2)*(w(2) - w(1));
    end
    etaR(i) = E/Etot;
end
R = struct('tag', tag, 'X', opts.X, 'etaR', etaR, 'tS_minus_tR', -lead, 'uxuzRatio', ratio);
fprintf('%s: eta_R = %s at X = %s m (S leads R by %s ms)\n', tag, mat2str(etaR, 4), ...
    mat2str(opts.X), mat2str(lead*1e3, 3));
end

% ===========================================================================================
function [C, ratio] = rayleighC(iface, omega)
% Rayleigh power per unit width per |u_z(z = 0)|^2 at omega.
poles = lamb.findPoles(iface, omega);
p = poles(1);
r = lamb.poleNullVectors(iface, p.k, omega);
names = iface.unknowns();
for i = 1:numel(names), res.(names{i}) = r(i); end
m = iface.lower;  k = p.k;
na = m.verticalWavenumber(k, omega, 'P');  nb = m.verticalWavenumber(k, omega, 'S');
uz0 = -na*res.A1 + 1i*k*res.B1;            % lower half-space, s = -1 (interfaceFlux2D convention)
ux0 = 1i*k*res.A1 + nb*res.B1;
C = lamb.energy.interfaceFlux2D(iface, k, omega, res)/abs(uz0)^2;
ratio = abs(ux0/uz0);
end

function win = taperWindow(t, tc, half, taper)
a = abs(t - tc);
win = double(a <= half - taper);
edge = a > half - taper & a <= half;
win(edge) = 0.5*(1 + cos(pi*(a(edge) - (half - taper))/taper));
end
