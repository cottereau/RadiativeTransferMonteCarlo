function out = testLambXu2021(opts)
%TESTLAMBXU2021  The Xu et al. (2021) benchmark, Lamb engine.
%   out = testLambXu2021()                              (~30 min at N = 1e5)
%   out = testLambXu2021('N', 1e5, 'Ttau', 160)
%
%   Same configuration and protocol as Comparison.test_Xu2021 (old Rayleigh engine,
%   RayleighModel / propagateParticleRayleigh, Xu's incident-only kernels): free surface,
%   vP = 5, vS = 3 km/s, f = 1 Hz, density-only point scatterers (V = 0.5 km^3, drho/rho = 0.2,
%   n = 1 km^-3) in the whole half-space, source at 1 km depth, T = Ttau tau_R, plateau = last
%   30 % of the run. Ratios read where their theory holds:
%     E_R/E_P, E_R/E_Sv, E_R/E_Sh  in the top 1 km  (Xu Eq. 17-19 = mode counting,
%                                                   pi c^3 / (omega cR^2 h), h = 1 km)
%     E_Sv/E_P, E_Sh/E_P           in the interior z >= l_P ((vP/vS)^3 per polarisation)
%   The Lamb engine works in units beta = omega = 1 (length L0 = beta/omega = 3/(2 pi) km).
%   Errors: 20 batch means over the plateau (signed weights in local mode). Pass: every ratio
%   within max(4 sigma, 2 %) of theory.
%   The old engine gives E_R/E_Sv 4.13 % off (fails) at 1e6 particles;
%   hypothesis H1: the half-space scattering state (D1) removes it.
%
%   References:
%     - Xu, Z., Margerin, L. & Mikesell, T.D. (2021), Monte Carlo simulations of coupled
%       body- and Rayleigh-wave multiple scattering in elastic media, Geophys. J. Int. 228,
%       1213-1236. doi:10.1093/gji/ggab370
arguments
    opts.N        (1,1) double = 1e5
    opts.Ttau     (1,1) double = 160          % >= 160 tau_R: E_R lags the decaying field at 80
    opts.seed     (1,1) double = 1
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
vP = 5;  vS = 3;  f0 = 1;  w = 2*pi*f0;  L0 = vS/w;               % km per unit length
Tu = 1/w;                                                          % s per unit time
s0 = lamb.Medium(1, vP/vS, 1);
het = struct('n', 1*L0^3, 'V', 0.5/L0^3, 'drho', 0.2);
M = lambScatteringModel(LambModel(lamb.Interface(s0), 1), het, struct());
cR = M.iw(1).c*vS;                                                 % km/s
th = [pi*vP^3/(w*cR^2*1), pi*vS^3/(w*cR^2*1), pi*vS^3/(w*cR^2*1), (vP/vS)^3, (vP/vS)^3];
lP = s0.alpha/M.bulk{1}.rate(1)*L0;  lR = L0/M.iwT(1).mu;  tauR = lR/cR;
fprintf('testLambXu2021: cR %.4f km/s, lR %.2f km, tau_R %.2f s, lP %.2f km\n', cR, lR, tauR, lP);
P = initializeParticlesLamb(M, lamb.PointSource('moment', eye(3), 1/L0), opts.N);
dt = 0.4*M.dslab/(2*sqrt(3));  T = opts.Ttau*tauR/Tu;  nst = ceil(T/dt);
zE = unique([0:1:10, 15:5:60, 70:10:140, lP, 200, 300, 500])/L0;   % depth bins (units)
zc = (zE(1:end-1) + zE(2:end))/2;  deep = zc >= lP/L0;
rec = zeros(0, 1 + 3*2);  tic                                      % [E_R, top P Sv Sh, deep P Sv Sh]
for it = 1:nst
    P = propagateParticleLamb(M, P, dt);
    if it > 0.7*nst && mod(it, 3) == 0
        b = P.alive & P.mode <= 2;  z = P.x(:, 3);  ib = discretize(z, zE);
        L = lambConventionMap(P.dir, P.perp, [0 0 1]);
        eP = P.E.*(P.mode == 1);  eV = P.E.*(P.mode == 2).*L.aSV.^2;  eH = P.E.*(P.mode == 2).*L.aSH.^2;
        top = b & ib == 1;  dp = b & ~isnan(ib);  dp(dp) = deep(ib(dp));
        rec(end+1, :) = [sum(P.E(P.alive & P.mode >= 10 & P.mode < 20)), ...
                         sum(eP(top)), sum(eV(top)), sum(eH(top)), sum(eP(dp)), sum(eV(dp)), sum(eH(dp))]; %#ok<AGROW>
    end
end
nb = 20;  B = floor(size(rec, 1)/nb);
bm = squeeze(mean(reshape(rec(1:nb*B, :), B, nb, []), 1));         % nb x 7
rat = [bm(:, 1)./bm(:, 2:4), bm(:, 6)./bm(:, 5), bm(:, 7)./bm(:, 5)];
m = mean(bm, 1);
r = [m(1)./m(2:4), m(6)/m(5), m(7)/m(5)];
se = std(rat, 0, 1)/sqrt(nb);
names = {'E_R/E_P (top 1 km)', 'E_R/E_Sv (top 1 km)', 'E_R/E_Sh (top 1 km)', 'E_Sv/E_P (z >= lP)', 'E_Sh/E_P (z >= lP)'};
fprintf('  %d particles, %d steps, %.0f tau_R  [%.0f s]\n', opts.N, nst, nst*dt*Tu/tauR, toc);
pass = true(1, 5);
for q = 1:5
    mis = r(q)/th(q) - 1;  tol = max(4*se(q)/th(q), 0.02);  pass(q) = abs(mis) <= tol;
    verdict = {'FAIL', 'PASS'};
    fprintf('  %-20s sim %7.3f +- %.3f | theory %7.3f | misfit %+6.2f %%  tol %.2f %%  %s\n', ...
            names{q}, r(q), se(q), th(q), 100*mis, 100*tol, verdict{1 + pass(q)});
end
nw = floor(size(rec, 1)/3);                                        % trend across the plateau
fprintf('  trend over the plateau (thirds, t/T = 0.70-0.80-0.90-1.00):\n');
for q = 1:3
    mw = mean(rec((q - 1)*nw + (1:nw), :), 1);
    rw = [mw(1)./mw(2:4), mw(6)/mw(5), mw(7)/mw(5)];
    fprintf('    third %d: misfits %s %%\n', q, sprintf('%+6.2f ', 100*(rw./th - 1)));
end
out = struct('ratio', r, 'se', se, 'theory', th, 'pass', pass, 'allPass', all(pass), 'lR', lR, 'tauR', tauR);
end
