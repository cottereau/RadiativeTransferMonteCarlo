function res = testLambCylinderEquilibrium(opts)
%TESTLAMBCYLINDEREQUILIBRIUM  Equilibrium invariance in a closed free cylinder (no scattering).
%   res = testLambCylinderEquilibrium()                 (R = 3, h = 6 lambda_S, 3e4 particles, Born mixing mfp 2)
%   Known limitation: P share of the body +2 % at R = 3 (+0.75 % at R = 6, ~1/R) from the
%   P <-> Rayleigh coupling at the curved edge (straight-edge model); its 3 sigma check fails and
%   is reported in res.expectedFailure.
%
%   Start: equipartition (body uniform and isotropic, P : S = 1/alpha^3 : 2/beta^3; Rayleigh
%   uniform on the three faces, isotropic in their planes, E_R/E_body = pi A/(omega cR^2 V Sigma),
%   Sigma = 1/alpha^3 + 2/beta^3). Only the faces (Zoeppritz) and the edges (M.edge, both ways)
%   act (optionally whole-space Born mixing of the body waves, 'mfp'), so the state must stay put. Criteria (fixed before the first run), over t in [tEnd/3, tEnd]
%   with 10 batch means:
%     energy conserved to 1e-12;  Rayleigh share, lateral/flat Rayleigh ratio (area ratio) and
%     P share of the body each within 3 sigma and 3 % of theory;  edge conversion energy
%     Rayleigh -> body vs body -> Rayleigh within 3 sigma (Poisson on the event counts).
arguments
    opts.R (1,1) double = 3
    opts.h (1,1) double = 6
    opts.N (1,1) double = 3e4
    opts.dt (1,1) double = 2
    opts.tEnd (1,1) double = 600
    opts.seed (1,1) double = 3
    opts.edges (1,1) logical = true          % false: edges only transmit (diagnostic)
    opts.edgeMask (1,2) double = [1 1]       % diagnostic: keep the edge P / S channels (0: moved to T)
    opts.mfp (1,1) double = 2                % S mean free path (lambda_S) of whole-space Born mixing (Inf: none;
                                             % without it the billiard keeps memory and the batch errors fail)
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
vp = 4814/2962;  s0 = lamb.Medium(1, vp, 1);
M = LambModel(lamb.Interface(s0), 1);
lam = 2*pi;  R = opts.R*lam;  h = opts.h*lam;
M.geom = struct('R', R, 'h', h);  M.edge = lambEdgeTable(vp);
if isfinite(opts.mfp)                                              % body mixing only: no slab, no K3, so
    het = struct('n', 1, 'V', 10, 'drho', 0.3, 'dlam', 0, 'dmu', 0.3);   % the edges stay the only R <-> body path
    B = lambBulkScatter('totals', s0, het, 1);  het.n = 1/(opts.mfp*lam*sum(B.sigma(2, :)));
    M = lambScatteringModel(M, het, struct(), 'dslab', 0);  M.iwT(1).mu = 0;  M.cancel = [];
end
for c = find(opts.edgeMask == 0)                                   % diagnostic channel masks
    f = 'PS';  M.edge.T = M.edge.T + M.edge.(f(c));  M.edge.(f(c))(:) = 0;  M.edge.(['p' f(c)])(:) = 0;
end
if ~opts.edges, M.edge.T(:) = 1;  M.edge.R(:) = 0;  M.edge.P(:) = 0;  M.edge.S(:) = 0;  M.edge.pP(:) = 0;  M.edge.pS(:) = 0; end
cR = M.iw(1).c;  w = M.omega;
A = 2*pi*R^2 + 2*pi*R*h;  V = pi*R^2*h;  Sig = 1/vp^3 + 2;
sh = [V/vp^3, 2*V, pi*A/(w*cR^2)];  sh = sh/sum(sh);              % P, S, Rayleigh (mode counts)
N = opts.N;  n = round(N*sh);  N = sum(n);
P.x = zeros(N, 3);  P.dir = zeros(N, 3);  P.perp = zeros(N, 3);
P.mode = [ones(n(1), 1); 2*ones(n(2), 1); 11*ones(n(3), 1)];  P.side = ones(N, 1);
P.t = zeros(N, 1);  P.E = ones(N, 1)/N;  P.alive = true(N, 1);  P.face = ones(N, 1);  P.N = N;
b = 1:n(1) + n(2);  nb = numel(b);
rr = R*sqrt(rand(nb, 1));  ph = 2*pi*rand(nb, 1);
P.x(b, :) = [rr.*cos(ph), rr.*sin(ph), h*rand(nb, 1)];
d = randn(nb, 3);  P.dir(b, :) = d./vecnorm(d, 2, 2);
p = cross(P.dir(b, :), randn(nb, 3), 2);  P.perp(b, :) = p./vecnorm(p, 2, 2);
s = n(1) + n(2) + (1:n(3));  u = rand(n(3), 1)*A;  al = 2*pi*rand(n(3), 1);
fl = u < 2*pi*R^2;  lat = ~fl;
k = s(fl);  rr = R*sqrt(rand(nnz(fl), 1));  ph = 2*pi*rand(nnz(fl), 1);  top = rand(nnz(fl), 1) < 0.5;
P.x(k, :) = [rr.*cos(ph), rr.*sin(ph), h*~top];  P.face(k) = 1 + ~top;
P.dir(k, :) = [cos(al(fl)), sin(al(fl)), zeros(nnz(fl), 1)];  P.perp(k, :) = [zeros(nnz(fl), 2), 1 - 2*~top];
k = s(lat);  ph = 2*pi*rand(nnz(lat), 1);  z = h*rand(nnz(lat), 1);  a2 = al(lat);
e1 = [-sin(ph), cos(ph), zeros(nnz(lat), 1)];
P.x(k, :) = [R*cos(ph), R*sin(ph), z];  P.face(k) = 3;
P.dir(k, :) = cos(a2).*e1 + sin(a2).*[0 0 1];  P.perp(k, :) = -[cos(ph), sin(ph), zeros(nnz(lat), 1)];
P.edgeLog = [0 0];
fprintf('cylinder R %g, h %g lambda_S: theory shares P %.4f S %.4f Rayleigh %.4f; Rayleigh lateral/flat %.3f\n', ...
        opts.R, opts.h, sh, 2*pi*R*h/(2*pi*R^2));
nt = round(opts.tEnd/opts.dt);  rec = zeros(nt, 5);  E0 = sum(P.E);  t0 = tic;
cnt = zeros(nt, 2);
for it = 1:nt
    L0 = P.edgeLog;
    P = propagateParticleCylinder(M, P, opts.dt);
    a = P.alive;  Et = sum(P.E(a));
    rec(it, :) = [sum(P.E(a & P.mode == 1)), sum(P.E(a & P.mode == 2)), sum(P.E(a & P.mode == 11)), ...
                  sum(P.E(a & P.mode == 11 & P.face == 3)), Et]/Et;
    cnt(it, :) = (P.edgeLog - L0)*N;                               % events (unit-energy particles)
    if mod(it, 30) == 0, fprintf('  t %5.0f: P %.4f S %.4f R %.4f  [%.0f s]\n', it*opts.dt, rec(it, 1:3), toc(t0)); end
end
res.cons = abs(sum(P.E)/E0 - 1);
use = round(nt/3) + 1:nt;  nbat = 10;  B = reshape(rec(use(1:floor(numel(use)/nbat)*nbat), :), [], nbat, 5);
mb = squeeze(mean(B, 1));  m = mean(mb, 1);  se = std(mb, 0, 1)/sqrt(nbat);
latFlat = mb(:, 4)./(mb(:, 3) - mb(:, 4));  lf = mean(latFlat);  lfse = std(latFlat)/sqrt(nbat);
th = [sh(1)/(sh(1) + sh(2)), sh(3), 2*pi*R*h/(2*pi*R^2)];
val = [m(1)/(m(1) + m(2)), m(3), lf];  sev = [se(1)/(m(1) + m(2)), se(3), lfse];
names = {'P share of body', 'Rayleigh share', 'Rayleigh lateral/flat'};
res.pass = res.cons < 1e-12;
fprintf('energy conservation %.1e\n', res.cons);
for q = 1:3
    z = (val(q) - th(q))/max(sev(q), eps);  rel = val(q)/th(q) - 1;
    ok = abs(z) < 3 && abs(rel) < 0.03;  res.pass = res.pass && ok;
    fprintf('%-22s %.4f +- %.4f  theory %.4f  (%+.2f %%, %+.1f sigma)  %s\n', names{q}, val(q), sev(q), th(q), 100*rel, z, pf(ok));
end
c = sum(cnt(use, :), 1);  z = (c(1) - c(2))/sqrt(sum(c));  ok = abs(z) < 3;  res.pass = res.pass && ok;
fprintf('edge conversions over the window: Rayleigh -> body %d, body -> Rayleigh %d (%+.1f sigma)  %s\n', round(c), z, pf(ok));
fprintf('testLambCylinderEquilibrium: %s\n', pf(res.pass));
res.expectedFailure = ['P share of the body ~1/R above theory: P <-> Rayleigh coupling at the ' ...
                       'curved edge is modelled with straight-edge coefficients.'];
res.rec = rec;  res.cnt = cnt;
end

function s = pf(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end
