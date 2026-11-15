function lambCylK1Obs(file, opts)
%LAMBCYLK1OBS  MATLAB production run of the homogeneous SEM cylinder, written in the /obs format of
%   cpp_rtmclib lamb_cyl_run (validacaoHomogeneo: SEM x RTE MATLAB x RTE C++).
%   lambCylK1Obs(file)   cylinder R 55 mm, h 230 mm, vp/vs 4814.4/2962.1, explosion (K1) 0.1 mm
%   below the top face, 500 kHz, no scattering; tEnd 630 (200 us) in steps dt = 1 (= T0).
%   Same grid as the C++ (dr = dz = lambda_S/12, clipped last cells). Difference: the particles are
%   observed at the END of each step (t = k dt), not at a random time in the bin.
%   /obs/P, /obs/S (nr x nz x nt), /obs/Rtop, /obs/Rbot (nr x nt), /obs/Rwall (nz x nt), /obs/tot
%   (5 x nt), /obs/t, /obs/r, /obs/z, and R, h, alpha, cR, N0, seed: densities per unit model volume
%   / area, energy unit = the K1 radiated power (as the C++).
%   opts.Emission 'k1' (default: Lamb emission K1) | 'far' (whole-space emission, Zoeppritz P/S
%   reflections only: no Rayleigh, no edge capture) | 'hybrid' ('far' body particles + the K1
%   Rayleigh particles, body energy scaled to keep the K1 total).
%   opts.Interference 'none' | 'cos' | 'sin2cos': body densities weighted, near their nearest face,
%   by the band-averaged surface-interference factor F = 1 + s Re(R G(2 k_z z)) (surface_interference_factor
%   closed forms; G = band average of e^{i w tau} with weights |S(w)|^2 w^4 of opts.Stf; SH: R = +1).
%   Weighted: a particle heading to its nearest face (its mode and slowness; S split SV/SH by its
%   polarisation) or leaving the face it last reflected on (the incident mode and slowness stored
%   at that reflection). /obs/tot stays unweighted.
%   opts.ExportCpp <model.h5>: write the model and these particles for cpp_rtmclib lamb_cyl_run
%   (lambExportCpp; plus /interf tables when Interference is set) and return without running.
%   Emission 'far' in C++: run lamb_cyl_run with edges = 0 (no edge capture, as M.noIW here).
arguments
    file (1,:) char
    opts.N (1,1) double = 1e5
    opts.dt (1,1) double = 1
    opts.tEnd (1,1) double = 630
    opts.seed (1,1) double = 1
    opts.Emission (1,:) char {mustBeMember(opts.Emission, {'k1', 'far', 'hybrid'})} = 'k1'
    opts.Interference (1,:) char {mustBeMember(opts.Interference, {'none', 'cos', 'sin2cos'})} = 'none'
    opts.Stf (1,:) char = '/Users/lac/Nextcloud/ArtigoManda/SEM/CasoHomogeneoEInicial/Homo/AmpTab.txt'
    opts.ExportCpp (1,:) char = ''
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
a = 4814.4/2962.1;  L0 = 2962.1/(2*pi*500e3);
M = LambModel(lamb.Interface(lamb.Medium(1, a, 1)), 1);
M.geom = struct('R', 0.055/L0, 'h', 0.23/L0);  M.edge = lambEdgeTable(a);
src = lamb.PointSource('moment', eye(3), 1e-4/L0);
P = initializeParticlesLamb(M, src, opts.N);
if ~strcmp(opts.Emission, 'k1')
    Mf = M;  Mf.dsrc = 0;                                            % whole-space (far) branch
    Pf = initializeParticlesLamb(Mf, src, opts.N);
    Wk = sum(P.E);  iw = P.mode >= 10;
    if strcmp(opts.Emission, 'far'), ER = 0;  M.noIW = true;  else, ER = sum(P.E(iw)); end
    Pf.E = Pf.E*(Wk - ER)/sum(Pf.E);
    if ER > 0, P = catParticles(Pf, P, find(iw)); else, P = Pf; end
end
P.face = ones(P.N, 1);
I = [];
if ~strcmp(opts.Interference, 'none')
    [P.rMode, P.rP, P.rFace] = deal(zeros(P.N, 1));
    I = interferenceTables(M, opts.Interference, opts.Stf, 2*max(M.geom.R, M.geom.h));
end
fprintf('lambCylK1Obs: emission %s, interference %s, %d particles\n', opts.Emission, opts.Interference, P.N);
if ~isempty(opts.ExportCpp)
    lambExportCpp(M, opts.ExportCpp, P);
    if ~isempty(I)
        x = opts.ExportCpp;  putH5(x, '/interf/variant', find(strcmp(I.variant, {'cos', 'sin2cos'})));
        putH5(x, '/interf/pP', I.p{1});  putH5(x, '/interf/RP_re', real(I.R{1}));  putH5(x, '/interf/RP_im', imag(I.R{1}));
        putH5(x, '/interf/pS', I.p{2});  putH5(x, '/interf/RS_re', real(I.R{2}));  putH5(x, '/interf/RS_im', imag(I.R{2}));
        putH5(x, '/interf/tau', I.tau);  putH5(x, '/interf/G_re', real(I.G));  putH5(x, '/interf/G_im', imag(I.G));
    end
    fprintf('lambCylK1Obs: exported %s for lamb_cyl_run\n', opts.ExportCpp);
    return
end
R = M.geom.R;  h = M.geom.h;  d = 2*pi/12;  nr = ceil(R/d - 1e-9);  nz = ceil(h/d - 1e-9);  nt = round(opts.tEnd/opts.dt);
re = min((0:nr)*d, R);  ze = min((0:nz)*d, h);
Vol = pi*(re(2:end).^2 - re(1:end-1).^2)'*diff(ze);  Ar = pi*(re(2:end).^2 - re(1:end-1).^2)';  Aw = 2*pi*R*diff(ze)';
[Pd, Sd] = deal(zeros(nr, nz, nt, 'single'));  [Rt, Rb] = deal(zeros(nr, nt));  Rw = zeros(nz, nt);  tot = zeros(5, nt);
t0 = tic;
for it = 1:nt
    P = propagateParticleCylinder(M, P, opts.dt);
    a1 = P.alive;  ir = min(floor(hypot(P.x(:, 1), P.x(:, 2))/d) + 1, nr);  iz = min(max(floor(P.x(:, 3)/d) + 1, 1), nz);
    wI = ones(P.N, 1);
    if ~isempty(I), b = find(a1 & P.mode <= 2);  wI(b) = interferenceWeight(I, M.geom, P, b); end
    for m = 1:2
        s = a1 & P.mode == m;
        H = accumarray([ir(s) iz(s)], P.E(s).*wI(s), [nr nz])./Vol;
        if m == 1, Pd(:, :, it) = H; else, Sd(:, :, it) = H; end
        tot(m, it) = sum(P.E(s));
    end
    iw = a1 & P.mode == 11;
    s = iw & P.face == 1;  Rt(:, it) = accumarray(ir(s), P.E(s), [nr 1])./Ar;  tot(3, it) = sum(P.E(s));
    s = iw & P.face == 2;  Rb(:, it) = accumarray(ir(s), P.E(s), [nr 1])./Ar;  tot(4, it) = sum(P.E(s));
    s = iw & P.face == 3;  Rw(:, it) = accumarray(iz(s), P.E(s), [nz 1])./Aw;  tot(5, it) = sum(P.E(s));
    if mod(it, 50) == 0, fprintf('  t %4.0f: P %.4g S %.4g R %.4g/%.4g/%.4g (sum %.5g)  [%.0f s]\n', it*opts.dt, tot(:, it), sum(tot(:, it)), toc(t0)); end
end
if isfile(file), delete(file); end
put = @(n, v) putH5(file, ['/obs/' n], v);
put('P', Pd);  put('S', Sd);  put('Rtop', single(Rt));  put('Rbot', single(Rb));  put('Rwall', single(Rw));  put('tot', tot);
put('t', (1:nt)*opts.dt);  put('r', ((1:nr) - 0.5)*d);  put('z', ((1:nz) - 0.5)*d);
put('R', R);  put('h', h);  put('alpha', a);  put('cR', M.iw(1).c);  put('N0', opts.N);  put('seed', opts.seed);  put('dtb', opts.dt);
fprintf('lambCylK1Obs: %d particles, %.0f s, written to %s\n', opts.N, toc(t0), file);
end

function P = catParticles(P, Q, rows)
% P plus rows of Q (fields with one row per particle)
n0 = P.N;
for f = fieldnames(P).'
    if strcmp(f{1}, 'N') || size(P.(f{1}), 1) ~= n0 || ~isfield(Q, f{1}), continue, end
    P.(f{1}) = [P.(f{1}); Q.(f{1})(rows, :)];
end
P.N = n0 + numel(rows);
end

function I = interferenceTables(M, variant, stf, tauMax)
% R(p) of the free surface per incident mode (P, SV; SH: +1) and the band function G(tau)
m = M.iface.lower;  I.variant = variant;  I.c = [m.alpha m.beta m.beta];
I.p = cell(1, 3);  I.R = cell(1, 3);
for c = 1:2
    p = linspace(0, 0.9999/I.c(c), 1024).';  o = ones(size(p));  z0 = 0*p;
    if c == 1, amp = struct('P0', o, 'S0', z0, 'C0', z0); else, amp = struct('P0', z0, 'S0', o, 'C0', z0); end
    x = M.iface.solve(amp, p, 1);                                   % omega = 1 (free surface: R(p) only)
    I.p{c} = p;  if c == 1, I.R{c} = x.A1; else, I.R{c} = x.B1; end
end
I.p{3} = I.p{2};  I.R{3} = ones(size(I.p{2}));
A = readmatrix(stf);  n = 2^16;  dtS = A(2, 1) - A(1, 1);
S = fft(A(:, 2), n);  S = S(1:n/2 + 1);  f = (0:n/2).'/(n*dtS);
w = abs(S).^2.*f.^4;  w = w/sum(w);  k = w > 1e-6;  w = w(k)/sum(w(k));
om = f(k)/(M.omega*5e5);                                            % omega / omega0 (omega0 = 500 kHz)
I.tau = linspace(0, tauMax, 20000).';  I.G = zeros(size(I.tau));
for j = 1:numel(om), I.G = I.G + w(j)*exp(1i*om(j)*I.tau); end
end

function F = interfF(I, md, p, z)
% band-averaged F of incident mode md (1 P, 2 SV, 3 SH) at slowness p, distance z to the face
c = I.c(md).';  c = c(:);  F = ones(size(z));
for q = 1:3
    k = md == q;  if ~any(k), continue, end
    R = interp1(I.p{q}, I.R{q}, min(p(k), I.p{q}(end)), 'linear', 'extrap');
    kz = sqrt(max(1./c(k).^2 - p(k).^2, 0));
    G = interp1(I.tau, I.G, 2*z(k).*kz, 'linear', 0);
    osc = real(R.*G);
    if strcmp(I.variant, 'sin2cos'), osc = (p(k).*c(k)).^2.*osc; end
    F(k) = 1 + osc;
end
end

function w = interferenceWeight(I, G, P, b)
x = P.x(b, :);  d = P.dir(b, :);  r = max(hypot(x(:, 1), x(:, 2)), 1e-12);
[z, f] = min([x(:, 3), G.h - x(:, 3), G.R - r], [], 2);  z = max(z, 0);
n = zeros(numel(b), 3);  n(f == 1, 3) = 1;  n(f == 2, 3) = -1;  l = f == 3;
n(l, 1:2) = -x(l, 1:2)./r(l);                                        % inward normals
cn = sum(d.*n, 2);  w = ones(numel(b), 1);
q = cn >= 0 & P.rFace(b) == f & P.rMode(b) > 0;                      % leaving the face it reflected on
w(q) = interfF(I, P.rMode(b(q)), P.rP(b(q)), z(q));
t = find(cn < 0);                                                    % heading to it
if isempty(t), return, end
md = P.mode(b(t));  c = I.c(md).';  c = c(:);
p = sqrt(max(1 - cn(t).^2, 0))./c;
tp = md == 1;  w(t(tp)) = interfF(I, ones(nnz(tp), 1), p(tp), z(t(tp)));
ts = find(md == 2);
if ~isempty(ts)
    L = lambConventionMap(d(t(ts), :), P.perp(b(t(ts)), :), n(t(ts), :));
    a2 = L.aSV.^2;  e = ones(numel(ts), 1);
    w(t(ts)) = a2.*interfF(I, 2*e, p(ts), z(t(ts))) + (1 - a2).*interfF(I, 3*e, p(ts), z(t(ts)));
end
end

function putH5(file, name, v)
h5create(file, name, size(v), 'Datatype', class(v));  h5write(file, name, v);
end
