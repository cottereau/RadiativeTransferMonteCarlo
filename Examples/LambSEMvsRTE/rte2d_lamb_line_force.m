function out = rte2d_lamb_line_force(depthLambda, opts)
%RTE2D_LAMB_LINE_FORCE  2D Monte Carlo RTE equivalent of sem_lamb_ricker_2d: vertical LINE
%   force at z_s = depthLambda*lambda_S below a free surface (granite, Ricker f0 = 500 Hz),
%   homogeneous half-space (no scattering: emission + ballistic transport).
%
%   out = rte2d_lamb_line_force(depthLambda)
%   out = rte2d_lamb_line_force(depthLambda, opts)
%
%   Frequency composition: monochromatic
%   emission at opts.Nf frequencies in opts.fRange*f0, each run with N_j particles,
%   N_j ~ |S(w_j)|^2 W_tot(w_j) (the work of the source at w_j: Ricker spectrum times the power
%   of a unit line force, lamb.energyPartition2D). Every particle carries the same energy.
%
%   Emission, as the 3D code (initializeParticlesLamb), switched at z_s = opts.dsrcLambda*lambda_S:
%   - near (depthLambda < dsrcLambda): 2D Lamb emission from lamb.energyPartition2D at w_j.
%     Channel P / SV / Rayleigh with probability W_c/W_tot; body directions from the quadrature
%     nodes (horizontal wavenumber k, side phi = 0 or pi) with probability dW; the pattern
%     already holds the coherent surface reflection, so body particles leave the source
%     heading DOWN. Rayleigh particles start on the surface above the source, toward +-x
%     with probability Wphi.
%   - far: whole-space line-force emission (P with probability (1/vp^2)/(1/vp^2 + 1/vs^2),
%     angle density cos^2 (P) or sin^2 (S) from the vertical); up-going particles reflect on
%     the free surface with the plane-wave energy coefficients lamb.energy.rtCoefficients
%     (P -> P/SV, SV -> SV/P, Snell). No Rayleigh in this regime (as in 3D).
%   opts.Emission = 'auto' (the switch above), 'near', 'far' or 'hybrid': image-source picture
%   at any depth -- direct waves from the source and surface reflections (Zoeppritz, so
%   they travel as if from the image at -z_s), i.e. the far emission, plus Rayleigh
%   particles with the theory share W_R/W_tot at each frequency (their depths drawn from the
%   mode's energy-density profile, interface_wave_profile), taken out of the body
%   particles so the total stays 1. Loses the coherent direct/reflected interference
%   (body P/S split of an incoherent sum), keeps the positions of the reflected fronts.
%   opts.Emission = 'hybrid+I' / 'hybrid+Ic' / 'hybrid+Is' (free surface only; exact, 1 + R cos,
%   1 + R sin^2 cos -- see surface_interference_factor; '+IcN' / '+IsN': the same normalised by
%   2/(1 + |R|^2)): the hybrid emission with the coherent
%   surface-interference correction in the energy density estimate -- each particle that meets
%   the surface (before and after the reflection) is weighted by the exact coherent/incoherent
%   energy ratio F(z; incident mode, slowness, its frequency) of surface_interference_factor
%   (the elastic version of the acoustic boundary amplification factor). Energy fractions are
%   unchanged; only where the energy is drawn near the surface.
%   Emission times: t0 + tau, tau drawn from the Ricker energy envelope |r(tau)|^2
%   (t0 = 1.5/f0, the SEM's Ricker peak), so the fronts have the pulse's width.
%
%   Outputs in opts.OutDir (default /Volumes/Data/RTELamb/SEMvsRTE):
%     RTE2D_Lamb_<d>lambda.gif / _2x2.gif   energy density on the SEM physical domain, at
%                                           opts.GifFrames times in [0, opts.tEnd]
%   out: .eta (MC, final mode at tEnd: P, S, R), .etaTheory (band average of
%        energyPartition2D on the same frequency nodes), .regime, .Nf, .N, .frames (density
%        per frame, 1/m^2 = energy fraction per unit area), .tFrames, .xEdges, .zEdges
%   opts.tFrames: frame times instead of GifFrames equally spaced; opts.WriteGif = false: no GIF.
%   opts.ExportFile: also write the emitted particles (before any reflection), the homogeneous model
%   and the frame grid for the C++ engine (cpp_rtmclib lamb2d_run), see exportCpp2d.
%   opts.Interface = 'none': full space (far emission, no surface; sem_lamb_ricker_2d TopPML), tag RTE2D_Full_*.
if nargin < 2, opts = struct; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'lamb'));
addpath(fullfile(here, '..', 'InterfaceCoefficientsLamb'));              % writeSpaceGif(2x2)
def = struct('f0', 500, 'N', 200000, 'Nf', 16, 'fRange', [0.1 2.5], 'dsrcLambda', 3, ...
    'halfWidth', 120, 'depth', 110, 'bins', [120 55], 'tEnd', 0.05, 'GifFrames', 60, ...
    'GifResolution', 72, 'GifClip', 0.999, 'tFrames', [], 'WriteGif', true, 'Emission', 'auto', ...
    'Interface', 'free', 'height', 60, 'OutDir', '/Volumes/Data/RTELamb/SEMvsRTE', 'Seed', 1, 'ExportFile', '');
if any(strcmp(opts.Interface, {'solid-solid', 'solid-fluid'}))   % sem_stoneley_ricker_2d domains
    if strcmp(opts.Interface, 'solid-solid')
        dd = struct('depth', 80, 'bins', [120 70], 'OutDir', '/Volumes/Data/RTELamb/SEMvsRTE_solidsolid');
    else
        dd = struct('depth', 52.5, 'height', 21, 'halfWidth', 52.5, 'bins', [105 74], 'tEnd', 0.06, ...
            'OutDir', '/Volumes/Data/RTELamb/SEMvsRTE_solidfluid');
    end
    for g = fieldnames(dd).'
        if ~isfield(opts, g{1}) || isempty(opts.(g{1})), def.(g{1}) = dd.(g{1}); end
    end
end
for f = fieldnames(def).'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = def.(f{1}); end
end
rng(opts.Seed);
switch opts.Interface
    case {'free', 'none'}                                % granite, as sem_lamb_ricker_2d
        sp = [5500 3200 NaN NaN];
        iface = lamb.Interface(lamb.Medium(2700, sp(1), sp(2)));
        name = 'Lamb';  zTop = 0;
        if strcmp(opts.Interface, 'none'), name = 'Full'; end    % full space (SEM TopPML): no surface
    case 'solid-solid'                                   % Al / Au, as sem_stoneley_ricker_2d
        sp = [6420 3040 5220 2890];
        iface = lamb.Interface(lamb.Medium(2700, sp(1), sp(2)), lamb.Medium(19300, sp(3), sp(4)));
        name = 'Stoneley';  zTop = -opts.height;
    case 'solid-fluid'                                   % soft rock / water, as the solid-fluid case of testInterfacePointSourceLamb
        sp = [2200 1100 1500 NaN];
        iface = lamb.Interface(lamb.Medium(2400, sp(1), sp(2)), lamb.Medium(1000, sp(3)));
        name = 'Scholte';  zTop = -opts.height;
end
if strcmp(opts.Interface, 'none'), opts.Emission = 'far'; end   % whole-space emission, no reflection
assert(strcmp(opts.Interface, 'free') || ~any(strcmp(opts.Emission, {'near', 'auto'})), ...
    'two media: only the far / hybrid emission is implemented');
vp = sp(1);  vs = sp(2);
lambdaS = vs/opts.f0;  zs = depthLambda*lambdaS;  t0 = 1.5/opts.f0;
src = lamb.PointSource('force', [0 0 1], zs);
regime = opts.Emission;
surfInt = contains(regime, '+I');
intVariant = 'exact';                                    % +I exact, +Ic 1+R cos, +Is 1+R sin^2 cos
if endsWith(regime, '+Ic'), intVariant = 'cos'; elseif endsWith(regime, '+Is'), intVariant = 'sin2cos';
elseif endsWith(regime, '+IcN'), intVariant = 'cosN'; elseif endsWith(regime, '+IsN'), intVariant = 'sin2cosN';
elseif endsWith(regime, '+Ip'), intVariant = 'exactProp'; end
Lcut = [];                                                % '+Ik0.5': evanescent cut at 0.5 lambda_S(f0)
tk = regexp(regime, '\+Ik([\d.]+)$', 'tokens', 'once');
if ~isempty(tk), intVariant = 'exactCut';  Lcut = str2double(tk{1}); end
if surfInt
    regime = extractBefore(regime, '+I');
    assert(strcmp(opts.Interface, 'free'), 'surface interference correction: free surface only');
end
if strcmp(regime, 'auto')
    regime = 'far';  if depthLambda < opts.dsrcLambda, regime = 'near'; end
end
tag = sprintf('RTE2D_%s_%glambda', name, depthLambda);
if ~strcmp(opts.Emission, 'auto'), tag = [tag '_' regime]; end
if surfInt, tag = [tag '_interference_' intVariant]; end
if ~isempty(Lcut), Lcut = Lcut*vs/opts.f0; end           % in metres
fprintf('\n=== %s: z_s = %.1f m, %s-field emission ===\n', tag, zs, regime);

% --- frequency nodes and source-work weights ------------------------------------------------
f = linspace(opts.fRange(1), opts.fRange(2), opts.Nf)*opts.f0;
chans = {'P1', 'SV1'};
if strcmp(opts.Interface, 'solid-solid'), chans = {'P1', 'SV1', 'P2', 'SV2'}; end
if strcmp(opts.Interface, 'solid-fluid'), chans = {'P1', 'SV1', 'Pf'}; end       % Pf reported as P2
EP = cell(1, opts.Nf);  Wc = zeros(numel(chans) + 1, opts.Nf);
for j = 1:opts.Nf
    EP{j} = lamb.energyPartition2D(iface, src, 2*pi*f(j));
    Wc(:, j) = [cellfun(@(c) EP{j}.W.body.(c), chans).'; EP{j}.W.ifTotal];
end
q = f.^4.*exp(-2*(f/opts.f0).^2).*sum(Wc, 1);            % |S|^2 W_tot (uniform df)
Nj = diff(round([0 cumsum(q)/sum(q)]*opts.N));
etaTheory = sum(Wc.*(q./sum(Wc, 1)), 2)/sum(q);

% --- emission -------------------------------------------------------------------------------
P = struct('mode', [], 'x0', [], 'z0', [], 'd0', [], 'c0', [], 'tR', [], 'xR', [], ...
    'mode1', [], 'd1', [], 'c1', [], 'j', [], 'p', []);
for j = 1:opts.Nf
    if Nj(j) == 0, continue, end
    switch regime
        case 'near',   Q = emitNear(EP{j}, Nj(j), zs, vp, vs);
        case 'far',    Q = emitFar(iface, 2*pi*f(j), Nj(j), zs, sp, strcmp(opts.Interface, 'none'));
        case 'hybrid', Q = emitHybrid(EP{j}, iface, 2*pi*f(j), Nj(j), zs, sp);
    end
    Q.j(:) = j;                                          % frequency node of each particle
    for g = fieldnames(P).', P.(g{1}) = [P.(g{1}); Q.(g{1})]; end
end
N = numel(P.mode);
P.te = t0 + rickerDelays(N, opts.f0);
fin = P.mode1;                                           % 1 P1, 2 SV1, 3 P2, 4 SV2, 10 interface
codes = [1 2 3 4];  lab = {'P', 'S', 'P2', 'S2'};
eta = struct();  th = struct();
for c = 1:numel(chans), eta.(lab{c}) = mean(fin == codes(c));  th.(lab{c}) = etaTheory(c); end
eta.R = mean(fin == 10);  th.R = etaTheory(end);
out = struct('tag', tag, 'zs', zs, 'regime', regime, 'N', N, 'Nf', opts.Nf, 'eta', eta, 'etaTheory', th);
fprintf('    MC     %s  (N = %d, %d frequencies)\n', fmtEta(eta), N, opts.Nf);
fprintf('    theory %s  (same nodes and weights)\n', fmtEta(th));

% --- energy density frames on the SEM physical domain -------------------------------------
xEdges = linspace(-opts.halfWidth, opts.halfWidth, opts.bins(1) + 1);
zEdges = linspace(zTop, opts.depth, opts.bins(2) + 1);
area = diff(xEdges(1:2))*diff(zEdges(1:2));
tF = linspace(0, opts.tEnd, opts.GifFrames);
if ~isempty(opts.tFrames), tF = opts.tFrames; end
frames = cell(1, numel(tF));
if ~isempty(opts.ExportFile)
    iv = 0;  if surfInt, iv = find(strcmp(intVariant, {'cos', 'sin2cos'})); end
    assert(~surfInt || ~isempty(iv), 'ExportFile: the C++ has the cos / sin2cos interference only');
    exportCpp2d(opts.ExportFile, P, sp, opts.f0, tF, xEdges, zEdges, opts.Interface, f(P.j(:))/opts.f0, iv);
end
if surfInt                                               % F tables: frequency node x incident mode
    zcB = (zEdges(1:end-1) + zEdges(2:end))/2;
    np = 256;  pg = {linspace(0, 0.9999/vp, np).', linspace(0, 0.9999/vs, np).'};
    Ftab = cell(opts.Nf, 2);  mn = {'P', 'SV'};
    for j = 1:opts.Nf
        for c = 1:2, Ftab{j, c} = surface_interference_factor(iface, mn{c}, pg{c}, 2*pi*f(j), zcB, intVariant, Lcut); end
    end
end
for i = 1:numel(tF)
    [x, z, m, kept] = positions(P, tF(i) - P.te);
    w = ones(size(x));
    if surfInt
        sel = find(kept);                                % surface-reflected pairs only
        hit = isfinite(P.tR(sel)) & P.mode(sel) <= 2;
        iz = discretize(z, zEdges);
        for c = 1:2
            h = find(hit & P.mode(sel) == c & ~isnan(iz));
            if isempty(h), continue, end
            ip = min(np, max(1, round(P.p(sel(h))/pg{c}(end)*(np - 1)) + 1));
            jj = P.j(sel(h));
            for j = unique(jj).'
                b = h(jj == j);
                Fj = Ftab{j, c};
                w(b) = Fj(sub2ind(size(Fj), ip(jj == j), iz(b)));
            end
        end
    end
    isP = m == 1 | m == 3;  isS = m == 2 | m == 4;  isI = m == 10;
    frames{i} = struct('P', bin2(x(isP), z(isP), xEdges, zEdges, w(isP))/(N*area), ...
                       'SV', bin2(x(isS), z(isS), xEdges, zEdges, w(isS))/(N*area), ...
                       'iw', reshape(bin2(x(isI), z(isI), xEdges, zEdges, w(isI))/(N*area), [1 opts.bins]));
end
out.frames = frames;  out.tFrames = tF;  out.xEdges = xEdges;  out.zEdges = zEdges;
if ~opts.WriteGif, return, end
ttl = sprintf('%s (%s field), z_s = %.1f m, energy density', tag, regime, zs);
g = struct('clip', opts.GifClip, 'reverseZ', true);
writeSpaceGif(fullfile(opts.OutDir, [tag '.gif']), frames, tF, xEdges, zEdges, 1, ttl, opts.GifResolution, 0, g);
g.panels = 4;  writeSpaceGif(fullfile(opts.OutDir, [tag '_2x2.gif']), frames, tF, xEdges, zEdges, 1, ttl, opts.GifResolution, 0, g);
end

% ===========================================================================================
function Q = emitNear(EP, n, zs, vp, vs)
W = [EP.W.body.P1, EP.W.body.SV1, EP.W.ifTotal];
ch = sum(rand(n, 1) > cumsum(W)/sum(W), 2) + 1;           % 1 P, 2 SV, 3 Rayleigh
Q = blank(n);
names = {'P1', 'SV1'};  speeds = [vp vs];
for c = 1:2
    idx = find(ch == c);  if isempty(idx), continue, end
    nd = EP.nodes.(names{c});  w = nd.dW(:);
    pick = sum(rand(numel(idx), 1) > cumsum(w).'/sum(w), 2) + 1;
    [ik, side] = ind2sub(size(nd.dW), pick);
    s = nd.k(ik)*speeds(c)/EP.omega;                        % sin(angle from vertical)
    sgn = 3 - 2*side;                                       % phi = 0 -> +x, pi -> -x
    Q.mode(idx) = c;  Q.mode1(idx) = c;
    Q.x0(idx) = 0;  Q.z0(idx) = zs;
    Q.d0(idx, :) = [sgn(:).*s(:), sqrt(1 - s(:).^2)];   Q.d1(idx, :) = Q.d0(idx, :);
    Q.c0(idx) = speeds(c);  Q.c1(idx) = speeds(c);
end
idx = find(ch == 3);
if ~isempty(idx)
    Wi = EP.W.interface(1);
    sgn = 1 - 2*(rand(numel(idx), 1) > Wi.Wphi(1)/sum(Wi.Wphi));
    Q.mode(idx) = 10;  Q.mode1(idx) = 10;  Q.x0(idx) = 0;  Q.z0(idx) = 0;
    Q.d0(idx, :) = [sgn, zeros(numel(idx), 1)];  Q.d1(idx, :) = Q.d0(idx, :);
    Q.c0(idx) = Wi.c;  Q.c1(idx) = Wi.c;
end
end

function Q = emitHybrid(EP, iface, omega, n, zs, sp)
% image-source body emission (emitFar) + the theory interface-wave share as interface particles
nR = sum(rand(n, 1) < EP.W.ifTotal/EP.W.total);
Q = emitFar(iface, omega, n - nR, zs, sp);
if nR == 0, return, end
Wi = EP.W.interface(1);
R = blank(nR);
sgn = 1 - 2*(rand(nR, 1) > Wi.Wphi(1)/sum(Wi.Wphi));
R.mode(:) = 10;  R.mode1(:) = 10;
% depth of each interface-wave particle drawn from the mode's energy density profile
% (interface_wave_profile) instead of z = 0: the wave spreads over ~ one wavelength
lamIW = 2*pi*Wi.c/omega;
zg = linspace(-4*lamIW, 4*lamIW, 1601);
cdf = cumsum(interface_wave_profile(iface, omega, zg));  cdf = cdf/cdf(end);
[cdf, iu] = unique(cdf);
R.z0 = interp1(cdf, zg(iu), rand(nR, 1), 'linear', 0);
R.d0 = [sgn, zeros(nR, 1)];  R.d1 = R.d0;  R.c0(:) = Wi.c;  R.c1(:) = Wi.c;
for g = fieldnames(Q).', Q.(g{1}) = [Q.(g{1}); R.(g{1})]; end
end

function Q = emitFar(iface, omega, n, zs, sp, full)
% whole-space emission in medium 1; up-going particles meet z = 0 once and leave as P1 / SV1
% (reflected, down) or, for a solid-solid interface, P2 / SV2 (transmitted, up), drawn from the
% plane-wave energy coefficients
vp = sp(1);  vs = sp(2);
Q = blank(n);
pP = (1/vp^2)/(1/vp^2 + 1/vs^2);
isP = rand(n, 1) < pP;
th = zeros(n, 1);                                           % angle from +z (down)
for c = [true false]
    idx = find(isP == c);
    th(idx) = sampleAngle(numel(idx), c);
end
d = [sin(th), cos(th)];
Q.mode = 2 - isP;  Q.mode1 = Q.mode;
Q.x0(:) = 0;  Q.z0(:) = zs;  Q.d0 = d;  Q.d1 = d;
Q.c0 = vs + (vp - vs)*isP;  Q.c1 = Q.c0;
up = find(d(:, 2) < 0);
if nargin > 5 && full, return, end                          % full space: no surface, tR stays inf
for c = [1 2]
    idx = up(Q.mode(up) == c);  if isempty(idx), continue, end
    p = abs(d(idx, 1))./Q.c0(idx);                          % horizontal slowness
    names = {'P1', 'SV1'};
    rt = lamb.energy.rtCoefficients(iface, names{c}, p, omega);
    out = {'P1', 'SV1', 'P2', 'SV2'};  e = zeros(numel(idx), 4);
    for o = 1:4, if isfield(rt, out{o}), e(:, o) = rt.(out{o}); end, end
    if isfield(rt, 'Pf'), e(:, 3) = rt.Pf; end                       % fluid: transmitted P
    k = sum(rand(numel(idx), 1) > cumsum(e, 2)./sum(e, 2), 2) + 1;   % outgoing wave 1..4
    c1 = sp(k).';  c1 = c1(:);
    sx = sign(d(idx, 1)).*p.*c1;
    Q.tR(idx) = zs./(Q.c0(idx).*abs(d(idx, 2)));
    Q.xR(idx) = d(idx, 1).*Q.c0(idx).*Q.tR(idx);
    Q.mode1(idx) = k;  Q.c1(idx) = c1;  Q.p(idx) = p;
    Q.d1(idx, :) = [sx, (1 - 2*(k > 2)).*sqrt(1 - sx.^2)];     % transmitted go up (z < 0)
end
end

function th = sampleAngle(n, isP)
% density cos^2(th) (P) or sin^2(th) (S) on [0, 2 pi), by rejection
th = zeros(n, 1);  todo = (1:n).';
while ~isempty(todo)
    a = 2*pi*rand(numel(todo), 1);
    if isP, g = cos(a).^2; else, g = sin(a).^2; end
    ok = rand(numel(todo), 1) < g;
    th(todo(ok)) = a(ok);  todo = todo(~ok);
end
end

function Q = blank(n)
Q = struct('mode', zeros(n, 1), 'x0', zeros(n, 1), 'z0', zeros(n, 1), 'd0', zeros(n, 2), ...
    'c0', zeros(n, 1), 'tR', inf(n, 1), 'xR', zeros(n, 1), 'mode1', zeros(n, 1), ...
    'd1', zeros(n, 2), 'c1', zeros(n, 1), 'j', zeros(n, 1), 'p', nan(n, 1));
end

function [x, z, m, k] = positions(P, tau)
% ponytail: closed-form ballistic flight with at most one free-surface reflection -- enough
% for a homogeneous half-space; a scattering medium needs the event-by-event transport
% tau: time since emission, one per particle; not yet emitted (tau < 0) are dropped
before = tau < P.tR;
x = P.x0 + P.c0.*tau.*P.d0(:, 1);  z = P.z0 + P.c0.*tau.*P.d0(:, 2);  m = P.mode;
a = ~before;
x(a) = P.xR(a) + P.c1(a).*(tau(a) - P.tR(a)).*P.d1(a, 1);
z(a) = P.c1(a).*(tau(a) - P.tR(a)).*P.d1(a, 2);
m(a) = P.mode1(a);
k = tau >= 0;  x = x(k);  z = z(k);  m = m(k);
end

function tau = rickerDelays(n, f0)
% delays from the Ricker energy envelope |r(tau)|^2, r = (1 - 2a) e^{-a}, a = (pi f0 tau)^2
tg = linspace(-1.5, 1.5, 2001)/f0;  a = (pi*f0*tg).^2;
c = cumsum(((1 - 2*a).*exp(-a)).^2);  c = (c - c(1))/(c(end) - c(1));
[c, iu] = unique(c);
tau = interp1(c, tg(iu), rand(n, 1));
end

function H = bin2(x, z, xEdges, zEdges, w)
% (weighted) counts on the (x, z) grid, nx-by-nz; Rayleigh particles at z = 0 land in the
% first z bin
H = zeros(numel(xEdges) - 1, numel(zEdges) - 1);
if isempty(x), return, end                               % no particle of this kind
ix = discretize(x(:), xEdges);  iz = discretize(z(:), zEdges);  w = w(:);
ok = ~isnan(ix) & ~isnan(iz);
if any(ok), H = accumarray([ix(ok) iz(ok)], w(ok), size(H)); end
end

function s = fmtEta(e)
s = strjoin(cellfun(@(f) sprintf('%s %.4f', f, e.(f)), fieldnames(e).', 'UniformOutput', false), '  ');
end

function exportCpp2d(file, P, sp, f0, tF, xEdges, zEdges, iface, w, iv)
% Particles of the 2D emission for cpp_rtmclib/src/lamb2d_run.cpp: in-plane rays of the 3D engine
% (free surface only). Physical units here; the model (lambExportCpp) is in units beta = omega0 = 1,
% so L0 = vs/omega0 and T0 = 1/omega0 convert. Interface waves (mode 10) keep their drawn depth z0
% for the binning. /P2d/full = 1: no surface (full space, the C++ moves the surface far away).
assert(any(strcmp(iface, {'free', 'none'})), 'exportCpp2d: free surface or full space only');
M = LambModel(lamb.Interface(lamb.Medium(1, sp(1)/sp(2), 1)), 1);
lambExportCpp(M, file);
w0 = 2*pi*f0;
v = struct('x0', P.x0, 'z0', P.z0, 'dx', P.d0(:, 1), 'dz', P.d0(:, 2), 'mode', P.mode, 'te', P.te, ...
    'full', double(strcmp(iface, 'none')), 'L0', sp(2)/w0, 'T0', 1/w0, 't', tF(:), 'xEdges', xEdges(:), 'zEdges', zEdges(:));
v.w = w(:);                                              % omega/omega0 of each particle (interference)
for f = fieldnames(v).'
    h5create(file, ['/P2d/' f{1}], size(v.(f{1})));  h5write(file, ['/P2d/' f{1}], v.(f{1}));
end
if iv > 0                                                % /interf: R(p) of P and SV (beta = 1 units), variant 1 cos, 2 sin2cos
    m = M.iface.lower;  cc = [m.alpha m.beta];  nm = {'P', 'S'};
    t = struct('variant', iv);
    for c = 1:2
        p = linspace(0, 0.9999/cc(c), 1024).';  o = ones(size(p));  z0 = 0*p;
        if c == 1, a = struct('P0', o, 'S0', z0, 'C0', z0); else, a = struct('P0', z0, 'S0', o, 'C0', z0); end
        x = M.iface.solve(a, p, 1);  R = x.A1;  if c == 2, R = x.B1; end
        t.(['p' nm{c}]) = p;  t.(['R' nm{c} '_re']) = real(R);  t.(['R' nm{c} '_im']) = imag(R);
    end
    for f = fieldnames(t).'
        h5create(file, ['/interf/' f{1}], size(t.(f{1})));  h5write(file, ['/interf/' f{1}], t.(f{1}));
    end
end
end
