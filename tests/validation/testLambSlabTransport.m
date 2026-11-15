function tests = testLambSlabTransport
%TESTLAMBSLABTRANSPORT  Local slab transport, signed MC.
%   results = runtests('testLambSlabTransport')          (~25 min; testLeakyWithScattering ~8 min of it)
%   testLocalEmissionMatchesChannelPowers emission of scattering events (lambEmitLocal, coherent signed labels): for a point
%        source, the interface-wave share and the total energy equal the channel powers
%   testConservationAndConsistency energy conservation and state consistency with scattering on both sides
%   testSlabThicknessIndependence independence of the slab half-thickness d in {2, 3, 5} lambda_S
%   testIdenticalMediaSlabOnEqualsOff identical media: slab operator on = whole-space scattering everywhere (slab off)
%   testLeakyWithScattering leaky interface wave with scattering on: exponential leakage, energy conserved
%   testBodyIWBalance body <-> interface-wave detailed balance at equipartition, operator level
%   testLocalRuleStationarity stationarity of equipartition under the local rule, depth-averaged (free surface)
%   Equipartition and the Xu benchmark are long runs: testLambEquipartitionBox.m,
%   testLambXu2021.m.  Statistical tolerance 4 sigma (see testLambEmission).
%   Units: rho_1 = beta_1 = 1 (Poisson solid), omega = 1.
%   Energy is conserved in expectation (signed weights): 2 % tolerance.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
tc.TestData.s = lamb.Medium(1, sqrt(3), 1);
tc.TestData.het = struct('n', 4e-3, 'V', 10, 'drho', 0.3, 'dmu', 0.3);
tc.TestData.eTol = 0.02;                                           % signed MC
rng(4242);
end

% ----------------------------------------------------------------------------
function testLocalEmissionMatchesChannelPowers(tc)
s0 = tc.TestData.s;  I = lamb.Interface(s0, lamb.Medium(5, 0.9*sqrt(3), 0.9));
M = lambScatteringModel(LambModel(I, 1), tc.TestData.het, struct(), 'dslab', 0);   % no tables needed
Mt = [1 .4 -.7; .4 -.3 .5; -.7 .5 .6];
for zs = [0.5 -0.6]                                    % lower solid and (mirrored) upper solid
    sv = lamb.rte.sourceVector(lamb.PointSource('moment', Mt, zs));
    N = 2e4;  P = lambEmitLocal(M, repmat(sv*sv', 1, 1, N), zs*ones(1, N), zeros(N, 2), ones(N, 1));
    [~, W] = expected(M, sv, zs);
    iw = P.mode >= 10 & P.mode < 20;                   % per event: an event emits n_e outcomes
    e = accumarray(P.from(:), P.E, [N 1]);  ei = accumarray(P.from(:), P.E.*iw, [N 1]);
    verifyLessThan(tc, abs(mean(e) - 1), 4*std(e)/sqrt(N), sprintf('zs %g: emitted energy', zs));
    ref = sum(W.iw)/W.total;  got = mean(ei);
    verifyLessThan(tc, abs(got - ref), 4*std(ei)/sqrt(N), sprintf('zs %g: IW share %.4f vs %.4f', zs, got, ref));
    b = P.mode <= 2;
    verifyEqual(tc, nnz(P.side == 1 & b & P.x(:, 3) < 0), 0, 'side 1 at z >= 0');
    verifyEqual(tc, nnz(P.side == 2 & b & P.x(:, 3) > 0), 0, 'side 2 at z <= 0');
    verifyLessThan(tc, max(abs(vecnorm(P.dir, 2, 2) - 1)), 1e-12, 'unit directions');
end
end

% ----------------------------------------------------------------------------
function testConservationAndConsistency(tc)
s0 = tc.TestData.s;  het = tc.TestData.het;
cases = {lamb.Interface(s0), lamb.Interface(s0, lamb.Medium(1e-3, 0.5)), ...
         lamb.Interface(s0, lamb.Medium(5, 0.9*sqrt(3), 0.9))};
for c = 1:numel(cases)
    I = cases{c};
    hu = struct();
    if ~isempty(I.upper)                                           % RELATIVE contrasts, 20 %:
        hu = struct('n', 4e-3, 'V', 10, 'drho', 0.2*I.upper.rho);  % (the absolute 0.2 used before
        if ~I.upper.isFluid, hu.dmu = 0.2*I.upper.mu; end          %  gave 200x in the rho 1e-3 fluid)
    end
    M = lambScatteringModel(LambModel(I, 1), het, hu);
    P = initializeParticlesLamb(M, lamb.PointSource('force', [0.3 -0.5 0.8], 0.5), 2e4);
    E0 = sum(P.E);  dt = 0.4*M.dslab/(2*sqrt(3));
    for it = 1:400, P = propagateParticleLamb(M, P, dt); end
    msg = I.kind;
    verifyEqual(tc, sum(P.E), E0, 'RelTol', tc.TestData.eTol, [msg ': energy']);
    verifyTrue(tc, all(isfinite([P.x(:); P.dir(:); P.perp(:)])), [msg ': finite state']);
    verifyLessThan(tc, max(abs(vecnorm(P.dir, 2, 2) - 1)), 1e-12, [msg ': unit directions']);
    b = P.mode <= 2;
    verifyLessThan(tc, max(abs(sum(P.dir(b, :).*P.perp(b, :), 2))), 1e-9, [msg ': perp . dir = 0']);
    verifyEqual(tc, nnz(b & P.side == 1 & P.x(:, 3) < -1e-9), 0, [msg ': side 1 at z >= 0']);
    verifyEqual(tc, nnz(b & P.side == 2 & P.x(:, 3) > 1e-9), 0, [msg ': side 2 at z <= 0']);
    iw = P.mode >= 10 & P.mode < 30;
    verifyLessThan(tc, max([0; abs(P.x(iw, 3))]), 1e-12, [msg ': interface waves on z = 0']);
    E = observeLamb(M, P);
    verifyGreaterThan(tc, sum(E.IW) + sum(E.LIW), 0, [msg ': interface waves generated']);
end
end

% ----------------------------------------------------------------------------
function testSlabThicknessIndependence(tc)
% Far source (6 lambda deep, whole-space emission), fractions after t = 1200: they must not
% depend on the slab half-thickness d. Tolerance 4 sigma of the difference.
s0 = tc.TestData.s;  I = lamb.Interface(s0);  N = 4e4;  t1 = 1200;
lam = 2*pi;  res = struct();
for dl = [2 3 5]
    M = lambScatteringModel(LambModel(I, 1), tc.TestData.het, struct(), 'dslab', dl*lam);
    P = initializeParticlesLamb(M, lamb.PointSource('force', [0.3 -0.5 0.8], 6*lam), N);
    dt = 0.4*M.dslab/(2*sqrt(3));  nst = ceil(t1/dt);  dt = t1/nst;
    for it = 1:nst, P = propagateParticleLamb(M, P, dt); end
    E = observeLamb(M, P);
    res.(sprintf('d%d', dl)) = [E.pct.P1, E.pct.SV1, E.pct.SH1, sum(E.pct.IW)];
end
names = {'P1', 'SV1', 'SH1', 'IW'};
for pair = {'d2', 'd3'; 'd3', 'd5'; 'd2', 'd5'}.'
    a = res.(pair{1});  b = res.(pair{2});
    for q = 1:4
        p = (a(q) + b(q))/200;
        verifyLessThan(tc, abs(a(q) - b(q)), 4*100*sqrt(2*p*(1 - p)/N), ...
            sprintf('%s vs %s, %s: %.3f vs %.3f %%', pair{1}, pair{2}, names{q}, a(q), b(q)));
    end
end
end

% ----------------------------------------------------------------------------
function testIdenticalMediaSlabOnEqualsOff(tc)
s0 = tc.TestData.s;  I = lamb.Interface(s0, s0);  N = 4e4;  t1 = 1200;  het = tc.TestData.het;
res = zeros(2, 7);
for k = 1:2
    d = [3*2*pi, 0];
    M = lambScatteringModel(LambModel(I, 1), het, het, 'dslab', d(k));   % d = 0: whole space
    P = initializeParticlesLamb(M, lamb.PointSource('force', [0.3 -0.5 0.8], 4*2*pi), N);
    dt = 0.4*3*2*pi/(2*sqrt(3));  nst = ceil(t1/dt);  dt = t1/nst;
    for it = 1:nst, P = propagateParticleLamb(M, P, dt); end
    E = observeLamb(M, P);
    res(k, :) = [E.pct.P1, E.pct.SV1, E.pct.SH1, E.pct.P2, E.pct.SV2, E.pct.SH2, sum(E.pct.IW)];
end
names = {'P1', 'SV1', 'SH1', 'P2', 'SV2', 'SH2', 'IW'};
for q = 1:6
    p = mean(res(:, q))/100;
    verifyLessThan(tc, abs(res(1, q) - res(2, q)), 4*100*sqrt(2*p*(1 - p)/N), ...
        sprintf('%s: slab %.3f vs no slab %.3f %%', names{q}, res(1, q), res(2, q)));
end
verifyEqual(tc, res(:, 7), [0; 0], 'no interface wave between identical media');
end

% ----------------------------------------------------------------------------
function testLeakyWithScattering(tc)
s0 = tc.TestData.s;  I = lamb.Interface(s0, lamb.Medium(1e-3, 0.5));
M = lambScatteringModel(LambModel(I, 1), tc.TestData.het, struct('n', 4e-3, 'V', 10, 'drho', 0.2*I.upper.rho));
P = initializeParticlesLamb(M, lamb.PointSource('force', [0; 0; 1], 0), 1e5);
n0 = nnz(P.mode == 21);  EL0 = sum(P.E(P.mode == 21));  Lk = M.leaky(1);
P.tag = double(P.mode == 21);                                      % the initial leaky particles
t1 = 0.7/(Lk.rate*Lk.c);  dt = 0.4*M.dslab/(2*sqrt(3));  nst = ceil(t1/dt);  dt = t1/nst;
E0 = sum(P.E);
for it = 1:nst, P = propagateParticleLamb(M, P, dt); end
tagged = P.alive & P.mode == 21 & P.tag == 1;                     % not the leaky energy created later
left = sum(P.E(tagged))/EL0;  pe = exp(-Lk.rate*Lk.c*t1);          % energy: counts change under the
                                                                   % signed-MC population control
verifyLessThan(tc, abs(left - pe), 4*sqrt(pe*(1 - pe)/n0), ...
               sprintf('leak survival (leaky particles do not scatter): %.4f vs %.4f', left, pe));
verifyEqual(tc, sum(P.E), E0, 'RelTol', tc.TestData.eTol, 'energy');
end

% ----------------------------------------------------------------------------
function testBodyIWBalance(tc)
% At equipartition the flow body -> IW (state cross sections, all incident body waves from both
% sides) must equal IW -> body (mu of the eigenstate): no MC, only the K2/K3 operators.
s0 = tc.TestData.s;  het = tc.TestData.het;
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);  % Al / tungsten
cases = {lamb.Interface(s0), struct()
         lamb.Interface(s0, lamb.Medium(1, 1.5)), struct('n', 4e-3, 'V', 10, 'drho', 0.3)
         lamb.Interface(Al, W), struct('n', 4e-3, 'V', 10, 'drho', 0.3*W.rho, 'dmu', 0.3*W.mu)};
for c = 1:size(cases, 1)
    I = cases{c, 1};
    M = lambScatteringModel(LambModel(I, 1), het, cases{c, 2}, 'dslab', 0);
    [gin, gout] = balanceIW(M);
    verifyEqual(tc, gin/gout, 1, 'AbsTol', 1e-8, sprintf('%s: Gamma body->IW / IW->body', I.kind));
end
end

% ----------------------------------------------------------------------------
function testLocalRuleStationarity(tc)
% Uniform equipartition must be stationary under the local rule (lambStationarity), depth-
% averaged over windows 0-1/2, 1/2-1, 1-3 lambda (8 GL depths each): every body cell within 3 %,
% total injection = total removal per depth to 1e-9. Free surface (the two-media cases take
% 1.5-6 min each and are run separately).
M = lambScatteringModel(LambModel(lamb.Interface(tc.TestData.s), 1), tc.TestData.het, struct());
lam = 2*pi;  win = [0 0.5; 0.5 1; 1 3]*lam;  [x, wx] = lamb.quad.gaussLegendre(8);
z = [];  wz = [];  id = [];
for i = 1:3
    z = [z, win(i, 1) + diff(win(i, :))*(x.' + 1)/2];  wz = [wz, diff(win(i, :))*wx.'/2];  id = [id, i*ones(1, 8)]; %#ok<AGROW>
end
o = lambStationarity(M, z);
verifyLessThan(tc, max(abs(o.balance(:, 1)./o.balance(:, 2) - 1)), 1e-9, 'total balance per depth');
for i = 1:3
    for b = 1:numel(o.cells(1).types)
        J = sum(o.J{1}{b}(:, :, id == i).*reshape(wz(id == i), 1, 1, []), 3);
        R = sum(o.R{1}{b}(:, :, id == i).*reshape(wz(id == i), 1, 1, []), 3);
        verifyLessThan(tc, max(abs(J(:)./R(:) - 1)), 0.03, sprintf('window %d, %s', i, o.cells(1).types{b}));
    end
end
end

% ---------------------------------------------------------------------------- helpers
function [gin, gout] = balanceIW(M)
% gin  = sum_a u_a c_a/(4 pi) 2 pi int sin(th) dth int n sigma_{state a -> IW}(th, z) dz
% gout = E_IW c_I mu_{IW -> body};  u_a = w^2/(2 pi^2 c_a^3) per polarisation, E_IW = w/(2 pi c_I^2)
assert(numel(M.iw) == 1, 'balanceIW: one real interface-wave pole expected');
I = M.iface;  w = M.omega;  cI = M.iw(1).c;  kI = w/cI;
[x, wx] = lamb.quad.gaussLegendre(120);
nuL = min(real([I.lower.verticalWavenumber(kI, w, 'P'), I.lower.verticalWavenumber(kI, w, 'S')]));
z = 25/nuL*(x.' + 1)/2;  wz = 25/nuL*wx.'/2;
meds = {I.lower};  speeds = [I.lower.alpha, I.lower.beta];
if ~isempty(I.upper)
    U = I.upper;  nuU = real(U.verticalWavenumber(kI, w, 'P'));
    if ~U.isFluid, nuU = min(nuU, real(U.verticalWavenumber(kI, w, 'S'))); end
    z = [-fliplr(25/nuU*(x.' + 1)/2), z];  wz = [fliplr(25/nuU*wx.'/2), wz];
    meds{2} = U;  speeds = [speeds, U.alpha, U.beta];
end
speeds = speeds(speeds > 0);
nz = numel(z);  Qi = cell(1, nz);  Qb = Qi;  mzv = ones(9, nz);  n = zeros(1, nz);
mz = [1 1 -1 1 1 1 1 -1 -1].';
for iz = 1:nz
    if z(iz) < 0 && strcmp(I.kind, 'solid-solid')
        Q = lamb.rte.channelQ(M.Tflip, -(w/I.upper.beta)*z(iz), w);  mzv(:, iz) = mz;
    else
        Q = lamb.rte.channelQ(M.T, M.kb1*z(iz), w);
    end
    Qi{iz} = Q.iw{1};
    f = fieldnames(Q.body);  Qb{iz} = zeros(9);
    for q = 1:numel(f), Qb{iz} = Qb{iz} + Q.body.(f{q}); end
    n(iz) = M.het{1 + (z(iz) < 0)}.n;
end
pw = @(Qc, s) arrayfun(@(iz) real((s(:, iz).*mzv(:, iz))'*Qc{iz}*(s(:, iz).*mzv(:, iz))), 1:nz);
src = @(S) sources(M, S, z);
gout = w/(2*pi*cI^2)*cI*sum(wz.*n.*pw(Qb, src(lamb.rte.scatteringState(I, 'IW1', [], w, z))));
names = {'P1', 'SV1', 'SH1'};
if ~isempty(I.upper)
    if I.upper.isFluid, names = [names, {'Pf'}]; else, names = [names, {'P2', 'SV2', 'SH2'}]; end
end
gin = 0;
for a = names
    nm = a{1};  med = meds{1 + (nm(end) ~= '1')};
    ca = med.alpha;  if nm(1) == 'S', ca = med.beta; end
    brk = unique([0, asin(ca./speeds(speeds > ca)), pi/2]);         % critical angles
    tot = 0;
    for b = 1:numel(brk) - 1
        [t, wt] = lamb.quad.gaussLegendre(40);                            % sine map: sqrt kinks at both ends
        h = brk(b+1) - brk(b);
        th = brk(b) + h*(1 + sin(pi*t/2))/2;  wt = h*pi/4*cos(pi*t/2).*wt;
        for it = 1:numel(th)
            S = lamb.rte.scatteringState(I, nm, sin(th(it))/ca, w, z, 'Mode', 'state');
            tot = tot + wt(it)*sin(th(it))*sum(wz.*n.*pw(Qi, src(S)))/S.I;
        end
    end
    gin = gin + w^2/(2*pi^2*ca^3)*ca/(4*pi)*2*pi*tot;
end
end

function s = sources(M, S, z)
s = zeros(9, numel(z));
for side = 1:2
    m = (z >= 0) == (side == 1);
    if ~any(m), continue, end
    Ss = S;  Ss.u = S.u(:, m);  Ss.eps = S.eps(:, :, m);
    s(:, m) = lamb.rte.equivalentSource(Ss, M.het{side}, M.omega);
end
end


function [ref, W] = expected(M, sv, zs)
% K1 reference: channel powers of the source (upper solid through the flipped tables)
if zs >= 0
    [~, W] = lamb.rte.channelQ(M.T, M.kb1*zs, M.omega, sv);  body = W.body;
else
    mz = [1 1 -1 1 1 1 1 -1 -1].';
    [~, W] = lamb.rte.channelQ(M.Tflip, -(M.omega/M.iface.upper.beta)*zs, M.omega, sv.*mz);
    sw = struct('P1', 'P2', 'SV1', 'SV2', 'SH1', 'SH2', 'P2', 'P1', 'SV2', 'SV1', 'SH2', 'SH1');
    body = struct();
    for f = fieldnames(W.body).', body.(sw.(f{1})) = W.body.(f{1}); end
end
ref = structfun(@(v) 100*v/W.total, body, 'UniformOutput', false);
end

function frac(tc, a, b, N, msg)
p = b/100;
verifyLessThan(tc, abs(a - b), 4*100*sqrt(max(p*(1 - p), 1/N)/N), msg);
end
