function tests = testLambScatteringStates
%TESTLAMBSCATTERINGSTATES  Scattering states, equivalent
%   sources, near-interface cross sections).     results = runtests('testLambScatteringStates')
%
%   testWholeSpaceBorn whole space: Lamb-DWBA dsigma/dOmega = analytic Born of a point heterogeneity (drho,
%        dmu, and drho+dlam+dmu, which fixes the sign of M), totals = Xu B.28 (delta-rho).
%   testDetailedBalanceHalfSpace detailed balance in the HALF space with DWBA states:
%        k_a^2 dsigma_{a->b}(a^ -> b^) = k_b^2 dsigma_{b->a}(-b^ -> -a^).
%   testIncidentOnlyEqualsExistingModels incident-only kernels = the existing models, absolutely: Xu B.3-B.5 (RayleighModel),
%        scholteModel (c_Ps, c_Ss, c_Pf), stoneleyModel (c_P1, c_S1, c_P2, c_S2); and the
%        Lamb interface-wave amplitudes of a point force are proportional to each model's
%        eigenfunction at every depth (reciprocity).
%   testInterferenceMap (report) interference map: state vs incident-only.
%   Units: rho_1 = beta_1 = 1, omega = 1 (freq = 1/2pi for the existing models).
%
%   References:
%     - Xu, Z., Margerin, L. & Mikesell, T.D. (2021), Monte Carlo simulations of coupled
%       body- and Rayleigh-wave multiple scattering in elastic media, Geophys. J. Int. 228,
%       1213-1236. doi:10.1093/gji/ggab370
tests = functiontests(localfunctions);
end

function setupOnce(tc)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
tc.TestData.s = lamb.Medium(1, sqrt(3), 1);
tc.TestData.hets = {struct('V', 1, 'drho', 0.1), struct('V', 1, 'dmu', 0.2), ...
                    struct('V', 1, 'drho', 0.1, 'dlam', -0.15, 'dmu', 0.2)};
end

% ----------------------------------------------------------------------------
function testWholeSpaceBorn(tc)
s0 = tc.TestData.s;  I = lamb.Interface(s0, s0);  T = lamb.rte.radiationTables(I);
w = 1;  z = 0.7;  phis = [0 1.1 2.5];
for inc = {'P1', 'SV1', 'SH1'}
    c_in = s0.alpha;  if inc{1}(1) == 'S', c_in = s0.beta; end
    p = sind(33)/c_in;
    for h = 1:numel(tc.TestData.hets)
        het = tc.TestData.hets{h};
        S  = lamb.rte.scatteringState(I, inc{1}, p, w, z);
        sv = lamb.rte.equivalentSource(S, het, w);
        u  = lamb.rte.sourceVector(sv);                  % F, M of the equivalent source
        err = 0;
        for C = T.solid.body
            [d, ~, k, dOm] = lamb.rte.channelAmplitudes(T, C.name, z, w);
            [med, ty, km, zs] = chanInfo(I, C.name, w);
            for n = 1:7:numel(k)
                for ph = phis
                    ct = sqrt(1 - (k(n)/km)^2);
                    tab = dOm(n)*abs(d(n, :)*lamb.rte.rotationMatrix(-ph)*sv)^2;
                    g = [k(n)/km*cos(ph), k(n)/km*sin(ph), zs*ct];
                    ana = wholeSpace(med, w, u.F, u.M, g, ty);
                    err = max(err, abs(tab - ana)/max(ana, 1e-300)*(ana > 1e-12*norm(sv)^2));
                end
            end
        end
        verifyLessThan(tc, err, 1e-8, sprintf('%s het %d: dsigma/dOmega', inc{1}, h));
    end
end
% totals for delta-rho against Xu B.28 (RayleighModel.sigBB, e2 = V^2 drho^2)
X = RayleighModel(sqrt(3), 1, w/(2*pi), 1, 0.1, 1, 10);
het = struct('V', 1, 'drho', 0.1);
K = @(inc) lamb.rte.slabKernels(T, inc, sind(33)/iff(inc(1) == 'P', sqrt(3), 1), w, z, het);
kP = K('P1');  kS = K('SV1');  kH = K('SH1');
verifyEqual(tc, kP.sigma.P1 + kP.sigma.P2, X.sigBB(1,1), 'RelTol', 1e-8, 'P->P');
verifyEqual(tc, kP.sigma.SV1 + kP.sigma.SV2 + kP.sigma.SH1 + kP.sigma.SH2, 2*X.sigBB(1,2), 'RelTol', 1e-8, 'P->S');
verifyEqual(tc, kS.sigma.P1 + kS.sigma.P2, X.sigBB(2,1), 'RelTol', 1e-8, 'SV->P');
verifyEqual(tc, kH.sigma.P1 + kH.sigma.P2, X.sigBB(3,1), 'RelTol', 1e-8, 'SH->P');
verifyEqual(tc, kS.sigma.SV1 + kS.sigma.SV2 + kS.sigma.SH1 + kS.sigma.SH2, ...
            X.sigBB(2,2) + X.sigBB(2,3), 'RelTol', 1e-8, 'S->S');
end

% ----------------------------------------------------------------------------
function testDetailedBalanceHalfSpace(tc)
s0 = tc.TestData.s;  w = 1;  het = tc.TestData.hets{3};
cases = {lamb.Interface(s0, lamb.Medium(1, 1.5)),            {'P1','SV1'; 'SV1','SH1'; 'Pf','SV1'; 'SH1','Pf'}
         lamb.Interface(s0, lamb.Medium(5, 0.9*sqrt(3), 0.9)), {'P1','SV1'; 'SV1','P2'; 'SH2','SV1'; 'P2','SH1'}};
for c = 1:size(cases, 1)
    I = cases{c, 1};  T = lamb.rte.radiationTables(I);  Tf = [];
    if strcmp(I.kind, 'solid-solid'), Tf = lamb.rte.radiationTables(lamb.Interface(I.upper, I.lower)); end
    for q = 1:size(cases{c, 2}, 1)
        [a, b] = cases{c, 2}{q, :};
        for z = [0.3 -0.4]
            if ~sideOK(I, a, b, z), continue, end
            for pick = [0.31 0.62]
                [pa, ka] = nodeSlowness(T, Tf, I, a, z, w, pick);
                [pb, kb] = nodeSlowness(T, Tf, I, b, z, w, 1 - pick);
                phb = 0.9;
                f = dsig(T, Tf, I, a, pa, b, pb, phb, z, het, w);          % a -> b
                r = dsig(T, Tf, I, b, pb, a, pa, -phb, z, het, w);         % reversed
                verifyEqual(tc, ka^2*f, kb^2*r, 'RelTol', 1e-8, ...
                    sprintf('%s: %s->%s at z = %g', I.kind, a, b, z));
            end
        end
    end
end
end

% ----------------------------------------------------------------------------
function testIncidentOnlyEqualsExistingModels(tc)
w = 1;  f = w/(2*pi);  a0 = sqrt(3);
zs = [0.05 0.3 0.8 1.6];  psis = [0 25 50 80];
% --- Rayleigh: Xu et al. (2021) B.3-B.5 ---
X = RayleighModel(a0, 1, f, 1, 0.1, 1, 10);
T = lamb.rte.radiationTables(lamb.Interface(lamb.Medium(1, a0, 1)));
het = struct('V', 1, 'drho', 0.1);
for z = zs
    for psi = psis
        K = kernelsAt(T, psi, z, het, w, a0, 1, 'lower');
        xu = [X.cP*(X.r1(z)^2*sind(psi)^2 + 2*X.r2(z)^2*cosd(psi)^2), ...
              X.cS*(X.r1(z)^2*cosd(psi)^2 + 2*X.r2(z)^2*sind(psi)^2), X.cS*X.r1(z)^2];
        verifyEqual(tc, K, xu, 'RelTol', 1e-8, sprintf('Rayleigh z %g psi %g', z, psi));
    end
end
eigenProportional(tc, T, @(z) X.r1(z), @(z) X.r2(z), zs, 'Rayleigh');
% --- Scholte (scholteModel: solid at z <= 0, fluid at z >= 0 -> mirror z) ---
sol = [3, 1.5, 2];  flu = [1.2, 1];                        % vp vs rho | vf rho_f (vf < vs)
hs = struct('V', 1, 'drho', 0.1, 'n', 1);  hf = struct('V', 1, 'drho', 0.07, 'n', 1);
Sm = scholteModel(sol(1), sol(2), sol(3), flu(1), flu(2), f, hs, hf);
I = lamb.Interface(lamb.Medium(sol(3), sol(1), sol(2)), lamb.Medium(flu(2), flu(1)));
T = lamb.rte.radiationTables(I);
for z = zs*1.5
    for psi = psis
        K = kernelsAt(T, psi, z, struct('V', 1, 'drho', 0.1*sol(3)), w, sol(1), sol(2), 'lower');
        ux = abs(Sm.u_x_solid(-z))^2;  uz = abs(Sm.u_z_solid(-z))^2;
        ref = [Sm.c_Ps*(ux*sind(psi)^2 + 2*uz*cosd(psi)^2), ...
               Sm.c_Ss*(ux*cosd(psi)^2 + 2*uz*sind(psi)^2), Sm.c_Ss*ux];
        verifyEqual(tc, K, ref, 'RelTol', 1e-8, sprintf('Scholte solid z %g psi %g', z, psi));
        Kf = kernelsAt(T, psi, -z, struct('V', 1, 'drho', 0.07*flu(2)), w, flu(1), [], 'fluid');
        uxf = abs(Sm.u_x_fluid(z))^2;  uzf = abs(Sm.u_z_fluid(z))^2;
        verifyEqual(tc, Kf, Sm.c_Pf*(uxf*sind(psi)^2 + 2*uzf*cosd(psi)^2), 'RelTol', 1e-8, ...
                    sprintf('Scholte fluid z %g psi %g', z, psi));
    end
end
% --- Stoneley (stoneleyModel: solid 1 at z >= 0, as +lamb) ---
m1 = [sqrt(3), 1, 1];  m2 = [0.9*sqrt(3), 0.9, 5];
h1 = struct('V', 1, 'drho', 0.1, 'n', 1);  h2 = struct('V', 1, 'drho', 0.06, 'n', 1);
St = stoneleyModel(m1(1), m1(2), m1(3), m2(1), m2(2), m2(3), f, h1, h2);
I = lamb.Interface(lamb.Medium(m1(3), m1(1), m1(2)), lamb.Medium(m2(3), m2(1), m2(2)));
T = lamb.rte.radiationTables(I);  Tf = lamb.rte.radiationTables(lamb.Interface(I.upper, I.lower));
for z = zs
    for psi = psis
        K = kernelsAt(T, psi, z, struct('V', 1, 'drho', 0.1*m1(3)), w, m1(1), m1(2), 'lower');
        ux = abs(St.u_x1(z))^2;  uz = abs(St.u_z1(z))^2;
        ref = [St.c_P1*(ux*sind(psi)^2 + 2*uz*cosd(psi)^2), ...
               St.c_S1*(ux*cosd(psi)^2 + 2*uz*sind(psi)^2), St.c_S1*ux];
        verifyEqual(tc, K, ref, 'RelTol', 1e-8, sprintf('Stoneley 1 z %g psi %g', z, psi));
        K2 = kernelsAt(T, psi, -z, struct('V', 1, 'drho', 0.06*m2(3)), w, m2(1), m2(2), 'upper', Tf);
        ux = abs(St.u_x2(-z))^2;  uz = abs(St.u_z2(-z))^2;
        ref = [St.c_P2*(ux*sind(psi)^2 + 2*uz*cosd(psi)^2), ...
               St.c_S2*(ux*cosd(psi)^2 + 2*uz*sind(psi)^2), St.c_S2*ux];
        verifyEqual(tc, K2, ref, 'RelTol', 1e-8, sprintf('Stoneley 2 z %g psi %g', z, psi));
    end
end
end

% ----------------------------------------------------------------------------
function testInterferenceMap(tc)
% Report: DWBA state vs incident-only, body -> Rayleigh (angle-averaged over incidence) and
% body -> body, versus depth. No pass/fail threshold: input to decision D1.
s0 = tc.TestData.s;  w = 1;  T = lamb.rte.radiationTables(lamb.Interface(s0));
het = struct('V', 1, 'drho', 0.1);
zl = [0.02 0.1 0.25 0.5 1 2];  psis = linspace(1, 89, 45);
fprintf('\ntestInterferenceMap: free surface, delta-rho: <sigma_state>/<sigma_incident> over incidence angle\n');
fprintf('%8s | %10s %10s %10s | %10s %10s\n', 'z/lamS', 'P->R', 'SV->R', 'SH->R', 'P->body', 'SV->body');
for zz = zl
    z = zz*2*pi;  r = zeros(1, 5);
    for inc = 1:3
        nm = {'P1', 'SV1', 'SH1'};  c = [sqrt(3) 1 1];
        a = 0;  b = 0;  ab = 0;  bb = 0;
        for psi = psis
            p = sind(psi)/c(inc);
            Ks = lamb.rte.slabKernels(T, nm{inc}, p, w, z, het);
            Ki = lamb.rte.slabKernels(T, nm{inc}, p, w, z, het, 'Mode', 'incident');
            wgt = sind(psi);
            a = a + wgt*Ks.iw;  b = b + wgt*Ki.iw;
            ab = ab + wgt*(Ks.total - Ks.iw);  bb = bb + wgt*(Ki.total - Ki.iw);
        end
        r(inc) = a/b;
        if inc <= 2, r(3 + inc) = ab/bb; end
    end
    fprintf('%8.2f | %10.4f %10.4f %10.4f | %10.4f %10.4f\n', zz, r);
end
verifyTrue(tc, true);
end

% ---------------------------------------------------------------------------- helpers
function K = kernelsAt(T, psi, z, het, w, cP, cS, side, Tf)
% incident-only cross sections into the (single) interface wave, for P, SV, SH (or fluid P)
if nargin < 9, Tf = []; end
switch side
    case 'lower', names = {'P1', 'SV1', 'SH1'};  c = [cP cS cS];
    case 'upper', names = {'P2', 'SV2', 'SH2'};  c = [cP cS cS];
    case 'fluid', names = {'Pf'};                c = cP;
end
K = zeros(1, numel(names));
for q = 1:numel(names)
    k = lamb.rte.slabKernels(T, names{q}, sind(psi)/c(q), w, z, het, 'Mode', 'incident', 'Tflip', Tf);
    K(q) = k.iw(1);
end
end

function eigenProportional(tc, T, fx, fz, zs, name)
% interface-wave amplitude of a point force F_x, F_z at depth z ~ eigenfunction (u_x, u_z)(z)
hx = zeros(size(zs));  hz = hx;  ex = hx;  ez = hx;
for i = 1:numel(zs)
    h = lamb.rte.channelAmplitudes(T, 'IW1', zs(i), 1);
    hx(i) = abs(h(1))^2;  hz(i) = abs(h(3))^2;  ex(i) = fx(zs(i))^2;  ez(i) = fz(zs(i))^2;
end
C = hz(1)/ez(1);
verifyEqual(tc, [hx hz]/C, [ex ez], 'RelTol', 1e-8, [name ': |h|^2 ~ |U(z)|^2 (reciprocity)']);
end

function f = dsig(T, Tf, I, a, pa, b, pb, phb, z, het, w)
% dsigma_{a->b}/dOmega_b: incident a (slowness pa, azimuth 0), outgoing b at slowness pb and
% azimuth phb (a node of channel b), scatterer at depth z, DWBA state
S = lamb.rte.scatteringState(I, a, pa, w, z);
s = lamb.rte.equivalentSource(S, het, w);
[Tu, zeta, sv, bn] = tablesFor(T, Tf, I, b, z, w, s);
[d, ~, k, dOm] = lamb.rte.channelAmplitudes(Tu, bn, zeta, w);
[~, n] = min(abs(k - pb*w));
f = dOm(n)*abs(d(n, :)*lamb.rte.rotationMatrix(-phb)*sv)^2/S.I;
end

function [Tu, zeta, sv, bn] = tablesFor(T, Tf, I, b, z, w, s)
% tables and naming for a scatterer at depth z (upper solid -> mirrored problem)
if strcmp(I.kind, 'solid-solid') && z < 0
    Tu = Tf;  zeta = -w*z/I.upper.beta;  sv = s.*[1 1 -1 1 1 1 1 -1 -1].';
    bn = regexprep(b, '(\D+)(\d)', '$1${num2str(3-str2double($2))}');
else
    Tu = T;  zeta = w*z/I.lower.beta;  sv = s;  bn = b;
end
end

function [p, km] = nodeSlowness(T, Tf, I, name, z, w, frac)
% a slowness that is a table node of channel name (so both directions are exact nodes)
[Tu, zeta, ~, bn] = tablesFor(T, Tf, I, name, z, w, zeros(9, 1));
[~, ~, k] = lamb.rte.channelAmplitudes(Tu, bn, zeta, w);
[~, ~, km] = chanInfo(I, name, w);
k = k(k < 0.97*km & k > 0.03*km);
p = k(max(1, round(frac*numel(k))))/w;
end

function ok = sideOK(I, a, b, z)
% a scatterer in the fluid has no SH field and radiates no SH
ok = ~(strcmp(I.kind, 'solid-fluid') && z < 0 && any(strncmp({a, b}, 'SH', 2)));
end

function [med, ty, km, zs] = chanInfo(I, name, w)
if name(end) == '1', med = I.lower; zs = +1; else, med = I.upper; zs = -1; end
ty = regexprep(name, '[12f]$', '');
km = med.wavenumber(w, ty);
end

function F = wholeSpace(med, w, Fv, M, g, ty)
% analytic far-field power per solid angle of a point source (F, M) in a whole space
g = g(:)/norm(g);  Fv = Fv(:);
if strcmp(ty, 'P')
    k = w/med.alpha;
    a = (g.'*Fv - 1i*k*(g.'*M*g))/(4*pi*med.rho*med.alpha^2);
    F = 0.5*med.rho*med.alpha*w^2*abs(a)^2;
else
    k = w/med.beta;
    v = (eye(3) - g*g.')*(Fv - 1i*k*M*g)/(4*pi*med.rho*med.beta^2);
    t = [-g(2); g(1); 0];
    if norm(t) < 1e-12, t = [0; 1; 0]; end
    t = t/norm(t);  e = cross(g, t);
    if strcmp(ty, 'SH'), a = t.'*v; else, a = e.'*v; end
    F = 0.5*med.rho*med.beta*w^2*abs(a)^2;
end
end

function v = iff(c, a, b)
if c, v = a; else, v = b; end
end
