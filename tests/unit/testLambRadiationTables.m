function tests = testLambRadiationTables
%TESTLAMBRADIATIONTABLES  Lamb radiation tables (energy partition, angular densities, limits).
%   results = runtests('testLambRadiationTables')
%   Units: rho_1 = beta_1 = 1 (Poisson solid), so omega0 = 1 and zeta = z at omega0.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
addpath(fullfile(fileparts(mfilename('fullpath')), '..', '..'));  AddRTMCLib(fullfile(fileparts(mfilename('fullpath')), '..', '..'), false);
s = lamb.Medium(1, sqrt(3), 1);
tc.TestData.s = s;
tc.TestData.I = {lamb.Interface(s)                                 % free (Rayleigh)
                 lamb.Interface(s, lamb.Medium(1, 1.5))            % fast fluid (Scholte)
                 lamb.Interface(s, lamb.Medium(1e-3, 0.5))         % slow fluid (leaky Rayleigh, b/a = 1e-4)
                 lamb.Interface(s, lamb.Medium(5, 0.9*sqrt(3), 0.9))    % Stoneley exists
                 lamb.Interface(s, lamb.Medium(1.1, 1.8, 1.05))};       % no Stoneley
tc.TestData.T = cellfun(@lamb.rte.radiationTables, tc.TestData.I, 'UniformOutput', false);
rng(7);
tc.TestData.srcs = {};
for i = 1:4                                  % complex forces and complex symmetric moments
    tc.TestData.srcs{end+1} = randn(3,1) + 1i*randn(3,1);
    A = randn(3) + 1i*randn(3);
    tc.TestData.srcs{end+1} = (A + A.')/2;
end
end

% ----------------------------------------------------------------------------
function testTablesEqualEnergyPartition(tc)
names = {'free', 'fluid fast', 'fluid slow (leaky)', 'Stoneley', 'no Stoneley'};
for n = 1:numel(tc.TestData.I)
    I = tc.TestData.I{n};  T = tc.TestData.T{n};
    zetas = [0 0.3 1 3 10];
    if strcmp(I.kind, 'solid-fluid'), zetas = [zetas -0.3 -1]; end
    for zeta = zetas
        for q = 1:numel(tc.TestData.srcs)
            FM = tc.TestData.srcs{q};
            if isvector(FM), src = lamb.PointSource('force', FM, zeta); sv = lamb.rte.sourceVector(FM, []);
            else,            src = lamb.PointSource('moment', FM, zeta); sv = lamb.rte.sourceVector([], FM);
            end
            EP = lamb.energyPartition(I, src, 1, 'CheckBalance', false);
            [~, W] = lamb.rte.channelQ(T, zeta, 1, sv);
            msg = sprintf('%s, zeta %g, source %d', names{n}, zeta, q);
            for f = fieldnames(EP.W.body).'
                chan(tc, W.body.(f{1}), EP.W.body.(f{1}), EP.W.total, [msg ' ' f{1}]);
            end
            verifyEqual(tc, numel(W.iw), numel(EP.W.interface), [msg ' #poles']);
            for j = 1:numel(W.iw)
                chan(tc, W.iw(j), EP.W.interface(j).W, EP.W.total, [msg ' IW']);
            end
            for j = 1:numel(W.leaky)
                chan(tc, W.leaky(j), EP.W.leaky(j).W, EP.W.total, [msg ' leaky']);
            end
        end
    end
end
verifyEmpty(tc, tc.TestData.T{5}.poles, 'no-Stoneley pair must have no real pole');
verifyNotEmpty(tc, tc.TestData.T{4}.poles, 'Stoneley pair must have a real pole');
end

% ----------------------------------------------------------------------------
function testAngularDensityIntegratesToQ(tc)
T = tc.TestData.T{4};  zeta = 0.7;  sv = lamb.rte.sourceVector([], tc.TestData.srcs{2});
Q = lamb.rte.channelQ(T, zeta, 1);
phi = 2*pi*(0:31)/32;                          % finer than the 9 nodes used by channelQ
for f = fieldnames(Q.body).'
    [d, c] = lamb.rte.channelAmplitudes(T, f{1}, zeta, 1);
    W = 0;
    for p = phi, W = W + sum(c.*abs(d*lamb.rte.rotationMatrix(-p)*sv).^2)*2*pi/32; end
    verifyEqual(tc, W, real(sv'*Q.body.(f{1})*sv), 'RelTol', 1e-12, f{1});
end
h = lamb.rte.channelAmplitudes(T, 'IW1', zeta, 1);
W = 0;
for p = phi, W = W + abs(h*lamb.rte.rotationMatrix(-p)*sv)^2*2*pi/32; end
verifyEqual(tc, W, real(sv'*Q.iw{1}*sv), 'RelTol', 1e-12, 'IW');
end

% ----------------------------------------------------------------------------
function testMillerPursey(tc)
[~, W] = lamb.rte.channelQ(tc.TestData.T{1}, 0, 1, lamb.rte.sourceVector([0; 0; 1], []));
verifyEqual(tc, W.pct.body.P1, 6.88, 'AbsTol', 0.01);
verifyEqual(tc, W.pct.body.SV1 + W.pct.body.SH1, 25.75, 'AbsTol', 0.01);
verifyEqual(tc, W.pct.iw, 67.36, 'AbsTol', 0.01);
end

% ----------------------------------------------------------------------------
function testWholeSpace(tc)
s = tc.TestData.s;  T = lamb.rte.radiationTables(lamb.Interface(s, s));
F = [0.3; -0.5; 0.8];
[~, W] = lamb.rte.channelQ(T, 0.4, 1, lamb.rte.sourceVector(F, []));
verifyEqual(tc, W.total, norm(F)^2*(1/s.alpha^3 + 2/s.beta^3)/(24*pi*s.rho), 'RelTol', 1e-8);
verifyEmpty(tc, W.iw);
b = W.body;
verifyEqual(tc, (b.SV1 + b.SH1 + b.SV2 + b.SH2)/(b.P1 + b.P2), 2*sqrt(3)^3, 'RelTol', 1e-8);
dc = lamb.PointSource.doubleCouple(1, 30, 60, 90, 0);
[~, W] = lamb.rte.channelQ(T, 0.4, 1, lamb.rte.sourceVector(dc));
b = W.body;
verifyEqual(tc, (b.SV1 + b.SH1 + b.SV2 + b.SH2)/(b.P1 + b.P2), 1.5*sqrt(3)^5, 'RelTol', 1e-8);
end

% ----------------------------------------------------------------------------
function testDeepLimitIsWholeSpacePlusZoeppritz(tc)
% Band-averaged (+-20 %) coherent radiation at zeta0 = 30 (~4.8 lambda_S) must equal the
% incoherent sum: direct whole-space wave + Zoeppritz-weighted reflection/transmission of
% the waves the source sends toward the interface (energy coefficients from rtCoefficients).
I = tc.TestData.I{4};  T = tc.TestData.T{4};
sv = lamb.rte.sourceVector([], tc.TestData.srcs{2});
zeta0 = 30;  zb = zeta0*linspace(0.8, 1.2, 81);
inc = {'P1', 'SV1', 'SH1'};  itype = {'P', 'SV', 'SH'};
for C = T.solid.body
    Wc = 0;
    for z = zb
        [d, c] = lamb.rte.channelAmplitudes(T, C.name, z, 1);
        Wc = Wc + azAvg(c, d, sv)/numel(zb);
    end
    % incoherent prediction
    k = C.k;  wk = C.c./lamb.energy.fluxDensity(outMed(I, C.name), k, 1, outType(C.name));
    wk(~isfinite(wk)) = 0;                                          % E = 0 at the window end
    Winc = azAvg(C.c, C.away, sv);                                   % direct wave (|e^{nu h}| = 1)
    for t = 1:3
        e  = lamb.energy.rtCoefficients(I, inc{t}, k, 1);           % p = k/omega, omega = 1
        Et = lamb.energy.fluxDensity(I.lower, k, 1, itype{t});
        Winc = Winc + azAvg(wk.*e.(C.name).*Et, reshape(C.tow(:, t, :), [], 9), sv);
    end
    if Winc > 1e-3*real(sv'*sumQ(T, zeta0)*sv)
        verifyEqual(tc, Wc, Winc, 'RelTol', 0.01, C.name);
    end
end
% interface wave negligible and bounded by the evanescent decay of the slowest source wave
[~, W] = lamb.rte.channelQ(T, zeta0, 1, sv);
nuS = sqrt(T.poles(1).k^2 - 1);
verifyLessThan(tc, W.iw/W.total, 10*exp(-2*nuS*zeta0));
end

% ----------------------------------------------------------------------------
function testRotationEqualsDirectEvaluation(tc)
for n = [1 4]
    I = tc.TestData.I{n};  T = tc.TestData.T{n};  zeta = 0.7;
    B = lamb.rte.basisSources(zeta);
    for C = T.solid.body
        d0 = lamb.rte.channelAmplitudes(T, C.name, zeta, 1);
        for p = 2*pi*[0.07 0.21 0.33 0.48 0.61 0.77 0.93]
            Ddir = zeros(numel(C.k), 9);
            for i = 1:9
                amp = lamb.incidentAmplitudes(B{i}, I, C.k, p, 1, true);
                x = I.solve(amp, C.k, 1);
                w = lamb.energy.outgoingWaves(I, true);  w = w(strcmp({w.name}, C.name));
                Ddir(:, i) = x.(w.field);
                if ~isempty(w.away), Ddir(:, i) = Ddir(:, i) + amp.(w.away); end
            end
            Drot = d0*lamb.rte.rotationMatrix(-p);
            verifyLessThan(tc, max(abs(Ddir - Drot), [], 'all')/max(abs(Drot), [], 'all'), 1e-12, ...
                sprintf('%s %s phi=%.2f', I.kind, C.name, p));
        end
    end
end
end

% ----------------------------------------------------------------------------
function testFrequencyScaling(tc)
for n = [1 2 4]
    I = tc.TestData.I{n};  T = tc.TestData.T{n};  w2 = 3.7;  zeta = 0.8;
    for q = 1:2
        FM = tc.TestData.srcs{q};
        if isvector(FM), src = lamb.PointSource('force', FM, zeta/w2); sv = lamb.rte.sourceVector(FM, []);
        else,            src = lamb.PointSource('moment', FM, zeta/w2); sv = lamb.rte.sourceVector([], FM);
        end
        EP = lamb.energyPartition(I, src, w2, 'CheckBalance', false);
        [~, W] = lamb.rte.channelQ(T, zeta, w2, sv);
        verifyEqual(tc, W.total, EP.W.total, 'RelTol', 1e-9, sprintf('%s source %d', I.kind, q));
        verifyEqual(tc, W.ifTotal, EP.W.ifTotal, 'RelTol', 1e-9);
    end
end
end

% ----------------------------------------------------------------------------
function testSlowFluidLeakyRayleigh(tc)
% extreme slow fluid (rho_f = alpha_f = 1e-6, leaky b ~ 1e-13): force at the interface.
% (A MOMENT exactly at zeta = 0 below such a fluid is a singular limit.)
T = lamb.rte.radiationTables(lamb.Interface(tc.TestData.s, lamb.Medium(1e-6, 1e-6)));
[~, W] = lamb.rte.channelQ(T, 0, 1, lamb.rte.sourceVector([0; 0; 1], []));
verifyEqual(tc, W.pct.trapped, 67.36, 'AbsTol', 0.01);
verifyEqual(tc, W.pct.body.P1, 6.88, 'AbsTol', 0.01);
end

% ----------------------------------------------------------------------------
function testWeaklyBoundStoneley(tc)
s = tc.TestData.s;
I = lamb.Interface(s, lamb.Medium(0.5, 1.05*sqrt(3), 1.05));
p = lamb.findPoles(I, 1);
verifyEqual(tc, p.c, 0.9999, 'AbsTol', 1e-4, 'weakly bound pair');
for q = 1:2
    FM = tc.TestData.srcs{q};
    if isvector(FM), src = lamb.PointSource('force', real(FM), 0.2);
    else,            src = lamb.PointSource('moment', real(FM), 0.2); end
    EP = lamb.energyPartition(I, src, 1);
    verifyLessThan(tc, EP.check.relErr, 1e-8, 'balance');
    verifyLessThan(tc, EP.check.ifRelErr, 1e-8, 'flux vs source-side residue');
end
end

% ----------------------------------------------------------------------------
function testMomentIsForceCouple(tc)
% u_i = M_pq dG_ip/dxi_q: forces +F e_p at xi + eps/2 e_q and -F e_p at xi - eps/2 e_q
% radiate as M_pq = F eps. Checks the relative sign/normalisation of force and moment
% amplitudes, which controls every force-moment cross term of Q.
T = tc.TestData.T{4};  zeta = 0.8;  ep = 1e-5;
for C = T.solid.body
    [dP, ~, k] = lamb.rte.channelAmplitudes(T, C.name, zeta + ep/2, 1);
    dM = lamb.rte.channelAmplitudes(T, C.name, zeta - ep/2, 1);
    d0 = lamb.rte.channelAmplitudes(T, C.name, zeta, 1);
    Mzz = (dP(:, 3) - dM(:, 3))/ep;                               % F_z couple along z
    Mxz = (dP(:, 1) - dM(:, 1))/ep + (-1i*k).*d0(:, 3);           % F_x along z + F_z along x
    scale = max(abs(d0(:, 4:9)), [], 'all');            % channel scale (SH of M_zz is 0)
    verifyLessThan(tc, max(abs(Mzz - d0(:, 6)))/scale, 1e-6, [C.name ' M_zz']);
    verifyLessThan(tc, max(abs(Mxz - d0(:, 8)))/scale, 1e-6, [C.name ' M_xz']);
end
end

% ---------------------------------------------------------------------------- helpers
function chan(tc, a, b, total, msg)
% relative 1e-8 per channel; channels below 1e-6 of the total are checked against the total
if abs(b) > 1e-6*total
    verifyEqual(tc, a, b, 'RelTol', 1e-8, msg);
else
    verifyLessThan(tc, abs(a - b), 1e-8*total, msg);
end
end

function W = azAvg(c, d, sv)
W = 0;
for p = 2*pi*(0:8)/9
    W = W + sum(c.*abs(d*lamb.rte.rotationMatrix(-p)*sv).^2)*2*pi/9;
end
end

function Q = sumQ(T, zeta)
Q  = lamb.rte.channelQ(T, zeta, 1);
Qb = struct2cell(Q.body);
Q  = sum(cat(3, Qb{:}, Q.iw{:}), 3);
end

function m = outMed(I, name)
if name(end) == '2' || name(end) == 'f', m = I.upper; else, m = I.lower; end
end

function t = outType(name)
t = regexprep(name, '[12f]$', '');
end

