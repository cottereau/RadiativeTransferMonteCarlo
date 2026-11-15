function tests = testLambEmission
%TESTLAMBEMISSION  K1 emission (channel fractions, angular histograms, continuity at dsrc).
%   results = runtests('testLambEmission')          (~2-4 min, 1e6 particles per case)
%   The full-waveform DWN cross-check is the separate script testLambEmissionWaveform.m.
%
%   Statistical tolerance: 4 sigma (binomial). With ~150 comparisons, 3 sigma would fail
%   spuriously in ~30 % of runs; 4 sigma in ~1 %. Chi-square tests require p > 1e-3.
%   Units: rho_1 = beta_1 = 1 (Poisson solid), omega = 1, so zeta = z.
tests = functiontests(localfunctions);
end

function setupOnce(tc)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
s = lamb.Medium(1, sqrt(3), 1);
tc.TestData.s = s;
tc.TestData.I = {lamb.Interface(s)                                 % free (Rayleigh)
                 lamb.Interface(s, lamb.Medium(1, 1.5))            % fast fluid (Scholte)
                 lamb.Interface(s, lamb.Medium(1e-3, 0.5))         % slow fluid (leaky Rayleigh)
                 lamb.Interface(s, lamb.Medium(5, 0.9*sqrt(3), 0.9))};   % Stoneley
tc.TestData.M = cellfun(@(I) LambModel(I, 1), tc.TestData.I, 'UniformOutput', false);
tc.TestData.F  = [0.3; -0.5; 0.8];
tc.TestData.Mt = [1 .4 -.7; .4 -.3 .5; -.7 .5 .6];
tc.TestData.N  = 1e6;
rng(2026);
end

% ----------------------------------------------------------------------------
function testChannelFractions(tc)
N = tc.TestData.N;
for n = 1:numel(tc.TestData.I)
    I = tc.TestData.I{n};  M = tc.TestData.M{n};
    for zeta = [0 0.5 3]
        for kind = {'force', 'moment'}
            if strcmp(kind{1}, 'force'), FM = tc.TestData.F; else, FM = tc.TestData.Mt; end
            zEP = zeta;
            if strcmp(kind{1}, 'moment'), zEP = max(zeta, M.zetaMin); end   % R11 clamp
            src = lamb.PointSource(kind{1}, FM, zeta);
            E  = observeLamb(M, initializeParticlesLamb(M, src, N));
            EP = lamb.energyPartition(I, lamb.PointSource(kind{1}, FM, zEP), 1, 'CheckBalance', false);
            msg = sprintf('%s, zeta %g, %s', I.kind, zeta, kind{1});
            verifyEqual(tc, E.total, EP.W.total, 'RelTol', 1e-10, [msg ' total power']);
            ref = EP.pct.body;
            if isfield(ref, 'Pf'), ref.Pf = ref.Pf - sum(EP.pct.leaky); end
            for f = fieldnames(ref).'
                frac(tc, E.pct.(f{1}), ref.(f{1}), N, [msg ' ' f{1}]);
            end
            for j = 1:numel(E.IW),  frac(tc, E.pct.IW(j),  EP.pct.interface(j), N, [msg ' IW']);  end
            for j = 1:numel(E.LIW), frac(tc, E.pct.LIW(j), EP.pct.leaky(j),     N, [msg ' leaky']); end
        end
    end
end
end

% ----------------------------------------------------------------------------
function testAngularHistograms(tc)
% Directions sampled by K1 vs the angular density integrated EXACTLY per bin: the cos(theta)
% bin edges are quadrature breakpoints and the amplitudes are computed directly with
% incidentAmplitudes + solve (not the tables), so the reference is independent of the code
% under test. (Lumping whole quadrature nodes into bins is NOT a valid reference: its per-bin
% error was 50 % at NGauss = 64 and 5 % at 256.)
M = tc.TestData.M{4};  I = tc.TestData.I{4};  N = tc.TestData.N;  zeta = 0.5;
src = lamb.PointSource('moment', tc.TestData.Mt, zeta);
P = initializeParticlesLamb(M, src, N);
L = lambConventionMap(P.dir, P.perp, [0 0 1]);
cb = linspace(0, 1, 21);  pb = linspace(0, 2*pi, 19);
bp = I.branchPoints(1);  phi9 = 2*pi*(0:8)/9;
for ch = M.chan
    km = 1/ch.c;
    kEdge = km*sqrt(1 - cb.^2);
    [k, wk] = lamb.quad.windowNodes([0, bp(bp < km), kEdge(kEdge > 0 & kEdge < km), km], 64, ...
                                    lamb.quad.peaksFor(I, 1, M.T.poles, M.T.leaky));
    wv = lamb.energy.outgoingWaves(I, true);  wv = wv(strcmp({wv.name}, ch.name));
    E  = lamb.energy.fluxDensity(wv.med, k, 1, wv.type);
    D  = @(ph) direct(I, src, k, ph, wv);
    g  = wk.*k.*E/(4*pi^2);
    expC = accumarray(discretize(sqrt(max(0, 1 - (k/km).^2)), cb), ...
                      g.*mean(abs(D(phi9)).^2, 2)*2*pi, [20 1]);
    pf = linspace(0, 2*pi, 18*20 + 1);  pf = (pf(1:end-1) + pf(2:end))/2;
    expP = accumarray(discretize(pf, pb).', (g.'*abs(D(pf)).^2).'*(2*pi/numel(pf)), [18 1]);
    % sampled: energy-weighted histograms of this channel
    m = P.side == ch.side & P.mode == ch.mode;
    switch ch.name(1:2)
        case 'SV', w = L.aSV.^2;
        case 'SH', w = L.aSH.^2;
        otherwise, w = ones(P.N, 1);
    end
    w = w.*m;
    Nc = sum(w);
    ph = mod(atan2(P.dir(:, 2), P.dir(:, 1)), 2*pi);
    obsC = accumarray(discretize(abs(P.dir(m, 3)), cb), w(m), [20 1]);
    obsP = accumarray(discretize(ph(m), pb), w(m), [18 1]);
    chi2(tc, obsC, Nc*expC/sum(expC), [ch.name ' cos(theta)']);
    chi2(tc, obsP, Nc*expP/sum(expP), [ch.name ' phi']);
end
end

% ----------------------------------------------------------------------------
function testInterfaceWaveTransport(tc)
% Rayleigh: every IW particle at r = c_R t, azimuths distributed as |h(phi)' s|^2.
M = tc.TestData.M{1};  N = tc.TestData.N;
src = lamb.PointSource('moment', tc.TestData.Mt, 0.5);  s = lamb.rte.sourceVector(src);
P = initializeParticlesLamb(M, src, N);
t1 = 50;  P = propagateParticleLamb(M, P, t1);
iw = P.mode == 11;
r = hypot(P.x(iw, 1), P.x(iw, 2));
verifyLessThan(tc, max(abs(r - M.iw(1).c*t1)), 1e-9*t1, 'IW radius = c_R t');
verifyLessThan(tc, max(abs(P.x(iw, 3))), 1e-12, 'IW stays on the interface');
h = lamb.rte.channelAmplitudes(M.T, 'IW1', 0.5, 1);
pb = linspace(0, 2*pi, 37);  pf = linspace(0, 2*pi, 36*40 + 1);  pf = (pf(1:end-1) + pf(2:end))/2;
dens = arrayfun(@(p) abs(h*lamb.rte.rotationMatrix(-p)*s)^2, pf);
expP = accumarray(discretize(pf, pb).', dens.', [36 1]);
ph = mod(atan2(P.x(iw, 2), P.x(iw, 1)), 2*pi);
obsP = accumarray(discretize(ph, pb), 1, [36 1]);
chi2(tc, obsP, nnz(iw)*expP/sum(expP), 'IW azimuth');
% leaky Rayleigh: exponential leakage into fluid P at sin(theta_f) = alpha_f Re(k_L)/omega
M = tc.TestData.M{3};
P = initializeParticlesLamb(M, lamb.PointSource('force', [0; 0; 1], 0), N);
n0 = nnz(P.mode == 21);
Lk = M.leaky(1);  t1 = 0.7/(Lk.rate*Lk.c);
P = propagateParticleLamb(M, P, t1);
left = nnz(P.mode == 21)/n0;  pe = exp(-Lk.rate*Lk.c*t1);
verifyLessThan(tc, abs(left - pe), 4*sqrt(pe*(1 - pe)/n0), 'leak survival');
conv = P.side == 2 & abs(vecnorm(P.dir(:, 1:2), 2, 2) - Lk.sinf) < 1e-12;
verifyEqual(tc, nnz(conv), n0 - nnz(P.mode == 21), 'leaked particles at theta_f');
end

% ----------------------------------------------------------------------------
function testContinuityAtDsrc(tc)
% K1 just inside d_src (band-averaged +-20 %) vs whole-space + Zoeppritz just outside, after
% every particle has left the interface. Deterministic model difference: interference not
% averaged by the band (testLambRadiationTables/testDeepLimitIsWholeSpacePlusZoeppritz showed 1 % at 4.8 lambda); tolerance 4 sigma + 2 % relative.
N = tc.TestData.N;
for n = [1 2]
    M = tc.TestData.M{n};
    s1 = lamb.PointSource('force', tc.TestData.F, 0.999*M.dsrc);
    s2 = lamb.PointSource('force', tc.TestData.F, 1.001*M.dsrc);
    Pa = initializeParticlesLamb(M, s1, N, 'ZetaBand', linspace(0.8, 1.2, 41));
    Pb = initializeParticlesLamb(M, s2, N);
    Pa = propagateParticleLamb(M, Pa, 1e4*M.dsrc);
    Pb = propagateParticleLamb(M, Pb, 1e4*M.dsrc);
    % grazing whole-space particles (|dir_z| < 1e-4) need a practically infinite time
    verifyLessThan(tc, nnz(Pb.side == 1 & Pb.dir(:, 3) < 0 & Pb.mode <= 2)/N, 1e-3, 'crossed');
    Ea = observeLamb(M, Pa);  Eb = observeLamb(M, Pb);
    for f = {M.chan.name}
        a = Ea.pct.(f{1});  b = Eb.pct.(f{1});
        sig = 100*sqrt(b/100*(1 - b/100)/N);
        verifyLessThan(tc, abs(a - b), 4*sqrt(2)*sig + 0.02*b, ...
            sprintf('%s %s: K1 %.3f %% vs far %.3f %%', M.iface.kind, f{1}, a, b));
    end
    verifyLessThan(tc, sum(Ea.pct.IW), 0.01, 'IW negligible at d_src');
    verifyEqual(tc, sum(Eb.pct.IW), 0, 'no IW from the far path');
end
end

% ----------------------------------------------------------------------------
function testIWFractionVsDistance(tc)
% IW share of a vertical force vs h/lambda_S.
N = tc.TestData.N;
for n = [1 2]
    M = tc.TestData.M{n};  I = tc.TestData.I{n};
    for hl = [0 0.05 0.1 0.25 0.5 1 2 3]
        zs = hl*2*pi;                                    % lambda_S = 2 pi at beta = omega = 1
        E  = observeLamb(M, initializeParticlesLamb(M, lamb.PointSource('force', [0;0;1], zs), N));
        EP = lamb.energyPartition(I, lamb.PointSource('force', [0;0;1], zs), 1, 'CheckBalance', false);
        frac(tc, sum(E.pct.IW), EP.pct.ifTotal, N, sprintf('%s h/lambda %g', I.kind, hl));
        if zs >= M.dsrc, verifyEqual(tc, sum(E.pct.IW), 0); end
    end
end
end

% ---------------------------------------------------------------------------- helpers
function D = direct(I, src, k, ph, wv)
% outgoing amplitude of channel wv at nodes k and azimuths ph, straight from the solver
amp = lamb.incidentAmplitudes(src, I, k, ph, 1, true);
x = I.solve(amp, k, 1);
D = x.(wv.field);
if ~isempty(wv.away), D = D + amp.(wv.away); end
end

function frac(tc, a, b, N, msg)
p = b/100;
verifyLessThan(tc, abs(a - b), 4*100*sqrt(max(p*(1 - p), 1/N)/N), msg);
end

function chi2(tc, obs, expc, msg)
k = expc > 5;
x2 = sum((obs(k) - expc(k)).^2./expc(k));
dof = nnz(k) - 1;
pval = 1 - gammainc(x2/2, dof/2);
verifyGreaterThan(tc, pval, 1e-3, sprintf('%s: chi2 = %.1f, dof %d', msg, x2, dof));
end
