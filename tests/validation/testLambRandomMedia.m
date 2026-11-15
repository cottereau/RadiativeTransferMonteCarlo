function tests = testLambRandomMedia
%TESTLAMBRANDOMMEDIA  Random media (PSD instead of point scatterers).
tests = functiontests(localfunctions);
end

function setupOnce(tc)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
tc.TestData.med = lamb.Medium(1, sqrt(3), 1);                      % beta = omega = 1: k_S = 1
tc.TestData.cv = [0.05 0.08 0.10];                                 % [lambda mu rho]
tc.TestData.corr = [0.5 0.3 0.4];                                  % [r_lm r_lr r_mr]
end

% ----------------------------------------------------------------------------
function testWholeSpaceVsMaterialClass(tc)
% lambBulkScatter random-medium dsigma/dOmega and totals (rates, 1/time) vs the Ryzhik
% cross sections of MaterialClass, for three spectra and k_S a = 0.3, 1, 3.
med = tc.TestData.med;  w = 1;
laws = {'gaussian', 'exp', 'VonKarman'};
th = linspace(0, pi, 37);  ct = cos(th);  ty = 'PS';  c = [med.alpha med.beta];
for L = laws
    for a = [0.3 1 3]
        mc = MaterialClass(struct('dimension', 3), w/(2*pi), 0, [med.alpha med.beta], ...
                           tc.TestData.cv, tc.TestData.corr, L{1}, a);
        if strcmp(L{1}, 'VonKarman'), mc.SpectralParam = struct('nu', 0.5); end
        mc.CalcSigma;
        het = struct('Phi', mc.Phi, 'a', a, 'cv', tc.TestData.cv, 'corr', tc.TestData.corr);
        B = lambBulkScatter('totals', med, het, w);
        for i = 1:2
            for j = 1:2
                ref = mc.sigma{i, j}(th);
                got = c(i)*lambBulkScatter('dsigma', med, het, w, ty(i), ty(j), ct);
                verifyLessThan(tc, max(abs(got - ref))/max(abs(ref)), 1e-6, ...
                    sprintf('%s a %g: dsigma %s->%s', L{1}, a, ty(i), ty(j)));
                S = 2*pi*integral(@(t) mc.sigma{i, j}(t).*sin(t), 0, pi, 'RelTol', 1e-10, 'AbsTol', 0);
                verifyLessThan(tc, abs(c(i)*B.sigma(i, j)/S - 1), 1e-6, ...
                    sprintf('%s a %g: Sigma %s->%s', L{1}, a, ty(i), ty(j)));
            end
        end
    end
end
end

% ----------------------------------------------------------------------------
function testSmallCorrelationLengthIsPointScatterer(tc)
% (a) a -> 0: lambRandomKernels / ((2 pi)^3 a^3 Phi(0)) = lamb.rte.slabKernels with
%     n V^2 dm dm' = C (rank one: fully correlated), every channel and interface wave, three
%     interfaces, both sides, incident body waves of both media and the interface wave.
% (b) identical media (no interface), finite a: summed channels = whole-space totals (testWholeSpaceVsMaterialClass).
s0 = tc.TestData.med;  cv = tc.TestData.cv;
mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [s0.alpha s0.beta], cv, [1 1 1], 'gaussian', 1);
mc.CalcSigma;  a = 1e-4;  f = (2*pi)^3*a^3*mc.Phi(0);
IF = {lamb.Interface(s0), lamb.Interface(s0, lamb.Medium(0.8, 0.9)), ...
      lamb.Interface(s0, lamb.Medium(5, 0.9*sqrt(3), 0.9))};
for c = 1:3
    I = IF{c};  M = LambModel(I, 1);  cells = lambMediumCells(I);
    for m = 1:numel(cells)
        med = I.lower;  if m == 2, med = I.upper; end
        sdv = cv(:).*[med.lambda; med.mu; med.rho];
        hp = struct('V', 1, 'n', 1, 'dlam', sdv(1), 'dmu', sdv(2), 'drho', sdv(3));
        het = struct('Phi', mc.Phi, 'a', a, 'cv', cv, 'corr', [1 1 1]);
        zz = (3 - 2*m)*[0.05 0.4 1.3];
        incs = cells(m).types;
        if numel(cells) == 2, incs{end+1} = cells(3 - m).types{1}; end   % transmitted state
        if ~isempty(M.T.poles), incs{end+1} = 'IW1'; end %#ok<AGROW>
        for inc = incs
            p = 0.4 - 0.1*startsWith(inc{1}, 'P');
            R = lambRandomKernels(M.T, inc{1}, p, 1, zz, het, 'Tflip', M.Tflip);
            Kp = lamb.rte.slabKernels(M.T, inc{1}, p, 1, zz, hp, 'Tflip', M.Tflip);
            msg = sprintf('%s side %d %s', I.kind, m, inc{1});
            for q = fieldnames(Kp.sigma).'
                verifyLessThan(tc, max(abs(R.sigma.(q{1})/f - Kp.sigma.(q{1}))./Kp.total), 1e-6, [msg ' ' q{1}]);
            end
            verifyLessThan(tc, max(abs(R.iw/f - Kp.iw)./Kp.total, [], 'all'), 1e-6, [msg ' IW']);
        end
    end
end
% (b)
I = lamb.Interface(s0, s0);  M = LambModel(I, 1);
for L = {'gaussian', 'VonKarman'}
    for a = [0.3 3]
        mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [s0.alpha s0.beta], cv, tc.TestData.corr, L{1}, a);
        if strcmp(L{1}, 'VonKarman'), mc.SpectralParam = struct('nu', 0.5); end
        mc.CalcSigma;
        het = struct('Phi', mc.Phi, 'a', a, 'cv', cv, 'corr', tc.TestData.corr);
        B = lambBulkScatter('totals', s0, het, 1);
        for inc = {'P1', 'SV1', 'SH1'}
            R = lambRandomKernels(M.T, inc{1}, 0.35, 1, [0.7 2], het, 'Tflip', M.Tflip);
            row = 1 + ~startsWith(inc{1}, 'P');
            toP = R.sigma.P1 + R.sigma.P2;  toS = R.sigma.SV1 + R.sigma.SH1 + R.sigma.SV2 + R.sigma.SH2;
            msg = sprintf('identical media %s a %g %s', L{1}, a, inc{1});
            verifyLessThan(tc, max(abs(toP/B.sigma(row, 1) - 1)), 1e-6, [msg ' -> P']);
            verifyLessThan(tc, max(abs(toS/B.sigma(row, 2) - 1)), 1e-6, [msg ' -> S']);
        end
    end
end
end

% ----------------------------------------------------------------------------
function testExactHalfSpaceDepthIntegral(tc)
% The reference of the q_z report (lambVerticalTransfer): the half-line double depth integral
% int_0^inf int_0^inf e^{i Ka z} e^{-i conj(Kb) z'} C(z - z') dz dz' of lambRandomKernels
% ('Depth','integrated','Qz','exact') equals its pole form (J(Ka) - J(conj Kb))/(Ka - conj Kb),
% by brute-force 2-D quadrature (Gaussian: C in closed form).
for c = [0.01 0.25 2.5]
    for KK = {[0.3+0.5i, 1.2+0.4i], [0.8i, 0.8i], [-1.1+0.7i, 0.2+1.3i]}
        Ka = KK{1}(1);  Kb = KK{1}(2);
        J = @(K) integral(@(q) exp(-c*q.^2).*2*K./(q.^2 - K^2), 0, Inf, 'RelTol', 1e-12, 'AbsTol', 0)/(2*pi);
        pole = (J(Ka) - J(conj(Kb)))/(Ka - conj(Kb));
        Cz = @(zt) exp(-zt.^2/(4*c))/sqrt(4*pi*c);
        Zm = 40/min(imag([Ka Kb]));
        brute = integral2(@(z, zp) exp(1i*Ka*z).*exp(-1i*conj(Kb)*zp).*Cz(z - zp), 0, Zm, 0, Zm, ...
                          'RelTol', 1e-10, 'AbsTol', 1e-14);
        verifyLessThan(tc, abs(pole/brute - 1), 1e-6, sprintf('c %g Ka %s Kb %s', c, num2str(Ka), num2str(Kb)));
    end
end
end

% ----------------------------------------------------------------------------
function testNonlocalDepthKernel(tc)
% The per-depth random-medium kernel ('Qz','nonlocal', lambDepthCorr): (a) its depth integral
% is the exact half-space rate (testExactHalfSpaceDepthIntegral reference), IW1 on the Scholte interface, both media;
% (b) as a -> 0 it is the point scatterer (slabKernels), both laws.
s0 = tc.TestData.med;  cv = tc.TestData.cv;  cr = tc.TestData.corr;
I = lamb.Interface(s0, lamb.Medium(0.8, 0.9));  M = LambModel(I, 1);
n = 24;  i = (1:n-1)';  bb = i./sqrt(4*i.^2 - 1);
[V, D] = eig(diag(bb, 1) + diag(bb, -1));  [x, k] = sort(diag(D));  wx = 2*V(1, k).'.^2;
for L = {'gaussian', 'exp'}
    a = 0.5;
    mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [s0.alpha s0.beta], cv, cr, L{1}, a);  mc.CalcSigma;
    het = struct('Phi', mc.Phi, 'a', a, 'cv', cv, 'corr', cr, 'law', L{1});
    for side = [1 -1]
        Zb = [0 0.5*a 3*a 12 60];  z = [];  wz = [];
        for q = 1:4, z = [z, Zb(q) + (Zb(q+1) - Zb(q))*(x.' + 1)/2]; wz = [wz, (Zb(q+1) - Zb(q))*wx.'/2]; end %#ok<AGROW>
        Lk = lambRandomKernels(M.T, 'IW1', [], 1, side*z, het, 'Qz', 'nonlocal');
        E = lambRandomKernels(M.T, 'IW1', [], 1, side*1e-6, het, 'Depth', 'integrated', 'Qz', 'exact');
        verifyLessThan(tc, abs(sum(wz.*Lk.total)/E.total - 1), 1e-8, sprintf('%s side %d: depth integral', L{1}, side));
    end
    % (b) point limit, fully correlated, lower medium
    a = 1e-4;
    mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [s0.alpha s0.beta], cv, [1 1 1], L{1}, a);  mc.CalcSigma;
    het = struct('Phi', mc.Phi, 'a', a, 'cv', cv, 'corr', [1 1 1], 'law', L{1});
    sdv = cv(:).*[s0.lambda; s0.mu; s0.rho];
    hp = struct('V', 1, 'n', 1, 'dlam', sdv(1), 'dmu', sdv(2), 'drho', sdv(3));
    for inc = {'P1', 'SV1', 'IW1'}
        R = lambRandomKernels(M.T, inc{1}, 0.35, 1, [0.05 0.7], het, 'Qz', 'nonlocal');
        Kp = lamb.rte.slabKernels(M.T, inc{1}, 0.35, 1, [0.05 0.7], hp);
        f = (2*pi)^3*a^3*mc.Phi(0);
        verifyLessThan(tc, max(abs(R.total/f - Kp.total)./Kp.total), 1e-6, sprintf('%s %s: point limit', L{1}, inc{1}));
    end
end
end

% ----------------------------------------------------------------------------
function testReweightedEmissionIsUnbiased(tc)
% lambEmitLocal with psd: events emitted from a random-medium component form (SV in-cell form of
% lambRandomForms at (k, z)) through the point-limit proposal and reweighting must put, on
% average, the Gram's share of energy into every channel group (P, S of each medium, IW):
% 4 sigma over 2e4 events. Exponential, k_S a = 1; free surface and solid-fluid, both sides.
s0 = tc.TestData.med;  cv = tc.TestData.cv;  cr = tc.TestData.corr;  a = 1;
mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [s0.alpha s0.beta], cv, cr, 'exp', a);  mc.CalcSigma;
het = struct('Phi', mc.Phi, 'a', a, 'cv', cv, 'corr', cr, 'law', 'exp');
cases = {lamb.Interface(s0), 0.4;  lamb.Interface(s0, lamb.Medium(0.8, 0.9)), 0.4;  ...
         lamb.Interface(s0, lamb.Medium(0.8, 0.9)), -0.5};
for c = 1:size(cases, 1)
    [I, z] = cases{c, :};
    M = lambScatteringModel(LambModel(I, 1), het, struct(), 'dslab', 0);
    k = 0.45;  Gr = lambRandomGram(M, het, z, k);  F = lambRandomForms(Gr, M);
    b = find(~cellfun(@isempty, F.Hin), 1, 'last');  Hc = F.Hin{b};
    W = real(sum(Hc.*Gr.G, 'all'));
    H9 = zeros(9);  for j = 1:3, H9 = H9 + Gr.s(:, :, j)*Hc*Gr.s(:, :, j)'; end
    ps = struct('Hc', Hc, 's', Gr.s, 'K', Gr.K, 'k', k, 'ph', 0, 'W', W, 'het', het);
    N = 2e4;
    P = lambEmitLocal(M, repmat(H9, 1, 1, N), z*ones(1, N), zeros(N, 2), ones(N, 1), repmat(ps, 1, N));
    ex = labelGroups(Gr, Hc, 0.5)/W;                               % f = 1/2 (no slab tables)
    gi = 4*ones(P.N, 1);                                           % emitted particle groups
    body = P.mode <= 2;
    gi(body & P.side == 1 & P.mode == 1) = 1;  gi(body & P.side == 1 & P.mode == 2) = 2;
    gi(body & P.side == 2) = 3;
    if ~isempty(I.upper) && I.upper.isFluid, gi(P.mode >= 20) = 3; end   % leaky: fluid P channel
    for g = 1:4
        e = accumarray(P.from(:), P.E.*(gi == g), [N 1]);
        verifyLessThanOrEqual(tc, abs(mean(e) - ex(g)), 4*std(e)/sqrt(N) + 1e-3*abs(ex(g)), ...
            sprintf('%s z %g group %d: %.4f vs %.4f', I.kind, z, g, mean(e), ex(g)));
    end
end
end

function ex = labelGroups(Gr, Hc, fe)
% energy of the form Hc by emitted-particle group (1 P lower, 2 S lower, 3 upper incl. leaky,
% 4 IW) under the coherent labels of lambEmitLocal: direct -> channel type (same medium), via t
% -> type t of the medium of the event (toward z = 0), evanescent-via of an other-medium channel
% -> tunnelling into that channel, leaky peaks -> leaky, evanescent share fe (out / in)
nu = Gr.nu;  m = Gr.m;  ex = zeros(1, 4);
gOf = @(side, isP) (side == 1)*(1 + ~isP) + (side == 2)*3;
tyP = startsWith(Gr.types, 'P');
for ch = Gr.ch
    npc = ch.npc;  nt = npc - 1;  N = size(ch.Q, 3);
    Q = reshape(ch.Q, nu, npc, nu, npc, N);
    P = reshape(sum(sum(reshape(Hc, nu, 1, nu, 1, 1).*Q, 1), 3), npc, npc, N);
    P = real(permute(P, [3 1 2]));                                 % N x npc x npc
    pr = ch.prop;  ev = ~pr;
    Pd = reshape(P(:, 1, 2:end), N, nt);  Pt = P(:, 2:end, 2:end);
    wd = P(:, 1, 1) + sum(Pd.*pr, 2);
    we = sum(Pt.*reshape(ev, N, nt, 1).*reshape(ev, N, 1, nt), [2 3]) + 2*sum(Pd.*ev, 2) + ...
         sum(Pt.*reshape(ev, N, nt, 1).*reshape(pr, N, 1, nt), [2 3]);
    wv = zeros(N, nt);
    for t = 1:nt
        oth = pr;  oth(:, t) = false;
        wv(:, t) = pr(:, t).*(Pt(:, t, t) + Pd(:, t) + sum(reshape(Pt(:, :, t), N, nt).*ev, 2) + ...
                              sum(reshape(Pt(:, t, :), N, nt).*oth, 2));
    end
    lk = false(N, 1);
    if strcmp(ch.C.name, 'Pf') && ~isempty(ch.C.leakMask), lk = any(ch.C.leakMask, 2); end
    ex(3) = ex(3) + sum(wd(lk) + sum(wv(lk, :), 2) + we(lk));
    wd(lk) = 0;  wv(lk, :) = 0;  we(lk) = 0;
    isP = startsWith(ch.name, 'P');
    if ch.same
        b = ch.cell;  wd = wd + fe*we;  wv(:, b) = wv(:, b) + (1 - fe)*we;
        g = gOf(m, isP);  ex(g) = ex(g) + sum(wd);
    else
        g = gOf(3 - m, isP);  ex(g) = ex(g) + sum(we);
    end
    for t = 1:nt, g = gOf(m, tyP(t));  ex(g) = ex(g) + sum(wv(:, t)); end
end
for j = 1:numel(Gr.iwQ)
    npc = size(Gr.iwQ{j}, 1)/nu;
    Gc = reshape(sum(sum(reshape(Gr.iwQ{j}, nu, npc, nu, npc), 2), 4), nu, nu);
    ex(4) = ex(4) + real(sum(Hc.*Gc, 'all'));
end
end
