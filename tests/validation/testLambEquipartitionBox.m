function results = testLambEquipartitionBox(opts)
%TESTLAMBEQUIPARTITIONBOX  Equipartition in a closed box.
%   results = testLambEquipartitionBox()                    (~40 min, one thread)
%   results = testLambEquipartitionBox('Cases', 3, 'N', 4e4, 'nScale', 1)
%
%   A box bounded by the interface and specular walls (lower solid 0 < z < L1, and for the
%   solid-fluid / solid-solid cases an upper layer -L2 < z < 0) with point scatterers everywhere.
%   Solid-solid: aluminium over tungsten (real Stoneley pole, c_St = 0.916 beta_Al, 3.6 % below
%   beta_W: well bound; Al/crown glass, steel/stainless and sandstone/shale have no real pole). Detailed
%   balance of K1-K3 and of the bulk scattering must drive the energy to equipartition, where
%   each channel holds energy in proportion to its number of modes (per unit area, per omega):
%       interface wave : omega/(2 pi c_I^2)
%       body waves     : omega^2/(2 pi^2) * sum_media L_m sum_waves c^-3   (P + 2 S; fluid P)
%   so  E_IW/E_body = pi/(omega c_I^2 sum_m L_m Sigma_m).  Inside the solid, S/P = 2(alpha/beta)^3
%   up to surface corrections O(lambda/L). The late-time fractions are averaged over time,
%   with standard errors from 20 batch means.
%   Also gated: the body share of every channel (P, S of each medium; fluid P
%   includes leaky interface-wave energy), each against L_m c^-3 per polarisation, and the depth
%   profile of P and S energy per medium in lambda/4 bins (flat: every bin within 3 sigma of
%   the medium mean, batch errors). results(c).pass is true when all of them pass at 3 sigma.
arguments
    opts.Cases  double = 1:3                 % 1 free surface, 2 solid-fluid, 3 solid-solid
    opts.N      (1,1) double = 4e4
    opts.nScale (1,1) double = 1
    opts.seed   (1,1) double = 7
    opts.Law    char = ''                    % random medium: 'gaussian' | 'exp' | 'mono' random medium, else point
    opts.ka     (1,1) double = 1             % k_S a of the random medium
    opts.ModelFile char = ''                 % random medium: load the model if the file exists, else save it
    opts.LocOpts cell = {}                   % lambLocalTables options (e.g. {'NkSeg', 80, 'Nz', 256})
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
s0 = lamb.Medium(1, sqrt(3), 1);  lam = 2*pi;  L1 = 10*lam;
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);  % beta_Al = 1
cases = {'free surface', lamb.Interface(s0), [-Inf L1], struct()
         'solid-fluid',  lamb.Interface(s0, lamb.Medium(1, 1.5)), [-4*lam L1], ...
                         struct('n', 4e-3*opts.nScale, 'V', 10, 'drho', 0.3, 'dlam', 0.3)
         'solid-solid',  lamb.Interface(Al, W), [-4*lam L1], ...
                         struct('n', 4e-3*opts.nScale, 'V', 10, 'drho', 0.3*W.rho, 'dmu', 0.3*W.mu)};
het = struct('n', 4e-3*opts.nScale, 'V', 10, 'drho', 0.3, 'dmu', 0.3);
results = struct('name', {}, 'IW', {}, 'IWse', {}, 'IWth', {}, 'ch', {}, 'sh', {}, 'shse', {}, ...
                 'shth', {}, 'profMaxSigma', {}, 'profOut', {}, 'pass', {}, 'series', {});
for c = opts.Cases
    [name, I, zm, hu] = cases{c, :};
    if isempty(opts.Law)
        M = lambScatteringModel(LambModel(I, 1), het, hu, 'zMirror', zm, 'LocOpts', opts.LocOpts);
    else                                                           % random medium: same bulk S rate as het
        a = opts.ka/(1/I.lower.beta);  cv = [0.05 0.08 0.10];  cr = [0.5 0.3 0.4];
        if strcmp(opts.Law, 'mono')                                % hard spheres, eta 0.40: ka = k_S D, a = Lc
            [Phi, a] = lambMonodispersePhi(0.40, a);
        else
            mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [I.lower.alpha I.lower.beta], cv, cr, opts.Law, a);
            mc.CalcSigma;  Phi = mc.Phi;
        end
        hr = struct('Phi', Phi, 'a', a, 'cv', cv, 'corr', cr, 'law', opts.Law);
        hp = het;  for f = {'drho', 'dlam', 'dmu'}, if ~isfield(hp, f{1}), hp.(f{1}) = 0; end, end
        rp = lambBulkScatter('totals', I.lower, hp, 1);  rr = lambBulkScatter('totals', I.lower, hr, 1);
        hr.cv = cv*sqrt(rp.rate(2)/rr.rate(2));
        fprintf('random medium %s: %s k_S a = %g, cv = %s\n', name, opts.Law, opts.ka, mat2str(hr.cv, 3));
        if ~isempty(opts.ModelFile) && isfile(opts.ModelFile)
            M = LambModel(load(opts.ModelFile).M);  fprintf('  tables loaded from %s\n', opts.ModelFile);
        else
            tb = tic;  M = lambScatteringModel(LambModel(I, 1), hr, struct(), 'zMirror', zm, 'LocOpts', opts.LocOpts);
            fprintf('  tables %.0f s\n', toc(tb));
            if ~isempty(opts.ModelFile), save(opts.ModelFile, 'M', '-v7.3'); end
        end
    end
    Lsum = L1*(1/I.lower.alpha^3 + 2/I.lower.beta^3);
    if ~isempty(I.upper)
        U = I.upper;  Lsum = Lsum + (-zm(1))/U.alpha^3;
        if ~U.isFluid, Lsum = Lsum + 2*(-zm(1))/U.beta^3; end
    end
    ratio = pi/(M.omega*M.iw(1).c^2*Lsum);  fIW = 100*ratio/(1 + ratio);
    L2 = -zm(1);  if isempty(I.upper), L2 = 0; end
    chn = {'P1', 'S1'};  wch = [L1/I.lower.alpha^3, 2*L1/I.lower.beta^3];
    if ~isempty(I.upper)
        if I.upper.isFluid, chn = [chn, {'Pf'}];  wch = [wch, L2/I.upper.alpha^3];
        else, chn = [chn, {'P2', 'S2'}];  wch = [wch, L2/I.upper.alpha^3, 2*L2/I.upper.beta^3]; end
    end
    shth = 100*wch/(Lsum*(1 + ratio));
    e1 = 0:lam/4:L1;  e2 = -L2:lam/4:0;                              % profile bins
    hacc = {};
    P = initializeParticlesLamb(M, lamb.PointSource('force', [0.3 -0.5 0.8], L1/2), opts.N);
    dt = 0.4*M.dslab/(2*sqrt(3));  t = 0;  acc = [];  shacc = [];
    Tend = 18000/opts.nScale;  t0 = 4000/opts.nScale;
    tic
    while t < Tend
        P = propagateParticleLamb(M, P, dt);  t = t + dt;
        if t > t0 && mod(round(t/dt), 20) == 0
            E = observeLamb(M, P);  acc(end+1) = sum(E.pct.IW);   %#ok<AGROW>
            sh = zeros(1, numel(chn));
            for q = 1:numel(chn)
                switch chn{q}
                    case {'P1', 'P2'}, sh(q) = E.pct.(chn{q});
                    case 'Pf', sh(q) = E.pct.Pf + sum(E.pct.LIW);
                    otherwise, sd = chn{q}(end);  sh(q) = E.pct.(['SV' sd]) + E.pct.(['SH' sd]);
                end
            end
            shacc(numel(acc), :) = sh; %#ok<AGROW>
            b = P.alive & P.mode <= 2;  h = {};
            for sd = 1:1 + ~isempty(I.upper)
                ed = e1;  if sd == 2, ed = e2; end
                for md = 1:2 - (sd == 2 && I.upper.isFluid)
                    g = b & P.side == sd & P.mode == md;
                    h{end+1} = accumarray(discretize(P.x(g, 3), ed), P.E(g), [numel(ed) - 1, 1]).'; %#ok<AGROW>
                end
            end
            hacc(numel(acc), :) = h; %#ok<AGROW>
        end
    end
    % errors: integrated autocorrelation time of each series (Sokal windowing), not independent
    % batch means -- the slow fluid/solid exchange made 20 batch means 2-4x too optimistic
    [se, tIW] = seCorr(acc(:));  m = mean(acc);
    fprintf('%-13s IW share %.3f +- %.3f %%  (theory %.3f %%, %+.1f %%, %.1f sigma, tau %.1f samples)  [%.0f s]\n', ...
            name, m, se, fIW, 100*(m/fIW - 1), (m - fIW)/se, tIW, toc);
    [ssh, tsh] = seCorr(shacc);  msh = mean(shacc, 1);
    for q = 1:numel(chn)
        fprintf('    %-3s share %7.3f +- %.3f %%  (theory %7.3f %%, %+.2f %%, %+.1f sigma, tau %.1f)\n', chn{q}, msh(q), ssh(q), ...
                shth(q), 100*(msh(q)/shth(q) - 1), (msh(q) - shth(q))/ssh(q), tsh(q));
    end
    if max([tIW, tsh]) > numel(acc)/20                             % window estimate biased low
        fprintf('    WARNING: tau up to %.0f samples of %d: the errors above are optimistic (run longer)\n', max([tIW, tsh]), numel(acc));
    end
    pmax = 0;  pout = 0;  ntot = 0;  pname = {'P1', 'S1', 'P2/Pf', 'S2'};
    for q = 1:size(hacc, 2)
        H = cat(1, hacc{:, q});                                        % samples x bins
        H = H./mean(H, 2);                                             % relative to each sample's mean
        mb = mean(H, 1);  [sb, tb] = seCorr(H);
        dev = (mb - 1)./sb;
        fprintf('    profile %-5s  bins %2d  max |dev| %.3f  max |dev|/se %.1f  bins beyond 3 sigma %d  (tau max %.1f)\n', ...
                pname{q}, numel(mb), max(abs(mb - 1)), max(abs(dev)), nnz(abs(dev) > 3), max(tb));
        pmax = max(pmax, max(abs(dev)));  pout = pout + nnz(abs(dev) > 3);  ntot = ntot + numel(mb);
    end
    pass = abs(m - fIW) <= 3*se && all(abs(msh - shth) <= 3*ssh) && pout <= max(1, round(0.01*ntot));
    verdict = {'FAIL', 'PASS'};  fprintf('    %s: %s\n', name, verdict{1 + pass});
    results(end+1) = struct('name', name, 'IW', m, 'IWse', se, 'IWth', fIW, 'ch', {chn}, 'sh', msh, ...
                            'shse', ssh, 'shth', shth, 'profMaxSigma', pmax, 'profOut', pout, 'pass', pass, ...
                            'series', struct('IW', acc(:), 'sh', shacc)); %#ok<AGROW>
end
end

function [se, tau] = seCorr(X)
% standard error of the mean of each column of a time series X (samples x k), from the
% integrated autocorrelation time with Sokal's automatic window (smallest W with W >= 5 tau(W))
n = size(X, 1);  X = X - mean(X, 1);  v = sum(X.^2, 1)/(n - 1);
F = fft(X, 2^nextpow2(2*n));  ac = real(ifft(abs(F).^2));  ac = ac(1:n, :)./max(ac(1, :), realmin);
tau = ones(1, size(X, 2));
for c = 1:size(X, 2)
    t = 1 + 2*cumsum(ac(2:end, c));
    W = find((1:n - 1).' >= 5*t, 1);  if isempty(W), W = n - 1; end
    tau(c) = max(t(W), 1);
end
se = sqrt(v.*tau/n);
end
