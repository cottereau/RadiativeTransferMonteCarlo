function results = testMilneHalfSpace(opts)
%TESTMILNEHALFSPACE  Milne benchmark (Bensoussan-Lions-Papanicolaou 1979, Sec. 1.5): Monte Carlo
%   escape statistics of a conservative, isotropically scattering half-space against
%   Chandrasekhar's H function (omega0 = 1).
%   results = testMilneHalfSpace()                         (~1 min, one thread)
%   results = testMilneHalfSpace('N', 4e5, 'mu0', [0.2 0.7])
%
%   Half-space z < 0, unit mean free path, isotropic scattering, no absorption. A particle
%   enters at z = 0 with direction cosine -mu0 and is followed event by event until it crosses
%   z = 0 outwards (exact crossing, its exit cosine mu is recorded). Reference (Chandrasekhar,
%   Radiative Transfer, Ch. IV-V): exit pdf of mu  p(mu|mu0) = (H(mu0)/2) mu H(mu)/(mu+mu0),
%   and mean exit cosine  E[mu] = H(mu0)/sqrt(3) - mu0,  which is BLP eq. (1.5.22) = (1.5.23):
%   phi_bar/J_in = (3/2)(mu0 + E[mu]) = (sqrt(3)/2) H(mu0).
%   Checks: H moments (alpha0 = 2, alpha1 = 2/sqrt(3), H(1) = 2.90781); E[mu] within 4 sigma;
%   exit histogram chi-square p > 1e-3. Particles still inside after MaxEvents are counted with
%   the Milne (deep) exit mean alpha2/alpha1; their fraction is reported.
%   ponytail: standalone event-by-event walk. propagateParticle has no boundaries (Poisson jumps
%   per time step), so this checks the boundary flux counting and supplies H / R(mu,mu0) for the
%   multi-face Lamb engine, not propagateParticle itself.
%
%   References:
%     - Bensoussan, A., Lions, J.-L. & Papanicolaou, G.C. (1979), Boundary layers and
%       homogenization of transport processes, Publ. RIMS Kyoto Univ. 15, 53-157.
%       doi:10.2977/prims/1195188427
arguments
    opts.N         (1,1) double = 2e5
    opts.mu0       double = [0.1 0.5 0.9]
    opts.MaxEvents (1,1) double = 2e4
    opts.Nbins     (1,1) double = 20
    opts.seed      (1,1) double = 11
end
rng(opts.seed)

% H function, Chandrasekhar's integral form (the fixed-point iteration does not converge
% at omega0 = 1):  ln H(mu) = -(mu/pi) int_0^{pi/2} ln(1 - t cot t) / (cos^2 t + mu^2 sin^2 t) dt
[x, w] = gaussLegendre01(256);
Hof = @(m) arrayfun(@hChandrasekhar, m(:));
H = Hof(x);
alpha0 = w'*H;  alpha1 = w'*(x.*H);  alpha2 = w'*(x.^2.*H);
H1 = Hof(1);
okH = abs(alpha0-2) < 1e-4 && abs(alpha1-2/sqrt(3)) < 1e-4 && abs(H1-2.90781) < 1e-4;
fprintf('H: alpha0 = %.6f (2), alpha1 = %.6f (%.6f), H(1) = %.5f (2.90781)  %s\n', ...
    alpha0, alpha1, 2/sqrt(3), H1, passStr(okH));
muDeep = alpha2/alpha1;                          % exit mean of the deep (Milne) problem

edges = linspace(0, 1, opts.Nbins+1);
[xb, wb] = gaussLegendre01(16);
results = struct('mu0', {}, 'Emc', {}, 'Eth', {}, 'sigma', {}, 'survivors', {}, ...
                 'chi2', {}, 'pchi2', {}, 'pass', {});
for m0 = opts.mu0(:)'
    [muOut, nSurv] = milneWalk(opts.N, m0, opts.MaxEvents);
    Hm0 = Hof(m0);
    Eth = Hm0/sqrt(3) - m0;
    Emc = (sum(muOut) + nSurv*muDeep) / opts.N;
    sig = std(muOut) / sqrt(opts.N);

    % exit histogram against p(mu|mu0), bin integrals by 16-point Gauss-Legendre
    pb = zeros(opts.Nbins, 1);
    for b = 1:opts.Nbins
        mb = edges(b) + (edges(b+1)-edges(b))*xb;
        pb(b) = (edges(b+1)-edges(b)) * (wb' * (mb .* Hof(mb) ./ (mb + m0)));
    end
    pb = pb / sum(pb);
    nb = histcounts(muOut, edges)';
    nExp = numel(muOut) * pb;
    chi2 = sum((nb - nExp).^2 ./ nExp);
    pchi = gammainc(chi2/2, (opts.Nbins-1)/2, 'upper');

    ok = abs(Emc - Eth) < 4*sig && pchi > 1e-3;
    fprintf(['mu0 = %.2f: E[mu] MC %.5f, theory %.5f (diff %.1f sigma); phi_bar/J MC %.5f, ' ...
             'H %.5f; chi2 %.1f/%d (p %.3g); survivors %.2g  %s\n'], m0, Emc, Eth, ...
             (Emc-Eth)/sig, 1.5*(m0+Emc), sqrt(3)/2*Hm0, chi2, opts.Nbins-1, pchi, ...
             nSurv/opts.N, passStr(ok));
    results(end+1) = struct('mu0', m0, 'Emc', Emc, 'Eth', Eth, 'sigma', sig, ...
        'survivors', nSurv/opts.N, 'chi2', chi2, 'pchi2', pchi, 'pass', ok && okH); %#ok<AGROW>
end
fprintf('testMilneHalfSpace: %s\n', passStr(all([results.pass])));
end

function [muOut, nSurv] = milneWalk(N, mu0, maxEvents)
% Event-by-event walk, unit mean free path, isotropic scattering; exact boundary crossing.
z = zeros(N,1);  mu = -mu0*ones(N,1);
muOut = zeros(N,1);  nOut = 0;
for k = 1:maxEvents
    z = z + mu .* (-log(rand(numel(z),1)));
    esc = z > 0;
    nE = nnz(esc);
    muOut(nOut+1:nOut+nE) = mu(esc);  nOut = nOut + nE;
    z = z(~esc);
    mu = 2*rand(numel(z),1) - 1;
    if isempty(z), break, end
end
muOut = muOut(1:nOut);
nSurv = numel(z);
end

function H = hChandrasekhar(mu)
% H(mu) for conservative isotropic scattering; series for 1 - t cot t near t = 0 (cancellation).
g = @(t) (t < 1e-3).*(t.^2/3 + t.^4/45 + 2*t.^6/945) + (t >= 1e-3).*(1 - t.*cot(t));
H = exp(-(mu/pi) * integral(@(t) log(g(t)) ./ (cos(t).^2 + mu^2*sin(t).^2), 0, pi/2, ...
    'AbsTol', 1e-13, 'RelTol', 1e-11));
end

function [x, w] = gaussLegendre01(n)
% Golub-Welsch nodes and weights on [0, 1].
b = (1:n-1) ./ sqrt(4*(1:n-1).^2 - 1);
[V, D] = eig(diag(b,1) + diag(b,-1));
[x, i] = sort(diag(D));
w = (2*V(1,i).^2)' / 2;
x = (x + 1) / 2;
end

function s = passStr(ok)
if ok, s = 'PASS'; else, s = 'FAIL'; end
end
