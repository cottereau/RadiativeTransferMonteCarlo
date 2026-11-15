function out = testLambDepthCorrelation()
%TESTLAMBDEPTHCORRELATION  lambDepthCorr for any Phi.
%   out = testLambDepthCorrelation()                                (~1 min)
%
%   (1) The numerical branch, fed the Gaussian and exponential Phi of MaterialClass, matches the
%       closed forms: max |g_num - g_closed| / max |g_closed| < 1e-4 over real and complex K
%       (Im K >= 0), y from 0 to 10, dk from 0 to 2.5, k_S a = 0.5, 1, 3.
%   (2) Monodisperse spheres (Percus-Yevick, eta 0.40, D 8 mm at 500 kHz, vs 2962 m/s): far
%       from the interface and for real K, g -> Shat(sqrt(dk^2 + K^2)); pass < 1e-3 of Shat(0).
%       Phi from lambMonodispersePhi (spectral route).
%   (3) Monodisperse: lambDepthCorr (rational fit, closed form) vs an independent quadrature
%       reference (DCT table of C + linear Filon in zeta, below): < 1e-4 of max |g|, K and y as (1). Reported, not gated: 4 pi int x^2 Phi = 1,
%       Phi(0) = 1/(6 pi^2) (the Lc convention), and MaterialClass.MonoDisperseSphere for reference.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
Kr = -3:0.25:3;  K = [Kr, Kr + 0.1i, Kr + 0.5i, Kr + 2i].';
dk = [0 0.5 1 2 2.5];
out = struct('law', {}, 'a', {}, 'err', {}, 'pass', {});
for law = {'gaussian', 'exp'}
    for a = [0.5 1 3]
        mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [sqrt(3) 1], [0.1 0.1 0.1], [0 0 0], law{1}, a);
        mc.CalcSigma;
        het = struct('Phi', mc.Phi, 'a', a, 'law', law{1});  hn = het;  hn.law = 'numeric';
        e = 0;  gmax = 0;
        for y = [0, 0.3*a, a, 3*a, 10]
            g0 = lambDepthCorr(het, K, y, dk);  g1 = lambDepthCorr(hn, K, y, dk);
            e = max(e, max(abs(g1(:) - g0(:))));  gmax = max(gmax, max(abs(g0(:))));
        end
        r = e/gmax;
        out(end + 1) = struct('law', law{1}, 'a', a, 'err', r, 'pass', r < 1e-4); %#ok<AGROW>
        fprintf('(1) %-8s k_S a = %3.1f: max error / max |g| = %.1e  %s\n', law{1}, a, r, pf(r < 1e-4));
    end
end

vs = 2962.1;  L0 = vs/(2*pi*500e3);  D = 8e-3/L0;
[Phi, a] = lambMonodispersePhi(0.40, D);
x = [linspace(0, 50, 50001), logspace(log10(50.001), 6, 20000)];
fprintf('(2) monodisperse (lambMonodispersePhi): D = %.2f, Lc = %.3f (units vs/omega), Lc/D = %.3f\n', D, a, a/D);
fprintf('    4 pi int x^2 Phi = %.4f (1),  6 pi^2 Phi(0) = %.4f (1),  continuity at k = 0.05: %.1e\n', ...
        4*pi*trapz(x, x.^2.*Phi(x)), 6*pi^2*Phi(0), abs(Phi(0.05*2*a/D*(1 - 1e-9)) - Phi(0.05*2*a/D*(1 + 1e-9)))/Phi(0));
mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [4814.4/vs 1], [0.1 0.1 0.1], [0 0 0], 'monodispersesphere', 1);
mc.SpectralParam = struct('rhoS', 0.40, 'Diam', D);  mc.CalcSigma;
fprintf('    (info) MaterialClass.MonoDisperseSphere: Lc = %.3f, 6 pi^2 Phi(0) = %.4f\n', mc.CorrelationLength, 6*pi^2*mc.Phi(0));
mc = struct('Phi', Phi);
het = struct('Phi', mc.Phi, 'a', a, 'law', 'monodispersesphere');
Sh = @(q) (2*pi)^3*a^3*het.Phi(a*q);
Kr = (-2.5:0.1:2.5).';
g = lambDepthCorr(het, Kr, 200, dk);
r = max(abs(g - Sh(sqrt(dk.^2 + Kr.^2))), [], 'all')/Sh(0);
out(end + 1) = struct('law', 'monodispersesphere', 'a', a, 'err', r, 'pass', r < 1e-3);
fprintf('    far field g -> Shat(sqrt(dk^2 + K^2)): max error / Shat(0) = %.1e  %s\n', r, pf(r < 1e-3));
gs = lambDepthCorr(het, K, 0.5*a, dk);
fprintf('    finite at the interface region: %s\n', pf(all(isfinite(gs(:)))));
out(end).pass = out(end).pass && all(isfinite(gs(:)));
% (3) rational closed form vs the quadrature reference (DCT table + Filon), near the interface
e = 0;  gmax = 0;
for y = [0, 0.3*a, a, 3*a, 10]
    gq = numericG(depthTable(het, max(dk), y), K, y, dk);  gr = lambDepthCorr(het, K, y, dk);
    e = max(e, max(abs(gr(:) - gq(:))));  gmax = max(gmax, max(abs(gq(:))));
end
r = e/gmax;
out(end + 1) = struct('law', 'monodispersesphere (vs quadrature)', 'a', a, 'err', r, 'pass', r < 1e-4);
fprintf('(3) monodisperse, rational vs quadrature: max error / max |g| = %.1e  %s\n', r, pf(r < 1e-4));
fprintf('ALL: %s\n', pf(all([out.pass])));
end

function s = pf(c)
s = 'FAIL';  if c, s = 'PASS'; end
end

% ------------------------------------------------------------------------------------------
function T = depthTable(het, dkMax, yMax)
% REFERENCE (test only): C(dk, zeta) by DCT-I on a uniform grid; g by linear Filon in zeta
a = het.a;  h = a/300;  Q = pi/h;  tol = 1e-8;
ddk = 0.025/a;  dk = (0:ceil(1.2*dkMax/ddk) + 3).'*ddk;    % S(q) peaks of dense packings need it
Zm = max(40*a, 2.2*yMax);
while true
    N = round(Zm/h);  q = (0:N)*(Q/N);
    C = zeros(numel(dk), N + 1);
    for r0 = 1:16:numel(dk)                                         % 16 rows at a time (RSS)
        rr = r0:min(r0 + 15, numel(dk));
        f = (2*pi)^3*a^3*het.Phi(a*sqrt(dk(rr).^2 + q.^2));
        if any(~isfinite(f(:))), error('lambDepthCorr:Phi', 'het.Phi is not finite on [0, %g]', a*Q*1.2); end
        Y = real(fft([f, f(:, end - 1:-1:2)], [], 2));            % DCT-I by FFT
        C(rr, :) = Y(:, 1:N + 1)*(Q/N)/(2*pi);                      % zeta_m = m h, m = 0..N
    end
    last = find(max(abs(C), [], 1) > tol*abs(C(1, 1)), 1, 'last');
    last = max(last, ceil(yMax/h));
    if last < N/2 || Zm >= max(320*a, 2.2*yMax), break, end        % images at 2 Zm: keep <= Zm/2
    Zm = 2*Zm;
end
if last >= N/2
    warning('lambDepthCorr:tail', 'C(dk, zeta) not below %g of C(0, 0) by %g a; cut there', tol, Zm/2/a);
    last = floor(N/2);
end
z = (0:last)*h;  C = C(:, 1:last + 1);
T = struct('dk', dk, 'ddk', ddk, 'z', z, 'h', h, 'C', C);
end

function g = numericG(T, K, y, dk)
% g = int_0^Z e^{iK zeta} C dzeta + int_0^y e^{-iK zeta} C dzeta, C piecewise linear in zeta.
% g is linear in C: integrate the table rows dk_j for every distinct (K, y) with one matrix
% product, then combine the rows with 4-point Lagrange weights in dk.
sz = size(K + y + dk);
K = reshape(K + zeros(sz), [], 1);  y = reshape(min(y + zeros(sz), T.z(end)), [], 1);
dk = reshape(dk + zeros(sz), [], 1);
u = dk/T.ddk;  j0 = min(max(floor(u) - 1, 0), numel(T.dk) - 4);  t = u - j0;
W = [-(t - 1).*(t - 2).*(t - 3)/6, t.*(t - 2).*(t - 3)/2, -t.*(t - 1).*(t - 3)/2, t.*(t - 1).*(t - 2)/6];
J = j0 + (1:4);                                                     % table rows, n x 4
g = complex(zeros(numel(K), 1));
[yu, ~, iy] = unique(y);
for b = 1:numel(yu)
    sel = find(iy == b);
    [Ku, ~, ik] = unique(K(sel));
    [js, ~, ij] = unique(J(sel, :));                                % rows needed
    G = complex(zeros(numel(js), numel(Ku)));
    for c0 = 1:32:numel(Ku)                                         % E: 32 x S at a time (RSS)
        cc = c0:min(c0 + 31, numel(Ku));
        G(:, cc) = rowsIntegral(T, js, Ku(cc), yu(b));
    end
    g(sel) = sum(W(sel, :).*G(sub2ind(size(G), reshape(ij, [], 4), repmat(ik, 1, 4))), 2);
end
g = reshape(g, sz);
end

function G = rowsIntegral(T, js, K, y)
% the two Filon integrals of the table rows js (nj x nK), y scalar
h = T.h;  z = T.z;  S = numel(z) - 1;  C = T.C(js, :);  K = K(:);
E = exp(1i*K.*z(1:S));
[A, B] = hatW(1i*K*h);
G = h*((C(:, 1:S)*E.').*A.' + (C(:, 2:S + 1)*E.').*B.');
nf = min(floor(y/h + 1e-12), S);                                    % full lower segments
if nf > 0
    E = exp(-1i*K.*z(1:nf));
    [A, B] = hatW(-1i*K*h);
    G = G + h*((C(:, 1:nf)*E.').*A.' + (C(:, 2:nf + 1)*E.').*B.');
end
Lp = y - nf*h;
if Lp > 0 && nf < S                                                 % partial segment [nf h, y]
    c0 = C(:, nf + 1);  cy = c0 + (C(:, nf + 2) - c0)*Lp/h;
    [A, B] = hatW(-1i*K*Lp);  e = exp(-1i*K*z(nf + 1));
    G = G + Lp*(c0*(e.*A).' + cy*(e.*B).');
end
end

function [A, B] = hatW(th)
% A = int_0^1 (1 - u) e^{th u} du,  B = int_0^1 u e^{th u} du (series for small |th|)
B = exp(th)./th - (exp(th) - 1)./th.^2;  A = (exp(th) - 1)./th - B;
s = abs(th) < 1e-2;  t = th(s);
B(s) = 1/2 + t/3 + t.^2/8 + t.^3/30;  A(s) = 1/2 + t/6 + t.^2/24 + t.^3/120;
end
