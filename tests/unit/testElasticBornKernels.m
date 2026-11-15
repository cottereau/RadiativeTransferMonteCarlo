% testElasticBornKernels.m — elastic Born cross-sections of MaterialClass (2-D P-SV and 3-D).
%   (a) every sigma{a,b}(theta) equals an independent evaluation of the general Born
%       formula, sigma_ab = (pi/2) w (k_b Lc)^d <|F_ab|^2> Phi(|k_a p - k_b q| Lc), with
%       F = xr (e.e') - (lambda/rho w^2) xl (kin.e)(kout.e')
%           - (mu/rho w^2) xm [(kin.kout)(e.e') + (kin.e')(kout.e)],
%       averaged over incident and summed over outgoing polarizations (no SH in 2-D);
%       correlated lambda/mu/rho fluctuations, so every cross term is exercised;
%   (b) detailed balance: Sigma_PS / Sigma_SP = (d-1) K^d (equipartition E_S/E_P).
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root); AddRTMCLib(root, false);

cv = [0.1 0.15 0.07]; cc = [0.3 -0.4 0.5];        % (lambda, mu, rho); (lm, lr, mr)
vp = 6; vs = 6/sqrt(3); f = 2; lc = 1;
C  = diag(cv)*[1 cc(1) cc(2); cc(1) 1 cc(3); cc(2) cc(3) 1]*diag(cv);
th = linspace(0.05, pi-0.05, 37);
w = 2*pi*f; k = w./[vp vs]; lam = vp^2 - 2*vs^2; mu = vs^2; K = vp/vs;

for law = {'exp', 'gaussian'}
    for d = [2 3]
        m = MaterialClass(struct('dimension', d), f, false, [vp vs], cv, cc, law{1}, lc);
        m = m.prepareSigma(m, d);

        %% (a) kernels vs the general Born formula
        for a = 1:2
            for b = 1:2
                ref = zeros(size(th));
                for i = 1:numel(th)
                    p = [1 0 0]; q = [cos(th(i)) 0 sin(th(i))];        % x-z scattering plane
                    sv = @(n) [-n(3) 0 n(1)];                          % in-plane S polarization
                    Ein  = {p};  if a == 2, Ein  = {sv(p), [0 1 0]}; end
                    Eout = {q};  if b == 2, Eout = {sv(q), [0 1 0]}; end
                    if d == 2, Ein = Ein(1); Eout = Eout(1); end         % P-SV only
                    kin = k(a)*p; kout = k(b)*q; s = 0;
                    for e = Ein
                        for e2 = Eout
                            g = [-(lam/w^2)*dot(kin, e{1})*dot(kout, e2{1}), ...
                                 -(mu/w^2)*(dot(kin, kout)*dot(e{1}, e2{1}) + dot(kin, e2{1})*dot(kout, e{1})), ...
                                 dot(e{1}, e2{1})];
                            s = s + g*C*g';
                        end
                    end
                    ref(i) = pi/2*w*(k(b)*lc)^d*s/numel(Ein)*m.Phi(norm(kin - kout)*lc);
                end
                err = max(abs(m.sigma{a,b}(th) - ref))/max(abs(ref));
                fprintf('(a) %-8s %dD sigma{%d,%d}: max rel. diff %.1e\n', law{1}, d, a, b, err);
                assert(err < 1e-10, 'Born kernel mismatch: %s, %dD, sigma{%d,%d}', law{1}, d, a, b);
            end
        end

        %% (b) detailed balance
        ratio = m.Sigma(1,2)/m.Sigma(2,1);
        fprintf('(b) %-8s %dD Sigma_PS/Sigma_SP = %.6f, (d-1)K^d = %.6f\n', law{1}, d, ratio, (d-1)*K^d);
        assert(abs(ratio/((d-1)*K^d) - 1) < 1e-3, 'Detailed balance violated: %s, %dD', law{1}, d);
    end
end
fprintf('testElasticBornKernels: all checks passed\n');
