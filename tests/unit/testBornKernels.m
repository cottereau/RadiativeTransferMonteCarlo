function testBornKernels
%TESTBORNKERNELS  The two independent routes to the Born kernels must agree.
%
%   Path A transcribes Xu et al. (2021) Appendix B (B.1-B.2 for delta-lambda,
%   B.6-B.8 for delta-rho, B.12/B.20 for delta-mu). Path B computes the same
%   kernels from the general Born matrix element and the eigenfunctions, with
%   the bulk direction averaged numerically. They share no algebra.
%
%   This file also pins the one thing the comparison exposed: the relative
%   sign of r1 and r2. It is invisible in delta-rho, where only r1^2 and r2^2
%   appear, but it flips the cross terms r1*dr2 and dr1*r2 that delta-lambda
%   and delta-mu are built from. Before it was fixed the two paths disagreed
%   by factors of 49 and 1600 on lam_P.
%
%   See also BORNKERNELSRAYLEIGH, RAYLEIGHMODEL.
%
%   References:
%     - Xu, Z., Margerin, L. & Mikesell, T.D. (2021), Monte Carlo simulations of coupled
%       body- and Rayleigh-wave multiple scattering in elastic media, Geophys. J. Int. 228,
%       1213-1236. doi:10.1093/gji/ggab370

fprintf('testBornKernels\n');
M = RayleighModel(5.0,3.0,1.0,0.5,0.2,1.0,10);
kR = M.kR;  alpha0 = M.alpha0;  beta0 = M.beta0;

%% 1. the sign convention, fixed by the traction-free surface
% With u = (i*r1, 0, -r2)exp(i kR x) and z positive down, both free-surface
% conditions vanish. With +r2 neither does. Nothing else in the suite pins
% this, so it is asserted here.
h  = 1e-6/kR;
d1 = @(f,z) (-f(z+2*h) + 8*f(z+h) - 8*f(z-h) + f(z-2*h))/(12*h);
r1_0 = M.r1(0);  r2_0 = M.r2(0);
dr1_0 = d1(M.r1,0);  dr2_0 = d1(M.r2,0);

mu0  = beta0^2;                 % rho = 1 in these units
lam0 = alpha0^2 - 2*beta0^2;

shearScale  = abs(kR*max(abs([r1_0 r2_0])));
normalScale = abs(lam0*kR*r1_0) + abs(2*mu0*dr2_0);
shearRes  = abs(dr1_0 - kR*r2_0)/shearScale;
normalRes = abs(lam0*(-kR*r1_0 - dr2_0) - 2*mu0*dr2_0)/normalScale;

assert(shearRes  < 1e-8, 'free-surface shear traction residual %.2e', shearRes);
assert(normalRes < 1e-8, 'free-surface normal traction residual %.2e', normalRes);
% and the other sign really is wrong, so the assertion above has teeth
assert(abs(dr1_0 + kR*r2_0)/shearScale > 0.1, ...
    'both signs satisfy the shear condition: the convention is not pinned');
fprintf('  free surface: shear %.1e, normal %.1e (the +r2 sign fails at %.2f)\n', ...
    shearRes, normalRes, abs(dr1_0 + kR*r2_0)/shearScale);

%% 2. path A against path B
z = [0.05 0.2 0.6 1.2 2.5].';
K = bornKernelsRayleigh(M, z);

% delta-lambda and delta-mu are analytic on both sides: they must agree to
% round-off. The delta-rho kernels carry the angular-average sampling error.
exact = {'lam_P','mu_P'};
noisy = {'rho_P','rho_Sv','rho_Sh','mu_Sv'};
for i = 1:numel(exact)
    a = K.xu.(exact{i});  b = K.born.(exact{i});
    rel = max(abs(b./a - 1));
    assert(rel < 1e-7, '%s: paths differ by %.2e', exact{i}, rel);
    fprintf('  %-7s analytic both ways, max |B/A-1| = %.1e\n', exact{i}, rel);
end
for i = 1:numel(noisy)
    a = K.xu.(noisy{i});  b = K.born.(noisy{i});
    rel = max(abs(b./a - 1));
    assert(rel < 1e-3, '%s: paths differ by %.2e', noisy{i}, rel);
    fprintf('  %-7s angular average,  max |B/A-1| = %.1e\n', noisy{i}, rel);
end

%% 3. a shear wave has no divergence, so delta-lambda cannot couple to it
for f = {'lam_Sv','lam_Sh'}
    v = K.born.(f{1});
    assert(max(abs(v)) < 1e-20, '%s should vanish, got %.2e', f{1}, max(abs(v)));
end
fprintf('  lam_Sv, lam_Sh vanish identically (B.2) to %.1e\n', ...
    max(max(abs(K.born.lam_Sv)), max(abs(K.born.lam_Sh))));

%% 4. the three delta-rho channels exhaust the polarization triad
% (r1^2+r2^2)/3 + (r1^2+4r2^2)/6 + r1^2/2 = r1^2 + r2^2, so Xu's per-channel
% normalisations are a decomposition, not three unrelated constants.
tot = K.xu.rho_P/3 + K.xu.rho_Sv/6 + K.xu.rho_Sh/2;
ref = M.r1(z).^2 + M.r2(z).^2;
rel = max(abs(tot./ref - 1));
assert(rel < 1e-12, 'polarization completeness fails by %.2e', rel);
fprintf('  polarization completeness holds to %.1e\n', rel);

%% 5. mu_Sh: the published B.11 is wrong, and the corrected form agrees
% See the header of bornKernelsRayleigh.m. The Born route reproduces B.9 and
% B.10 exactly angle by angle, so it is the printed B.11 that breaks -- two
% angular factors are missing. Both facts are asserted: the corrected kernel
% must agree with the Born route, and the printed one must NOT, so that this
% record cannot quietly rot if someone edits either path.
a = K.born.mu_Sh;
relFixed = max(abs(a./K.xu.mu_Sh_fixed - 1));
assert(relFixed < 1e-3, ...
    'corrected mu_Sh should match the Born route, differs by %.2e', relFixed);
rPrinted = K.born.mu_Sh ./ K.xu.mu_Sh;
assert(max(rPrinted)/min(rPrinted) > 2, ...
    ['the printed B.11 now agrees with the Born route. If that is real, ', ...
     'the typo note in bornKernelsRayleigh.m must be revisited.']);
fprintf('  mu_Sh   corrected form matches Born to %.1e\n', relFixed);
fprintf('          printed B.11 does not: B/A spans %.2f to %.2f over depth\n', ...
    min(rPrinted), max(rPrinted));

fprintf('all checks passed\n');
end
