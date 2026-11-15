function out = lambK3TMatrixGram(h5)
%LAMBK3TMATRIXGRAM  K3 of the top and of the wall skin with the T-matrix sigma(theta) inside the Rayleigh Gram
%   out = lambK3TMatrixGram('/Volumes/Data/RTECilindro/real500opt_cylreal_dslab2_N900k.h5')
%   Effective spectrum Phi_T(q) = Phi_PY(q) rho(q), rho(q) = sigma_T^SS / sigma_B^SS at q = 2 kS sin(theta/2) (physical q,
%   each model at its own kS; Born with the same PY Phi as the RTE). K3 rate from lambScatteringModel with het.Phi = Phi_T:
%     top  optical background (vp/vs 4403/2395), bulk cv          -> out.kTop  = mu_T/mu   (LAMB_TOP_K3F)
%     skin mortar half-space, skin cv, g(z) as lambWallK3           -> out.kWall = mu_T/cur  (LAMB_WALL_K3F)
%   ponytail: rho of the S->S channel only, applied to the whole Gram; constant beyond q = 2 kS (K3 reaches kR + kS).
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
warning('off', 'MATLAB:nearlySingularMatrix');
f0 = 500e3;  w0 = 2*pi*f0;  vb = [4403 2395];  vm = [3950 2250 2050];  L0 = vb(2)/w0;  Lm = vm(2)/w0;
D = '/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/';
d = load([D 'esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat']);  FDP = load([D 'Data_inter_0.mat']);
arqs = arrayfun(@(i) sprintf('%sRaw/sphere_centers_45P_LSMETHOD_R%d.dat', D, i), 1:10, 'UniformOutput', false);
[qg, Sg] = TMatrix.structureFactor(arqs, 2*pi/0.15, 2*2*pi*f0/vm(2)*1.05, 80, 200);
sd = sqrt([d.Var_lam_lam, d.Var_mu_mu, d.Var_rho_rho]);  mn = [d.Mean_lam, d.Mean_mu, d.Mean_rho];
cr = [d.Var_lam_mu/sqrt(d.Var_lam_lam*d.Var_mu_mu), d.Var_lam_rho/sqrt(d.Var_lam_lam*d.Var_rho_rho), ...
      d.Var_mu_rho/sqrt(d.Var_mu_mu*d.Var_rho_rho)];  cr(cr > 1) = 1;
lm = vm(3)*(vm(1)^2 - 2*vm(2)^2);  mm = vm(3)*vm(2)^2;
cvB = sd./mn;  cvS = sd./[lm mm vm(3)];
th = linspace(0, pi, 4001)';  sp = 2*pi*sin(th);
% --- T-matrix sigma_SS (mortar host, kS = w/2250) ------------------------------------------------
T = MaterialClass;  T.acoustics = false;  T.vp = vb(1);  T.vs = vb(2);  T.rho = mn(3);  T.Frequency = f0;
T.SpectralLaw = 'tmatrix';  T.SpectralParam = struct('SphereRadius', 4e-3, 'SphereVolumeFraction', d.phi_fases(3));
T.SpectralParam.HostPhase = struct('lam', d.Lame_Lambda(1), 'mu', d.Lame_Mu(1), 'rho', d.Rho(1));
T.SpectralParam.InclusionPhase = struct('lam', d.Lame_Lambda(3), 'mu', d.Lame_Mu(3), 'rho', d.Rho(3));
T.SpectralParam.StructureFactor = @(q) interp1(qg, Sg, min(max(q, qg(1)), qg(end)), 'linear', 'extrap');
T.CalcSigma;  sT = T.sigma{2, 2}(th);  qT = 2*w0/vm(2)*sin(th/2);
[PhiP, LcP] = lambMonodispersePhi(0.40, 8e-3);                    % physical Lc (m), as the RTE's PY
cases = struct('name', {'top', 'skin'}, 'v', {[vb mn(3)], vm}, 'cv', {cvB, cvS});
for c = 1:2
    B = MaterialClass;  B.acoustics = false;  B.vp = cases(c).v(1);  B.vs = cases(c).v(2);  B.rho = cases(c).v(3);
    B.Frequency = f0;  B.coefficients_of_variation = cases(c).cv;  B.correlation_coefficients = cr;
    B.Phi = PhiP;  B.CorrelationLength = LcP;  B.CalcSigma;
    sB = B.sigma{2, 2}(th);  qB = 2*w0/cases(c).v(2)*sin(th/2);
    qq = linspace(0, min(qT(end), qB(end)), 2001)';
    r = interp1(qT, sT, qq, 'pchip')./interp1(qB, sB, qq, 'pchip');  r(1) = r(2);
    cases(c).rho = @(q) interp1(qq, r, min(q, qq(end)), 'pchip');
    cases(c).V3 = trapz(th, sp.*sB.*cases(c).rho(qB))/trapz(th, sp.*sT) - 1;    % int sigma_B rho vs Sigma_T^SS
    cases(c).SigB = trapz(th, sp.*sum([B.sigma{2, 1}(th), sB], 2));
    cases(c).rq = [qq(1:400:end)'/(w0/cases(c).v(2)); r(1:400:end)'];      % rho at q/kS = 0, .4, ..., 2
    fprintf('%s: Sigma_S Born(PY) %.4g 1/s; V3 int sigma_B rho / Sigma_T^SS - 1 = %+.2e; rho at q/kS %s = %s\n', ...
            cases(c).name, cases(c).SigB, cases(c).V3, mat2str(cases(c).rq(1, :), 2), mat2str(cases(c).rq(2, :), 3));
end
fprintf('Sigma_S T-matrix S(q) %.4g 1/s (V2: Born bulk with the imported PSDF was 2.841e5, skin 1.082e6)\n', ...
        trapz(th, sp.*sum([T.sigma{2, 1}(th), sT], 2)));
% --- K3 rates (B12 model units, per L0) ---------------------------------------------------------
gz = [0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5]*1e-3;  gv = [0.03 0.16 0.36 0.57 0.76 0.90 0.98 1];
g = @(z) interp1([0 gz], [gv(1) gv], z, 'linear', 1);
[Phi, a] = lambMonodispersePhi(0.40, 8e-3/L0);
H = struct('Phi', Phi, 'a', a, 'cv', cvB, 'corr', cr, 'law', 'mono');
I0 = iw(vb(1)/vb(2), H);  muH5 = h5read(h5, '/iwT1/mu');
out.V1top = abs(I0.mu - muH5)/muH5;  cur = sum(I0.wz.*I0.nsig.*g(I0.z*L0));
H.Phi = @(x) Phi(x).*cases(1).rho(x/(a*L0));  I1 = iw(vb(1)/vb(2), H);
out.muTop = [I0.mu, I1.mu];  out.kTop = I1.mu/I0.mu;
fprintf('top: mu Born %.5g (h5 %.5g, V1 rel %.1e), T-matrix Gram %.5g -> kTop %.4f\n', I0.mu, muH5, out.V1top, I1.mu, out.kTop);
[Phi, a] = lambMonodispersePhi(0.40, 8e-3/Lm);
H = struct('Phi', Phi, 'a', a, 'cv', cvS, 'corr', cr, 'law', 'mono');
S0 = iw(vm(1)/vm(2), H);  sk0 = sum(S0.wz.*S0.nsig.*g(S0.z*Lm))*L0/Lm;
H.Phi = @(x) Phi(x).*cases(2).rho(x/(a*Lm));  S1 = iw(vm(1)/vm(2), H);
sk1 = sum(S1.wz.*S1.nsig.*g(S1.z*Lm))*L0/Lm;
out.V1skin = abs(sk0 - 0.1216)/0.1216;  out.muSkin = [sk0, sk1];  out.cur = cur;  out.kWall = sk1/cur;
fprintf('skin: mu Born %.5g (B14 0.1216, V1 rel %.1e), T-matrix Gram %.5g; wall now %.5g -> kWall %.4f (B14 ratio of Sigma: 0.42)\n', ...
        sk0, out.V1skin, sk1, cur, out.kWall);
out.cases = cases;
end

function T = iw(alpha, het)
% iwT of the free surface of a unit-vs half-space (vp/vs alpha) with random medium het (as lambWallK3)
M = lambScatteringModel(LambModel(lamb.Interface(lamb.Medium(1, alpha, 1)), 1), het, struct(), 'dslab', 0);
T = M.iwT(1);
end
