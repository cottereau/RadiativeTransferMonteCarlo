function out = lambBulkTMatrixRatio()
%LAMBBULKTMATRIXRATIO  Bulk scattering rates, T-matrix with S(q) vs the RTE's Born (PY Phi), per mode
%   out.k = [kP kS] = Sigma_T/Sigma_B (total, per incident mode),
%   out.kTr = the same ratio for the transport cross section (int sigma (1 - cos th)), reported only.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
f0 = 500e3;  vb = [4403 2395];  vm = [3950 2250 2050];
D = '/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/';
d = load([D 'esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat']);
arqs = arrayfun(@(i) sprintf('%sRaw/sphere_centers_45P_LSMETHOD_R%d.dat', D, i), 1:10, 'UniformOutput', false);
[qg, Sg] = TMatrix.structureFactor(arqs, 2*pi/0.15, 2*2*pi*f0/vm(2)*1.05, 80, 200);
sd = sqrt([d.Var_lam_lam, d.Var_mu_mu, d.Var_rho_rho]);  mn = [d.Mean_lam, d.Mean_mu, d.Mean_rho];
cr = [d.Var_lam_mu/sqrt(d.Var_lam_lam*d.Var_mu_mu), d.Var_lam_rho/sqrt(d.Var_lam_lam*d.Var_rho_rho), ...
      d.Var_mu_rho/sqrt(d.Var_mu_mu*d.Var_rho_rho)];  cr(cr > 1) = 1;
T = MaterialClass;  T.acoustics = false;  T.vp = vb(1);  T.vs = vb(2);  T.rho = mn(3);  T.Frequency = f0;
T.SpectralLaw = 'tmatrix';  T.SpectralParam = struct('SphereRadius', 4e-3, 'SphereVolumeFraction', d.phi_fases(3));
T.SpectralParam.HostPhase = struct('lam', d.Lame_Lambda(1), 'mu', d.Lame_Mu(1), 'rho', d.Rho(1));
T.SpectralParam.InclusionPhase = struct('lam', d.Lame_Lambda(3), 'mu', d.Lame_Mu(3), 'rho', d.Rho(3));
T.SpectralParam.StructureFactor = @(q) interp1(qg, Sg, min(max(q, qg(1)), qg(end)), 'linear', 'extrap');
T.CalcSigma;
B = MaterialClass;  B.acoustics = false;  B.vp = vb(1);  B.vs = vb(2);  B.rho = mn(3);  B.Frequency = f0;
B.coefficients_of_variation = sd./mn;  B.correlation_coefficients = cr;
[B.Phi, B.CorrelationLength] = lambMonodispersePhi(0.40, 8e-3);  B.CalcSigma;
th = linspace(0, pi, 4001)';  w = 2*pi*sin(th);
S = @(M, i, c) trapz(th, w.*c.*(M.sigma{i, 1}(th) + M.sigma{i, 2}(th)));
for i = 1:2
    sB(i) = S(B, i, 1);  sT(i) = S(T, i, 1);  tB(i) = S(B, i, 1 - cos(th));  tT(i) = S(T, i, 1 - cos(th));
end
out.SigB = sB;  out.SigT = sT;  out.k = sT./sB;  out.kTr = (tT./tB);
fprintf('Sigma P/S Born(PY) %.4g / %.4g 1/s (RTE /bulk/rate 2.358e5 / 2.796e5), T-matrix %.4g / %.4g\n', sB, sT);
fprintf('LAMB_BULK_F = %.4f,%.4f (total); transport ratio %.4f / %.4f (reported)\n', out.k, out.kTr);
end
