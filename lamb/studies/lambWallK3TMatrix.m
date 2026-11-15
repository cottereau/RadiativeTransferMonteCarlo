% lambWallK3TMatrix: T-matrix / Born ratio of the S scattering rate in the mortar skin at 500 kHz.
% K3 of the Rayleigh is S-dominated, so mu_T = mu_Born,skin (lambWallK3, 0.122 per L0) x Sigma_S^T / Sigma_S^Born, with
% Born on the mortar background (cv = realization std / mortar means, PSDF of the realization) and T-matrix of a glass
% sphere in mortar (MaterialClass calcSigmaTMatrix) with the realization S(q) and with S = 1 (sparse skin).
% Setup as ComparacaoRTESEM/sigmaPmodelo.m. ponytail: one frequency, variance of the skin enters both through g alike.
lib = fileparts(mfilename('fullpath'));  addpath(fullfile(lib, '..', '..'));  AddRTMCLib(fullfile(lib, '..', '..'), false);
warning('off', 'MATLAB:nearlySingularMatrix');
f0 = 500e3;  vm = [3950 2250 2050];
data = load('/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat');
FDP = load('/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/Data_inter_0.mat');
raw = '/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/Raw/';
arqs = arrayfun(@(i) sprintf('%ssphere_centers_45P_LSMETHOD_R%d.dat', raw, i), 1:10, 'UniformOutput', false);
[qg, Sg] = TMatrix.structureFactor(arqs, 2*pi/0.15, 2*2*pi*f0/2250*1.05, 80, 200);
Sfun = @(q) interp1(qg, Sg, min(max(q, qg(1)), qg(end)), 'linear', 'extrap');
th = linspace(0, pi, 4001)';
lm = vm(3)*(vm(1)^2 - 2*vm(2)^2);  mm = vm(3)*vm(2)^2;
ets = [data.Var_lam_mu/sqrt(data.Var_lam_lam*data.Var_mu_mu), data.Var_lam_rho/sqrt(data.Var_lam_lam*data.Var_rho_rho), ...
       data.Var_mu_rho/sqrt(data.Var_mu_mu*data.Var_rho_rho)];  ets(ets > 1) = 1;
names = {'Born skin', 'T-matrix S(q)', 'T-matrix S=1', 'Born bulk'};  SigS = zeros(1, 4);  PSfr = zeros(1, 4);
vb = [4403 2395 data.Mean_rho];                                      % B15 1.4: optical background of the bulk/top
for im = 1:4
    mat = MaterialClass;  mat.acoustics = false;  mat.vp = vm(1);  mat.vs = vm(2);  mat.rho = vm(3);  mat.Frequency = f0;
    if im == 4
        mat.vp = vb(1);  mat.vs = vb(2);  mat.rho = vb(3);
        mat.coefficients_of_variation = [sqrt(data.Var_lam_lam)/data.Mean_lam, sqrt(data.Var_mu_mu)/data.Mean_mu, sqrt(data.Var_rho_rho)/data.Mean_rho];
        mat.correlation_coefficients = ets;
        R = squeeze(mean(FDP.autoco, 2));  R = R(1, :);  R(end) = 0;  mat.ImportPSDF(R, FDP.r);
    elseif im == 1
        mat.coefficients_of_variation = [sqrt(data.Var_lam_lam)/lm, sqrt(data.Var_mu_mu)/mm, sqrt(data.Var_rho_rho)/vm(3)];
        mat.correlation_coefficients = ets;
        R = squeeze(mean(FDP.autoco, 2));  R = R(1, :);  R(end) = 0;  mat.ImportPSDF(R, FDP.r);
    else
        mat.SpectralLaw = 'tmatrix';  mat.SpectralParam = struct('SphereRadius', 4e-3, 'SphereVolumeFraction', data.phi_fases(3));
        mat.SpectralParam.HostPhase = struct('lam', data.Lame_Lambda(1), 'mu', data.Lame_Mu(1), 'rho', data.Rho(1));
        mat.SpectralParam.InclusionPhase = struct('lam', data.Lame_Lambda(3), 'mu', data.Lame_Mu(3), 'rho', data.Rho(3));
        if im == 2, mat.SpectralParam.StructureFactor = Sfun; else, mat.SpectralParam.StructureFactor = @(q) ones(size(q)); end
    end
    mat.CalcSigma;
    S = zeros(2);  for i = 1:2, for j = 1:2, S(i, j) = trapz(th, 2*pi*sin(th).*mat.sigma{i, j}(th)); end, end
    SigS(im) = sum(S(2, :));  PSfr(im) = S(2, 1)/SigS(im);
end
fprintf('host check: realization mortar lam/mu/rho %.4g/%.4g/%.4g vs used %.4g/%.4g/%.4g\n', ...
        data.Lame_Lambda(1), data.Lame_Mu(1), data.Rho(1), lm, mm, vm(3));
muB = 0.1216;  muCur = 0.0359;  muSEM = 0.0359*0.63;                % lambWallK3 (B12 units); SEM: B14 (b) e-fold
for im = 1:3
    r = SigS(im)/SigS(1);
    fprintf('%-14s Sigma_S %.4g 1/s (l_S %.2f mm, S->P %.3f): ratio to Born %.3f -> mu_wall %.4f per L0, f %.2f (SEM e-fold: f %.2f)\n', ...
            names{im}, SigS(im), vm(2)/SigS(im)*1e3, PSfr(im), r, muB*r, muB*r/muCur, muSEM/muCur);
end
fprintf('Born bulk Sigma_S %.4g 1/s (l_S %.2f mm, vs %g): T-matrix S(q)/Born bulk %.3f, S=1/Born bulk %.3f (B15 1.4: top K3 x ratio; SEM top e-fold wants ~0.58)\n', ...
        SigS(4), vb(2)/SigS(4)*1e3, vb(2), SigS(2)/SigS(4), SigS(3)/SigS(4));
