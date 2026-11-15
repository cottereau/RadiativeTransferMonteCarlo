function out = lambFefFactors(f0)
%LAMBFEFFACTORS  Derived RTE inputs at frequency f0, no SEM:
%   out.v      Foldy phase velocities [vp vs] (T-matrix, realization S(q))
%   out.kBulk  [kP kS] = Sigma_T/Sigma_B per mode, Born = the RTE's (PY, background out.v)  -> LAMB_BULK_F (B18 rule)
%   out.kWall  skin: (Sigma_S T-matrix / Born skin, imported PSDF as B14) x mu_Born,skin / mu_wall,now  -> LAMB_WALL_K3F (B14)
%   out.L0, out.G (LAMB_WALL_G string in model units), out.cRw = 2072/vs (LAMB_WALL_CR)
%   At 500 kHz it must give kBulk 0.972/0.484, kWall 0.42, v 4403/2395 (B18, B14, B12).
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
warning('off', 'MATLAB:nearlySingularMatrix');
w0 = 2*pi*f0;  vm = [3950 2250 2050];
D = '/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/';
d = load([D 'esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat']);  FDP = load([D 'Data_inter_0.mat']);
arqs = arrayfun(@(i) sprintf('%sRaw/sphere_centers_45P_LSMETHOD_R%d.dat', D, i), 1:10, 'UniformOutput', false);
[qg, Sg] = TMatrix.structureFactor(arqs, 2*pi/0.15, 2*w0/vm(2)*1.05, 80, 200);
sd = sqrt([d.Var_lam_lam, d.Var_mu_mu, d.Var_rho_rho]);  mn = [d.Mean_lam, d.Mean_mu, d.Mean_rho];
cr = [d.Var_lam_mu/sqrt(d.Var_lam_lam*d.Var_mu_mu), d.Var_lam_rho/sqrt(d.Var_lam_lam*d.Var_rho_rho), ...
      d.Var_mu_rho/sqrt(d.Var_mu_mu*d.Var_rho_rho)];  cr(cr > 1) = 1;
lm = vm(3)*(vm(1)^2 - 2*vm(2)^2);  mm = vm(3)*vm(2)^2;
th = linspace(0, pi, 4001)';  w = 2*pi*sin(th);
Sm = @(M, i) trapz(th, w.*(M.sigma{i, 1}(th) + M.sigma{i, 2}(th)));
% T-matrix (glass in mortar, realization S(q)): rates and Foldy velocity
T = MaterialClass;  T.acoustics = false;  T.vp = 4403;  T.vs = 2395;  T.rho = mn(3);  T.Frequency = f0;
T.SpectralLaw = 'tmatrix';  T.SpectralParam = struct('SphereRadius', 4e-3, 'SphereVolumeFraction', d.phi_fases(3));
T.SpectralParam.HostPhase = struct('lam', d.Lame_Lambda(1), 'mu', d.Lame_Mu(1), 'rho', d.Rho(1));
T.SpectralParam.InclusionPhase = struct('lam', d.Lame_Lambda(3), 'mu', d.Lame_Mu(3), 'rho', d.Rho(3));
T.SpectralParam.StructureFactor = @(q) interp1(qg, Sg, min(max(q, qg(1)), qg(end)), 'linear', 'extrap');
[T.sigma, v] = TMatrix.calcSigma(T);  sT = [Sm(T, 1), Sm(T, 2)];
% RTE Born (PY) on the background v
B = MaterialClass;  B.acoustics = false;  B.vp = v(1);  B.vs = v(2);  B.rho = mn(3);  B.Frequency = f0;
B.coefficients_of_variation = sd./mn;  B.correlation_coefficients = cr;
[B.Phi, B.CorrelationLength] = lambMonodispersePhi(0.40, 8e-3);  B.CalcSigma;  sB = [Sm(B, 1), Sm(B, 2)];
% Born skin (mortar background, skin cv, imported PSDF as lambWallK3TMatrix)
K = MaterialClass;  K.acoustics = false;  K.vp = vm(1);  K.vs = vm(2);  K.rho = vm(3);  K.Frequency = f0;
K.coefficients_of_variation = sd./[lm mm vm(3)];  K.correlation_coefficients = cr;
R = squeeze(mean(FDP.autoco, 2));  R = R(1, :);  R(end) = 0;  K.ImportPSDF(R, FDP.r);  K.CalcSigma;
rSkin = sT(2)/Sm(K, 2);
% Born K3 rates (Gram) of the skin and of the wall now (top Born with g(z)), per L0 = vs/w0
L0 = v(2)/w0;  Lm = vm(2)/w0;
gz = [0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5]*1e-3;  gv = [0.03 0.16 0.36 0.57 0.76 0.90 0.98 1];
g = @(z) interp1([0 gz], [gv(1) gv], z, 'linear', 1);
[Phi, a] = lambMonodispersePhi(0.40, 8e-3/L0);
I0 = iw(v(1)/v(2), struct('Phi', Phi, 'a', a, 'cv', sd./mn, 'corr', cr, 'law', 'mono'));
cur = sum(I0.wz.*I0.nsig.*g(I0.z*L0));
[Phi, a] = lambMonodispersePhi(0.40, 8e-3/Lm);
S0 = iw(vm(1)/vm(2), struct('Phi', Phi, 'a', a, 'cv', sd./[lm mm vm(3)], 'corr', cr, 'law', 'mono'));
sk0 = sum(S0.wz.*S0.nsig.*g(S0.z*Lm))*L0/Lm;
out.f0 = f0;  out.v = v;  out.kBulk = sT./sB;  out.SigT = sT;  out.SigB = sB;  out.kWall = rSkin*sk0/cur;
out.L0 = L0;  out.cRw = 2072/v(2);  out.muTop = I0.mu;  out.cur = cur;  out.sk0 = sk0;  out.rSkin = rSkin;
gzm = [0.5:1:7.5 8.5]*1e-3/L0;  gvm = [gv 1];                       % LAMB_WALL_G: depth (model units):g, as run_B13
out.G = strjoin(arrayfun(@(i) sprintf('%.3f:%g', gzm(i), gvm(i)), 1:numel(gzm), 'UniformOutput', false), ',');
fprintf('%.0f kHz: Foldy v %.1f/%.1f, L0 %.4f mm | Sigma T %.4g/%.4g Born %.4g/%.4g -> LAMB_BULK_F=%.4f,%.4f\n', ...
        f0/1e3, v, L0*1e3, sT, sB, out.kBulk);
fprintf('  skin: T/Born %.4f, mu Born skin %.4f, wall now %.4f -> LAMB_WALL_K3F=%.4f | top Born mu %.4f | LAMB_WALL_CR=%.4f\n', ...
        rSkin, sk0, cur, out.kWall, I0.mu, out.cRw);
fprintf('  LAMB_WALL_G=%s\n', out.G);
end

function T = iw(alpha, het)
M = lambScatteringModel(LambModel(lamb.Interface(lamb.Medium(1, alpha, 1)), 1), het, struct(), 'dslab', 0);
T = M.iwT(1);
end
