function out = lambBandMedium(fout)
%LAMBBANDMEDIUM  Medium vs frequency:
%   T-matrix with S(q) and Foldy velocity per f, Diffusivity from MaterialClass.prepareSigma (Ryzhik 5.42/5.46) with the
%   phase (Foldy) and the group velocity, plus the RTE's Born (PY, optical medium 4403/2395) for reference. Saves fout (.mat).
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
f = (300:50:900)*1e3;  vm = [3950 2250 2050];  vb = [4403 2395];
D = '/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/';
d = load([D 'esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat']);
arqs = arrayfun(@(i) sprintf('%sRaw/sphere_centers_45P_LSMETHOD_R%d.dat', D, i), 1:10, 'UniformOutput', false);
[qg, Sg] = TMatrix.structureFactor(arqs, 2*pi/0.15, 2*2*pi*f(end)/vm(2)*1.05, 120, 200);
sd = sqrt([d.Var_lam_lam, d.Var_mu_mu, d.Var_rho_rho]);  mn = [d.Mean_lam, d.Mean_mu, d.Mean_rho];
cr = [d.Var_lam_mu/sqrt(d.Var_lam_lam*d.Var_mu_mu), d.Var_lam_rho/sqrt(d.Var_lam_lam*d.Var_rho_rho), ...
      d.Var_mu_rho/sqrt(d.Var_mu_mu*d.Var_rho_rho)];  cr(cr > 1) = 1;
[PhiP, LcP] = lambMonodispersePhi(0.40, 8e-3);
n = numel(f);  [vph, Sig, Dph, DB, SigB] = deal(zeros(n, 2), zeros(n, 2), zeros(n, 1), zeros(n, 1), zeros(n, 2));
T = cell(n, 1);
for i = 1:n
    t = MaterialClass;  t.acoustics = false;  t.vp = vb(1);  t.vs = vb(2);  t.rho = mn(3);  t.Frequency = f(i);
    t.SpectralLaw = 'tmatrix';  t.SpectralParam = struct('SphereRadius', 4e-3, 'SphereVolumeFraction', d.phi_fases(3));
    t.SpectralParam.HostPhase = struct('lam', d.Lame_Lambda(1), 'mu', d.Lame_Mu(1), 'rho', d.Rho(1));
    t.SpectralParam.InclusionPhase = struct('lam', d.Lame_Lambda(3), 'mu', d.Lame_Mu(3), 'rho', d.Rho(3));
    t.SpectralParam.StructureFactor = @(q) interp1(qg, Sg, min(max(q, qg(1)), qg(end)), 'linear', 'extrap');
    [t.sigma, vph(i, :)] = TMatrix.calcSigma(t);
    t.vp = vph(i, 1);  t.vs = vph(i, 2);  t = MaterialClass.prepareSigma(t, 3);
    Sig(i, :) = sum(t.Sigma, 2)';  Dph(i) = t.Diffusivity;  T{i} = t;
    b = MaterialClass;  b.acoustics = false;  b.vp = vb(1);  b.vs = vb(2);  b.rho = mn(3);  b.Frequency = f(i);
    b.coefficients_of_variation = sd./mn;  b.correlation_coefficients = cr;  b.Phi = PhiP;  b.CorrelationLength = LcP;
    b.CalcSigma;  b = MaterialClass.prepareSigma(b, 3);  SigB(i, :) = sum(b.Sigma, 2)';  DB(i) = b.Diffusivity;
    fprintf('%4.0f kHz: v %4.0f/%4.0f, T-matrix Sigma %.3g/%.3g 1/s D %.4g m2/s | Born Sigma %.3g/%.3g D %.4g\n', ...
            f(i)/1e3, vph(i, :), Sig(i, :), Dph(i), SigB(i, :), DB(i));
end
k = 2*pi*f(:)./vph;  vg = nan(n, 2);                                    % group velocity, central differences in f
vg(2:end-1, :) = 2*pi*(f(3:end) - f(1:end-2))'./(k(3:end, :) - k(1:end-2, :));
Dg = nan(n, 1);
for i = 2:n-1
    t = T{i};  t.vp = vg(i, 1);  t.vs = vg(i, 2);  t = MaterialClass.prepareSigma(t, 3);  Dg(i) = t.Diffusivity;
end
fprintf('group velocity P %s\n               S %s\n', mat2str(round(vg(:, 1)')), mat2str(round(vg(:, 2)')));
i5 = find(f == 5e5);
fprintf('check 500 kHz: v %.0f/%.0f (B12 4403/2395), Sigma %.4g/%.4g (B18 2.292e5/1.354e5), Born %.4g/%.4g (2.358e5/2.796e5)\n', ...
        vph(i5, :), Sig(i5, :), SigB(i5, :));
out = struct('f', f, 'vph', vph, 'vg', vg, 'Sig', Sig, 'Dph', Dph, 'Dg', Dg, 'SigB', SigB, 'DB', DB);
save(fout, '-struct', 'out');
end
