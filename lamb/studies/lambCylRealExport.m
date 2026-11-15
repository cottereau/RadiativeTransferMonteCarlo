function lambCylRealExport(file, opts)
%LAMBCYLREALEXPORT  Model + K1 particles of the SEM biphasic cylinder for lamb_cyl_run.
%   lambCylRealExport(file)   500 kHz, homogenised vp 4814.4 / vs 2962.1 m/s, random medium of
%   hard spheres (Percus-Yevick, eta 0.40, D 8 mm), CV and correlations of (lambda, mu, rho) from
%   DescricaoEstatistica/esp0/Covariance_..._R1.mat (as the 'born' model of sigmaPmodelo.m, ets > 1 -> 1),
%   cylinder R 55 mm, h 230 mm (all faces free), explosion 0.1 mm below the top face.
%   Model units: beta = omega = 1 (length vs/omega, time 1/omega). The scattering model (tables) is
%   cached in opts.ModelFile (MAT, reused when present); file gets lambExportCpp(M, file, P).
arguments
    file (1,:) char
    opts.f0 (1,1) double = 500e3
    opts.N (1,1) double = 1e5
    opts.seed (1,1) double = 1
    opts.ModelFile (1,:) char = ''
    opts.vp (1,1) double = 4814.4      % background velocities (T-matrix/Foldy: 4403/2395)
    opts.vs (1,1) double = 2962.1
    opts.dslab (1,1) double = NaN       % slab half-thickness (model units); NaN: lambScatteringModel default
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
vp = opts.vp;  vs = opts.vs;  L0 = vs/(2*pi*opts.f0);
d = load('/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat');
cv = [sqrt(d.Var_lam_lam)/d.Mean_lam, sqrt(d.Var_mu_mu)/d.Mean_mu, sqrt(d.Var_rho_rho)/d.Mean_rho];
cr = [d.Var_lam_mu/sqrt(d.Var_lam_lam*d.Var_mu_mu), d.Var_lam_rho/sqrt(d.Var_lam_lam*d.Var_rho_rho), ...
      d.Var_mu_rho/sqrt(d.Var_mu_mu*d.Var_rho_rho)];
cr(cr > 1) = 1;
[Phi, a] = lambMonodispersePhi(0.40, 8e-3/L0);
het = struct('Phi', Phi, 'a', a, 'cv', cv, 'corr', cr, 'law', 'mono');
fprintf('f0 %g kHz: L0 %.4g mm, k_S D %.3f, Lc %.3f, cv %s, corr %s\n', opts.f0/1e3, 1e3*L0, 8e-3/L0, a, mat2str(cv, 3), mat2str(cr, 3));
I = lamb.Interface(lamb.Medium(1, vp/vs, 1));
if ~isempty(opts.ModelFile) && isfile(opts.ModelFile)
    M = LambModel(load(opts.ModelFile).M);  fprintf('tables loaded from %s\n', opts.ModelFile);
else
    tb = tic;
    if isnan(opts.dslab), M = lambScatteringModel(LambModel(I, 1), het, struct());
    else, M = lambScatteringModel(LambModel(I, 1), het, struct(), 'dslab', opts.dslab); end
    fprintf('tables %.0f s, dslab %.4f\n', toc(tb), M.dslab);
    if ~isempty(opts.ModelFile), save(opts.ModelFile, 'M', '-v7.3'); end
end
M.geom = struct('R', 0.055/L0, 'h', 0.23/L0);  M.edge = lambEdgeTable(vp/vs);
P = initializeParticlesLamb(M, lamb.PointSource('moment', eye(3), 1e-4/L0), opts.N);
if isfile(file), delete(file); end
lambExportCpp(M, file, P);
h5create(file, '/units/L0', [1 1]);  h5write(file, '/units/L0', L0);
h5create(file, '/units/T0', [1 1]);  h5write(file, '/units/T0', 1/(2*pi*opts.f0));
h5create(file, '/units/f0', [1 1]);  h5write(file, '/units/f0', opts.f0);
fprintf('lambCylRealExport: %d particles (K1 power %.4g), written to %s\n', P.N, sum(P.E), file);
end
