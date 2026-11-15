function out = lambWallK3(h5, opts)
%LAMBWALLK3  Wall K3 rate of the cylinder from the mortar skin.
%   out = lambWallK3('/Volumes/Data/RTECilindro/real500opt_cylreal_dslab2_N900k.h5')
%   K3 rate per unit length mu = sum_z wz nsig(z) (lambScatteringModel>iwRandom, nonlocal Gram):
%     V   validation: the B12 background (vp/vs 4403/2395, realization cv) recomputed here vs /iwT1/mu of h5
%     cur what lamb_cyl_run does on the wall with k3w = 1: B12 nsig thinned by g(z) (LAMB_WALL_G)
%     skin Rayleigh of the mortar half-space (vp 3950, vs 2250), glass/mortar contrast: absolute std of
%          the realization over the mortar mean, times sqrt(g(z)) (variance of the local indicator)
%   out.f = mu_skin/mu_cur is LAMB_WALL_K3F (LAMB_WALL_G kept: it also thins the layer events).
%   ponytail: PY shape of eta 0.40 kept in the skin (opts.etaSkin changes it; local eta is lower), and the
%   skin is a mortar half-space, not the graded profile.
arguments
    h5 (1,:) char
    opts.f0 (1,1) double = 500e3
    opts.vp (1,1) double = 4403
    opts.vs (1,1) double = 2395
    opts.etaSkin (1,1) double = 0.40
end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
w0 = 2*pi*opts.f0;  L0 = opts.vs/w0;
vm = [3950 2250 2050];  Lm = vm(2)/w0;                           % mortar vp vs rho, its length unit
d = load('/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat');
sd = sqrt([d.Var_lam_lam, d.Var_mu_mu, d.Var_rho_rho]);  mn = [d.Mean_lam, d.Mean_mu, d.Mean_rho];
cr = [d.Var_lam_mu/sqrt(d.Var_lam_lam*d.Var_mu_mu), d.Var_lam_rho/sqrt(d.Var_lam_lam*d.Var_rho_rho), ...
      d.Var_mu_rho/sqrt(d.Var_mu_mu*d.Var_rho_rho)];  cr(cr > 1) = 1;
gz = [0.5 1.5 2.5 3.5 4.5 5.5 6.5 7.5]*1e-3;  gv = [0.03 0.16 0.36 0.57 0.76 0.90 0.98 1];   % physical depth -> g
g = @(z) interp1([0 gz], [gv(1) gv], z, 'linear', 1);             % as LAMB_WALL_G (constant below z1, 1 beyond)
% --- V + cur: B12 background ---------------------------------------------------------------------
[Phi, a] = lambMonodispersePhi(0.40, 8e-3/L0);
T = iw(opts.vp/opts.vs, struct('Phi', Phi, 'a', a, 'cv', sd./mn, 'corr', cr, 'law', 'mono'));
muRef = h5read(h5, '/iwT1/mu');
out.V = struct('mu', T.mu, 'muH5', muRef, 'rel', abs(T.mu - muRef)/muRef);
out.cur = sum(T.wz.*T.nsig.*g(T.z*L0));                            % B12 model units (per L0)
% --- skin: mortar half-space, glass/mortar contrast, variance g(z) ------------------------------
lm = vm(3)*(vm(1)^2 - 2*vm(2)^2);  mm = vm(3)*vm(2)^2;
[Phi, a] = lambMonodispersePhi(opts.etaSkin, 8e-3/Lm);
S = iw(vm(1)/vm(2), struct('Phi', Phi, 'a', a, 'cv', sd./[lm mm vm(3)], 'corr', cr, 'law', 'mono'));
out.skinFull = S.mu*L0/Lm;                                         % no thinning, B12 units
out.skin = sum(S.wz.*S.nsig.*g(S.z*Lm))*L0/Lm;
out.bulk = T.mu;  out.f = out.skin/out.cur;
out.cvSkin = sd./[lm mm vm(3)];  out.cvBulk = sd./mn;
fprintf('V: mu recomputed %.10g, h5 %.10g, rel %.2e\n', T.mu, muRef, out.V.rel);
fprintf('mu per L0 (B12 units): bulk %.4g, wall now (g-thinned) %.4g, skin unthinned %.4g, skin %.4g\n', ...
        T.mu, out.cur, out.skinFull, out.skin);
fprintf('cv bulk %s, cv skin %s, eta_skin %.2f -> f = %.4f\n', mat2str(out.cvBulk, 3), mat2str(out.cvSkin, 3), opts.etaSkin, out.f);
end

function T = iw(alpha, het)
% iwT of the free surface of a unit-vs half-space (vp/vs alpha) with random medium het (no slab tables)
M = lambScatteringModel(LambModel(lamb.Interface(lamb.Medium(1, alpha, 1)), 1), het, struct(), 'dslab', 0);
T = M.iwT(1);
end
