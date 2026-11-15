function out = lambDwellTime()
%LAMBDWELLTIME  Wigner delay of the glass sphere in mortar, weighted like the RTE events.
%   tau(theta) = d arg f / d omega per channel (phase at the sphere centre),
%   averaged with dsig*S(q) per incident mode -> out.tau = [tauP tauS] (s), out.model = tau/T0 (LAMB_DWELL).
%   Part 1 checks: phases vs the SEM (CreateYannInput), volume fraction from the centres, transport-velocity factor.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
f0 = 500e3;  w0 = 2*pi*f0;  a = 4e-3;  T0 = 1/w0;  vb = [4403 2395];
D = '/Users/lac/Nextcloud/ArtigoManda/DescricaoEstatistica/';
d = load([D 'esp0/Covariance_VpInt_1000_sphere_centers_45P_LSMETHOD_R1.mat']);
arqs = arrayfun(@(i) sprintf('%sRaw/sphere_centers_45P_LSMETHOD_R%d.dat', D, i), 1:10, 'UniformOutput', false);
H = struct('lam', d.Lame_Lambda(1), 'mu', d.Lame_Mu(1), 'rho', d.Rho(1));
G = struct('lam', d.Lame_Lambda(3), 'mu', d.Lame_Mu(3), 'rho', d.Rho(3));
v = @(m) [sqrt((m.lam + 2*m.mu)/m.rho), sqrt(m.mu/m.rho), m.rho];
c = readmatrix(arqs{1}, 'FileType', 'text', 'CommentStyle', '#');  c = c(all(isfinite(c), 2), :);
fprintf('Part 1: host %s (SEM 3950/2250/2050), glass %s (SEM 5800/3400/2450)\n', mat2str(v(H), 5), mat2str(v(G), 5));
fprintf('        phi file %.4f, from %d centres in 0.2x0.2x0.3 m: %.4f\n', d.phi_fases(3), size(c, 1), size(c, 1)*4/3*pi*a^3/0.012);
vh = v(H);  fprintf('        rate per length x transport speed: factor P %.4f, S %.4f (not applied)\n', vb./vh(1:2));
[qg, Sg] = TMatrix.structureFactor(arqs, 2*pi/0.15, 2*w0/vh(2)*1.05, 80, 200);
Sf = @(q) interp1(qg, Sg, min(max(q, qg(1)), qg(end)), 'linear', 'extrap');
out.tau = delay(a, H, G, w0, 1e-3, Sf);  out.model = out.tau/T0;
fprintf('Part 2: tau P %.3f us, S %.3f us (model units %.4f, %.4f); mean free times P %.2f, S %.2f us (T-matrix S(q))\n', ...
        out.tau*1e6, out.model, 1e6/2.292e5, 1e6/1.354e5);
t2 = delay(a, H, G, w0, 1e-4, Sf);
fprintf('V2 eps 1e-4: tau %.3f / %.3f us (rel %+.1e / %+.1e)\n', t2*1e6, t2./out.tau - 1);
S = struct('lam', 2000*500^2*(9 - 2), 'mu', 2000*500^2, 'rho', 2000);   % vs 500, vp 1500: slow soft sphere
t1 = delay(a, H, S, w0, 1e-3, @(q) ones(size(q)));
fprintf('V1 slow soft sphere (S=1): tau %.3f / %.3f us (must be > 0, large)\n', t1*1e6);
end

function tau = delay(a, H, G, w0, e, Sf)
% weighted Wigner delay per incident mode [P S]
s = @(w) TMatrix.sphereScattering(a, H, G, w);
m = s(w0);  p = s(w0*(1 + e));  n = s(w0*(1 - e));  dw = 2*e*w0;  th = m.th;  sn = sin(th);
qPP = 2*m.kp*sin(th/2);  qSS = 2*m.ks*sin(th/2);  qPS = sqrt(m.kp^2 + m.ks^2 - 2*m.kp*m.ks*cos(th));
dt = @(fp, fn) angle(fp.*conj(fn))/dw;
% channels {delay(theta), weight}; S incidence: SS split in its theta / phi components (weights |.|^2/2 as dsig_SS)
cP = {dt(p.f_PP, n.f_PP), m.dsig_PP.*Sf(qPP); dt(p.f_PS, n.f_PS), m.dsig_PS.*Sf(qPS)};
cS = {dt(p.f_SP, n.f_SP), m.dsig_SP.*Sf(qPS); dt(p.f_SS, n.f_SS), abs(m.f_SS).^2/2.*Sf(qSS); ...
      dt(p.f_SSph, n.f_SSph), abs(m.f_SSph).^2/2.*Sf(qSS)};
tau = [avg(cP, th, sn), avg(cS, th, sn)];
end

function t = avg(C, th, sn)
num = 0;  den = 0;
for i = 1:size(C, 1), num = num + trapz(th, sn.*C{i, 2}.*C{i, 1});  den = den + trapz(th, sn.*C{i, 2}); end
t = num/den;
end
