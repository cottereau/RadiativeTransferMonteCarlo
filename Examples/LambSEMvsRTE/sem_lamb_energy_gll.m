function R = sem_lamb_energy_gll(matFile, opts)
%SEM_LAMB_ENERGY_GLL  P / S energy split and total energy of one sem_lamb_ricker_2d run, with
%   spectral (GLL) space derivatives and 4th-order time derivatives.
%   Supersedes the P/S part of sem_lamb_energy_windows.
%
%   R = sem_lamb_energy_gll('/Volumes/Data/RTELamb/SEM/SEM_Lamb_1lambda.mat')
%
%   E(t)  = int [rho/2 |v|^2 + lambda/2 (div u)^2 + mu e:e] over the physical domain, element by
%           element with each element's material (sem_gll_energy_density), v = 4th-order
%           central difference.
%   E_tot = median of E on its plateau (t > 2 t0 + 1/f0, until E < 99.5 % of the plateau start);
%   t_B   = last plateau time.
%   E_P   = int (lambda + 2 mu)(div u)^2,  E_S = int mu (curl u)^2  at t_B, whole domain.
%   R: .tag .Etot .tB .E .t .raw (.P = E_P/E_tot, .S = E_S/E_tot in medium 1; .P2 .S2 in medium 2
%      for a two-media run) .share (each raw / their sum) .fracPS (= P/(P+S), medium 1)
%      .closure (= sum of raw) .plateauSpread
%
%   See also SEM_GLL_ENERGY_DENSITY, SEM_LAMB_RAYLEIGH_SURFACE, COMPARE_SEM_RTE_2D.
if nargin < 2, opts = struct; end %#ok<NASGU>
S = load(matFile);
[~, tag] = fileparts(matFile);
t = S.t(:).';  f0 = S.opts.f0;
nt = numel(t);  E = nan(1, nt);  ops = [];
for k = 3:nt-2
    [e, ops] = sem_gll_energy_density(S, k, ops);
    E(k) = sum(ops.W2.*e, 'all');
end
k0 = find(t >= 2*S.t0 + 1/f0 & ~isnan(E), 1);
kEnd = k0 - 1 + find(E(k0:end) < 0.995*E(k0), 1) - 1;
if isempty(kEnd) || kEnd < k0, kEnd = find(~isnan(E), 1, 'last'); end
Etot = median(E(k0:kEnd));  kB = kEnd;

[~, ops] = sem_gll_energy_density(S, kB, ops);
eP = ops.eP;  eS = ops.eS;                               % nodal energies (element-wise gradients)
lo = S.z(:) >= 0;                                         % medium 1 (source side)
raw = struct('P', sum(eP(lo,:), 'all')/Etot, 'S', sum(eS(lo,:), 'all')/Etot);
if isfield(S, 'vp2')                                      % transmitted, medium 2 (z < 0)
    raw.P2 = sum(eP(~lo,:), 'all')/Etot;  raw.S2 = sum(eS(~lo,:), 'all')/Etot;
end
body = sum(cell2mat(struct2cell(raw)));
R = struct('tag', tag, 'depthLambda', S.depthLambda, 't', t, 'E', E, 'Etot', Etot, 'tB', t(kB), ...
    'raw', raw, 'fracPS', raw.P/(raw.P + raw.S), 'share', structfun(@(v) v/body, raw, 'UniformOutput', false), ...
    'closure', body, 'plateauSpread', (max(E(k0:kEnd)) - min(E(k0:kEnd)))/Etot);
fprintf('%s: raw %s  closure %.4f  plateau spread %.4f  t_B %.1f ms\n', tag, ...
    strjoin(cellfun(@(f) sprintf('%s %.4f', f, raw.(f)), fieldnames(raw).', 'UniformOutput', false), ' '), ...
    R.closure, R.plateauSpread, R.tB*1e3);
end
