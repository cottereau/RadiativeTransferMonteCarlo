function compare_at_tB(dataDir, opts)
%COMPARE_AT_TB  SEM vs Monte Carlo energy fractions at the SAME instant t_B (the last time all
%   energy is still inside the SEM domain), per medium and wave type.
%
%   compare_at_tB('/Volumes/Data/RTELamb/SEMvsRTE_solidsolid', struct('Interface', 'solid-solid'))
%
%   The final partition (theory, MC at the end) counts every transmission; at t_B the oblique
%   waves may not have reached the interface yet, so the SEM split at t_B is compared with the MC
%   state at t_B instead: P and S energy in medium 1 (z >= 0) and medium 2 (z < 0), as fractions
%   of the radiated energy. Interface-wave particles are counted apart. Reads sem_gll.mat (Rg)
%   from dataDir; prints the table. opts.MC: extra rte2d_lamb_line_force options, e.g. the
%   domain (depth, height) when the SEM run used a non-default one.
if nargin < 2, opts = struct; end
if ~isfield(opts, 'Interface'), opts.Interface = 'free'; end
if ~isfield(opts, 'Emission'), opts.Emission = 'hybrid'; end
if ~isfield(opts, 'MC'), opts.MC = struct; end            % extra rte2d_lamb_line_force options (domain)
load(fullfile(dataDir, 'sem_gll.mat'), 'Rg');
fprintf('\n%s at t_B: rows SEM (div/curl) / MC; columns P1 S1 P2 S2 interface\n', dataDir);
for i = 1:numel(Rg)
    d = Rg(i).depthLambda;  tB = Rg(i).tB;
    o = opts.MC;  o.Interface = opts.Interface;  o.Emission = opts.Emission;  o.tFrames = tB;  o.WriteGif = false;
    MC = rte2d_lamb_line_force(d, o);
    F = MC.frames{1};
    area = diff(MC.xEdges(1:2))*diff(MC.zEdges(1:2));
    zc = (MC.zEdges(1:end-1) + MC.zEdges(2:end))/2;
    lo = zc >= 0;
    mc = [sum(F.P(:, lo), 'all'), sum(F.SV(:, lo), 'all'), sum(F.P(:, ~lo), 'all'), ...
          sum(F.SV(:, ~lo), 'all'), sum(F.iw, 'all')]*area;
    r = Rg(i).raw;  sem = [r.P r.S 0 0]/Rg(i).closure;
    if isfield(r, 'P2'), sem(3:4) = [r.P2 r.S2]/Rg(i).closure; end
    fprintf(' z_s = %4g lambda_S, t_B = %5.1f ms | SEM %s\n %32s | MC  %s\n', d, tB*1e3, ...
        sprintf('%.4f ', sem), '', sprintf('%.4f ', mc));
end
end
