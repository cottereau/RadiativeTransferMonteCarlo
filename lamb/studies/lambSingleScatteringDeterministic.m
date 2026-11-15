function D = lambSingleScatteringDeterministic()
%LAMBSINGLESCATTERINGDETERMINISTIC  Deterministic far-field energy per channel of the
%   end-to-end case, all directions, no windows and no shell: the exact Born sources
%   (sum over the 5 band frequencies and 20 depths of lambSingleScatteringMC, same Parseval weights)
%   E_c = sum gw wj s' Q_c s, and the same with the MC slab forms (exact lambLocalForms, single wave),
%   Y_c = sum gw wj trace(Q_c Hmc). Compared with the DWN shell (lambSingleScatteringReference.mat) and the MC
%   shell (lambSingleScatteringMC.mat) to locate the SH / IW differences.
C = lambSingleScatteringCase();  here = fileparts(mfilename('fullpath'));
[xg, wg] = gh(5);  wf = C.w0 + xg/C.sig;  cells = lambMediumCells(C.I);  a = 1;
T = lamb.rte.radiationTables(C.I);  names = {'P1', 'SV1', 'SH1', 'IW'};
Ex = zeros(1, 4);  Ey = zeros(1, 4);
for f = 1:5
    w = wf(f);  gw = (2/pi)*(1/C.sig)*wg(f)*exp(C.sig^2*(w - C.w0)^2)*abs(C.W(w))^2;
    M = lambScatteringModel(LambModel(C.I, w), C.het, struct(), 'dslab', 0);
    for j = 1:numel(C.zj)
        z = C.zj(j);  Q = lamb.rte.channelQ(T, (w/C.sol.beta)*z, w);
        Qs = {Q.body.P1, Q.body.SV1, Q.body.SH1, sum(cat(3, Q.iw{:}), 3)};
        s = lamb.rte.equivalentSource(lamb.rte.scatteringState(C.I, C.inc, C.p, w, z), C.het, w);
        F = lambLocalForms(M, 1, w*C.p, z);
        [~, Hmc] = lambSingleScattererForms(M, cells, F, 1, a, C.p, z, M.het{1});
        Ex = Ex + gw*C.wj(j)*cellfun(@(Qc) real(s'*Qc*s), Qs);
        Ey = Ey + gw*C.wj(j)*cellfun(@(Qc) real(trace(Qc*Hmc)), Qs);
    end
end
Rf = load(fullfile(here, 'lambSingleScatteringReference.mat')).Rf;  Rm = load(fullfile(here, 'lambSingleScatteringMC.mat')).Rm;
fprintf('%-4s %11s %11s %11s %11s\n', 'ch', 'exact(all)', 'MCforms', 'DWN shell', 'MC shell');
for q = 1:4, fprintf('%-4s %11.4e %11.4e %11.4e %11.4e\n', names{q}, Ex(q), Ey(q), Rf.E(q), Rm.E(q)); end
fprintf('sum  %11.4e %11.4e %11.4e %11.4e  (+ band body: DWN %.4e, MC %.4e)\n', sum(Ex), sum(Ey), sum(Rf.E(1:4)), sum(Rm.E(1:4)), Rf.E(5), Rm.E(5));
D = struct('names', {names}, 'Eexact', Ex, 'EmcForms', Ey, 'Edwn', Rf.E, 'Emc', Rm.E);
save(fullfile(here, 'lambSingleScatteringDeterministic.mat'), 'D');
end

function [x, w] = gh(n)
k = (1:n - 1).';  b = sqrt(k/2);  [V, Dg] = eig(diag(b, 1) + diag(b, -1));
[x, i] = sort(diag(Dg));  w = sqrt(pi)*V(1, i).'.^2;
end
