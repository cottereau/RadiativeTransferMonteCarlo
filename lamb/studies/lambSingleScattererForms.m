function [Hex, Hmc, Na, c, Nq] = lambSingleScattererForms(M, cells, F, mm, a, p, z, het)
%LAMBSINGLESCATTERERFORMS  Exact single-scatterer form and the local-slab MC form of ONE incident wave.
%   [Hex, Hmc, Na] = lambSingleScattererForms(M, cells, F, mm, a, p, z, het)
%   Incident wave a of medium mm (cells = lambMediumCells), horizontal slowness p, seen at depth z
%   of the lower medium; F = lambLocalForms(M, 1, p*omega, z).
%   Hex = s s' with s the Born source of the full half-space state (scatteringState 'state' +
%   equivalentSource: independent of lambLocalForms). Hmc = N_a Hin{a} (Htun{a} if mm = 2) +
%   sum_b |c_ab|^2 N_b Hout{b}: the forms the incident particle and its outgoing particles use
%   when they pass z. Na = vertical flux of the unit incident wave; c, Nq = amplitudes and vertical
%   fluxes of the unit outgoing waves of the lower medium. See lambSingleScattererCoherence.
% exact form s s' and the MC form of the incident wave a of medium mm, seen at z (lower medium)
w = M.omega;  I = M.iface;  k = p*w;
St = lamb.rte.scatteringState(I, cells(mm).types{a}, p, w, z, 'Mode', 'state');
s = lamb.rte.equivalentSource(St, het, w);  Hex = s*s';
Na = St.I*sqrt(1 - (k*cells(mm).c(a)/w)^2);
% outgoing amplitudes c_b in the lower medium: decompose the field (minus the incident wave)
cm = cells(1);  nq = numel(cm.types);  U = zeros(12, nq);  Nq = zeros(1, nq);
for q = 1:nq
    Sq = lamb.rte.scatteringState(I, cm.types{q}, p, w, z, 'Mode', 'incident', 'Away', true);
    U(:, q) = [Sq.u(:); Sq.eps(:)];  Nq(q) = Sq.I*sqrt(max(1 - (k*cm.c(q)/w)^2, 0));
end
tgt = [St.u(:); St.eps(:)];
if mm == 1
    Si = lamb.rte.scatteringState(I, cm.types{a}, p, w, z, 'Mode', 'incident');
    tgt = tgt - [Si.u(:); Si.eps(:)];
end
un = vecnorm(U);  c = ((U./un)\tgt)./un.';
if mm == 1, Hmc = Na*F.Hin{a}; else, Hmc = Na*F.Htun{a}; end
for b = find(F.prop), Hmc = Hmc + abs(c(b))^2*Nq(b)*F.Hout{b}; end
end
