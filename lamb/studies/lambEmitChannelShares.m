function [sh, pending, tEnd] = lambEmitChannelShares(M0, what, z, N, names, Ev)
%LAMBEMITCHANNELSHARES  Emit, carry through the interface without scattering, share per channel.
%   [sh, pending, tEnd] = lambEmitChannelShares(M0, H, z, N, names)     % form H: N lambEmitLocal events
%   [sh, pending, tEnd] = lambEmitChannelShares(M0, src, z, N, names)   % lamb.PointSource: K1, N particles
%   [sh, pending, tEnd] = lambEmitChannelShares(M0, Hs, zs, [], names, E) % 9x9xNe forms at depths zs, energies E
%   M0 has a negligible scatterer density. The transport runs until the energy still heading toward
%   the interface (lower medium going up, upper medium going down) is below 1e-4 of the total
%   (or t = 400). sh: % per channel (names; Pf includes the leaky particles, IW all poles).
if isa(what, 'lamb.PointSource')
    P = initializeParticlesLamb(M0, what, N);
elseif nargin > 5
    P = lambEmitLocal(M0, what, z, zeros(numel(z), 2), Ev);  P.t = zeros(P.N, 1);
else
    P = lambEmitLocal(M0, repmat(what, 1, 1, N), z*ones(1, N), zeros(N, 2), ones(N, 1)/N);
    P.t = zeros(P.N, 1);
end
dt = 0.5;  t = 0;  pending = 1;
while t < 400
    for s = 1:20, P = propagateParticleLamb(M0, P, dt); end
    t = t + 20*dt;
    b = P.alive & P.mode <= 2;
    toward = b & ((P.x(:, 3) > 0 & P.dir(:, 3) < 0) | (P.x(:, 3) < 0 & P.dir(:, 3) > 0));
    pending = sum(abs(P.E(toward)))/max(sum(abs(P.E(P.alive))), realmin);
    if pending < 1e-4, break, end
end
tEnd = t;
E = observeLamb(M0, P);
sh = zeros(1, numel(names));
for q = 1:numel(names) - 1, sh(q) = E.(names{q}); end
if any(strcmp(names, 'Pf')), sh(strcmp(names, 'Pf')) = sh(strcmp(names, 'Pf')) + sum(E.LIW); end
sh(end) = sum(E.IW);
sh = 100*sh/sum(sh);
end
