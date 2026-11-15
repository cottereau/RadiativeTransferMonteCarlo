function [Pbody, Estranded] = stripInterfaceModes(P, M)
%STRIPINTERFACEMODES  Remove interface-wave/leaky particles, keeping only body particles.
%
%   [Pbody, Estranded] = stripInterfaceModes(P, M) emulates feeding a Zoeppritz-only
%   transport engine (one with no notion of an interface-wave particle type, like
%   propagateParticleMultiMaterial) a particle set emitted by initializeParticlesLamb: every
%   particle with P.mode >= 10 (interface-wave mode 10+j, or leaky mode 20+l) is dropped, and
%   its energy is returned per mode in Estranded.iw / Estranded.leaky -- NOT renormalised.
%   The whole point of case [4] in this folder is that body channels then fall short of 1 by
%   exactly this much.
%
%   See also INITIALIZEPARTICLESLAMB, CHANNELENERGIES, SUBSETPARTICLES.
keepMask = P.mode <= 2;

Estranded.iw = zeros(1, numel(M.iw));
for j = 1:numel(M.iw)
    Estranded.iw(j) = sum(P.E(P.mode == 10 + j));
end
Estranded.leaky = zeros(1, numel(M.leaky));
for l = 1:numel(M.leaky)
    Estranded.leaky(l) = sum(P.E(P.mode == 20 + l));
end

Pbody = subsetParticles(P, keepMask);
end
