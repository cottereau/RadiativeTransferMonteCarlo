function out = energyTimeSeries(model, geometry, P, tEnd, nTime, zEdges, Etot)
%ENERGYTIMESERIES  Channel energies (and optionally depth densities) vs time, solved by
%   radiativeTransfer with either engine (the model chooses it, see channelEnergies).
%   out = energyTimeSeries(model, geometry, P, tEnd, nTime)
%   out = energyTimeSeries(model, geometry, P, tEnd, nTime, zEdges, Etot)
%   out.t, out.E (struct of 1-by-nTime vectors per body channel), out.iw, out.leaky
%   (rows-by-nTime), out.P (final particles), out.Etot; with zEdges also out.density{it}
%   (energyDensity fields). Etot defaults as in channelEnergies, for the initial set P.
if nargin < 6, zEdges = []; end
if nargin < 7 || isempty(Etot)
    if isa(model, 'LambModel'), Etot = sum(P.E(P.alive)); else, Etot = P.N; end
end
withDensity = ~isempty(zEdges);
t = linspace(0, tEnd, nTime);
e0 = channelEnergies(P, model, Etot);
names = fieldnames(e0.body);  nIW = numel(e0.iw);  nLK = numel(e0.leaky);
nb = numel(zEdges) - 1;
N = size(P.x, 1);
% the observer returns per-packet SUMS; radiativeTransfer adds the packets and divides by N
observation = struct('time', t, 'observer', @(Q,~) seriesObserver(Q, model, names, zEdges));
obs = radiativeTransfer(geometry, struct('type','particles','particles',P), model, ...
    observation, struct('keepParticles', true));
O = obs.observed * N / Etot;
E = struct();
for k = 1:numel(names), E.(names{k}) = O(:,k).'; end
k = numel(names);
out.t = t;  out.E = E;
out.iw = O(:, k+(1:nIW)).';  k = k + nIW;
out.leaky = O(:, k+(1:nLK)).';  k = k + nLK;
out.P = obs.particles;  out.Etot = Etot;
if withDensity
    out.density = cell(1, nTime);
    for it = 1:nTime
        o = O(it, k+1:end);  j = 0;
        for n = 1:numel(names), out.density{it}.(names{n}) = o(j+(1:nb));  j = j + nb; end
        out.density{it}.iw = reshape(o(j+(1:nIW*nb)), nIW, nb);  j = j + nIW*nb;
        out.density{it}.leaky = reshape(o(j+(1:nLK*nb)), nLK, nb);
    end
end
end

function o = seriesObserver(P, model, names, zEdges)
% channel energies of this packet, unnormalised (Etot = 1)
e = channelEnergies(P, model, 1);
o = [cellfun(@(n) e.body.(n), names).', e.iw(:).', e.leaky(:).'];
if ~isempty(zEdges)
    d = energyDensity(P, model, zEdges, [], 1);
    o = [o, cell2mat(cellfun(@(n) d.(n), names.', 'UniformOutput', false)), d.iw(:).', d.leaky(:).'];
end
end
