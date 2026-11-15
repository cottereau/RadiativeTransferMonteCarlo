function [frames, t, xEdges, zEdges] = spaceFrames(model, geometry, P, tEnd, nFrames, bins, Etot)
%SPACEFRAMES  Energy density on the (x, z) plane at nFrames times (energyDensity fields), on a
%   grid of bins = [nx nz] cells covering every particle position over the run.
%   Two radiativeTransfer runs: one packet for the extent (not additive), then the densities.
if nargin < 7 || isempty(Etot)
    if isa(model, 'LambModel'), Etot = sum(P.E(P.alive)); else, Etot = P.N; end
end
t = linspace(0, tEnd, nFrames);
src = struct('type','particles','particles',P);
N = size(P.x,1);
obs = radiativeTransfer(geometry, src, model, ...
    struct('time', t, 'observer', @(Q,~) particleExtent(Q)*N), struct('packetSize', N));
e = obs.observed;
[xEdges, zEdges] = domainEdges([min(e(:,1)) max(e(:,2)) min(e(:,3)) max(e(:,4))], bins);

nx = numel(xEdges) - 1;  nz = numel(zEdges) - 1;
e0 = channelEnergies(P, model, Etot);
names = fieldnames(e0.body);  nIW = numel(e0.iw);  nLK = numel(e0.leaky);
obs = radiativeTransfer(geometry, src, model, ...
    struct('time', t, 'observer', @(Q,~) densityObserver(Q, model, names, xEdges, zEdges)));
O = obs.observed * N / Etot;
frames = cell(1, nFrames);
for it = 1:nFrames
    o = O(it,:);  j = 0;
    for n = 1:numel(names), frames{it}.(names{n}) = reshape(o(j+(1:nx*nz)), nx, nz);  j = j + nx*nz; end
    frames{it}.iw = reshape(o(j+(1:nIW*nx*nz)), [nIW nx nz]);  j = j + nIW*nx*nz;
    frames{it}.leaky = reshape(o(j+(1:nLK*nx*nz)), [nLK nx nz]);
end
end

function o = densityObserver(P, model, names, xEdges, zEdges)
d = energyDensity(P, model, zEdges, xEdges, 1);
o = [cell2mat(cellfun(@(n) d.(n)(:).', names.', 'UniformOutput', false)), d.iw(:).', d.leaky(:).'];
end
