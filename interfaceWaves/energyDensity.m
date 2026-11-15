function dens = energyDensity(P, model, zEdges, xEdges, Etot)
%ENERGYDENSITY  Energy density per channel vs depth (per unit z) or on the (x, z) plane (per
%   unit area), y integrated out. Same channels and normalisation as channelEnergies.
%   dens = energyDensity(P, model, zEdges)                 % fields 1-by-nz, iw/leaky n-by-nz
%   dens = energyDensity(P, model, zEdges, xEdges, Etot)   % fields nx-by-nz, iw/leaky n-by-nx-by-nz
if nargin < 4, xEdges = []; end
if nargin < 5, Etot = []; end
if isempty(Etot)
    if isa(model, 'LambModel'), Etot = sum(P.E(P.alive)); else, Etot = P.N; end
end
byX = ~isempty(xEdges);
if ~byX, xEdges = [-Inf Inf]; end
nx = numel(xEdges) - 1;  nz = numel(zEdges) - 1;
cell_ = diff(zEdges(:)).';  if byX, cell_ = diff(xEdges(:))*cell_; else, cell_ = repmat(cell_, nx, 1); end
e0 = channelEnergies(subsetParticles(P, false(size(P.alive))), model, Etot);
names = fieldnames(e0.body);
for n = names.', dens.(n{1}) = zeros(nx, nz); end
dens.iw = zeros([numel(e0.iw), nx, nz]);  dens.leaky = zeros([numel(e0.leaky), nx, nz]);
for ix = 1:nx
    inX = P.alive & P.x(:,1) >= xEdges(ix) & P.x(:,1) < xEdges(ix+1);
    if ~any(inX), continue, end
    for iz = 1:nz
        inBin = inX & P.x(:,3) >= zEdges(iz) & P.x(:,3) < zEdges(iz+1);
        if ~any(inBin), continue, end
        e = channelEnergies(subsetParticles(P, inBin), model, Etot);
        for n = names.', dens.(n{1})(ix,iz) = e.body.(n{1})/cell_(ix,iz); end
        dens.iw(:,ix,iz) = e.iw(:)/cell_(ix,iz);
        dens.leaky(:,ix,iz) = e.leaky(:)/cell_(ix,iz);
    end
end
if ~byX
    dens.iw = reshape(dens.iw, [], nz);  dens.leaky = reshape(dens.leaky, [], nz);
end
end
