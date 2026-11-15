function [xEdges, zEdges] = domainEdges(ext, bins, pad)
%DOMAINEDGES  Bin edges covering ext = [xmin xmax zmin zmax] plus a relative margin.
%
%   [xEdges, zEdges] = domainEdges(ext, bins, pad)   bins = [nx nz], pad default 0.1
if nargin < 3 || isempty(pad), pad = 0.1; end
dx = max(ext(2) - ext(1), eps);  dz = max(ext(4) - ext(3), eps);
xEdges = linspace(ext(1) - pad*dx, ext(2) + pad*dx, bins(1) + 1);
zEdges = linspace(ext(3) - pad*dz, ext(4) + pad*dz, bins(2) + 1);
end
