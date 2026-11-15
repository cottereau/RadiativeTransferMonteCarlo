function [eSV, eSH] = svshBasisRows(d, nPlane)
%SVSHBASISROWS  Row-wise SV/SH unit basis for a set of propagation directions d.
%   [eSV, eSH] = svshBasisRows(d, nPlane)
%
%   d       N-by-3 unit propagation directions
%   nPlane  1-by-3 interface normal (e.g. [0 0 1])
%   eSH     N-by-3, horizontal transverse (perpendicular to both d and nPlane)
%   eSV     N-by-3, in the vertical plane containing d, perpendicular to d
%
%   At exactly normal incidence the SV/SH split is arbitrary; a fixed in-plane pair is used
%   rather than failing, since the two are then degenerate. Shared by every channel-energy
%   and energy-density measurement in this folder.
%
%   See also CHANNELENERGIES, PLANEWAVEPARTICLES.
nMat = repmat(nPlane(:).', size(d,1), 1);
eSH = cross(d, nMat, 2);
nrm = vecnorm(eSH, 2, 2);
deg = nrm < 1e-12;
eSH(deg,:) = repmat([0 1 0], nnz(deg), 1);
nrm(deg) = 1;
eSH = eSH./nrm;
eSV = cross(eSH, d, 2);
eSV = eSV./vecnorm(eSV, 2, 2);
end
