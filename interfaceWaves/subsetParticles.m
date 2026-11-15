function Q = subsetParticles(P, mask)
%SUBSETPARTICLES  Row-slice every N-by-... field of a particle struct by a logical mask.
%   Q = subsetParticles(P, mask)
%
%   Shared by stripInterfaceModes and the energy-density binning helpers: any field whose
%   first dimension matches numel(mask) is sliced; a scalar bookkeeping field (like .N) is
%   left alone and then recomputed from the result.
%
%   See also STRIPINTERFACEMODES, LAMBENERGYDENSITYZ, LAMBENERGYDENSITYXZ.
Q = P;
n = numel(mask);
for f = fieldnames(P).'
    if size(P.(f{1}), 1) == n
        Q.(f{1}) = P.(f{1})(mask, :);
    end
end
if isfield(Q, 'N'), Q.N = nnz(mask); end
end
