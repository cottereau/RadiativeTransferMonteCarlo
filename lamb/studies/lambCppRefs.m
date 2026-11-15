function lambCppRefs(M, file)
%LAMBCPPREFS  Reference inputs/outputs of the MATLAB Lamb engine for the C++ unit tests.
%   lambCppRefs(M, file)    M: a free-surface model with a random medium (as lambExportCpp)
%   Tested in cpp_rtmclib/src/test_lamb_p0.cpp against the same functions in include/lamb/.
rng(17);
if isfile(file), delete(file); end
% rotationMatrix(phi)
ph = [0.3 -1.2 2.9];  R = zeros(9, 9, 3);
for i = 1:3, R(:, :, i) = lamb.rte.rotationMatrix(ph(i)); end
put(file, '/rot/phi', ph);  put(file, '/rot/R', R);
% lambConventionMap (normal z)
n = 50;  d = randn(n, 3);  d = d./vecnorm(d, 2, 2);  p = cross(d, randn(n, 3), 2);  p = p./vecnorm(p, 2, 2);
Lc = lambConventionMap(d, p, [0 0 1]);
put(file, '/conv/dir', d);  put(file, '/conv/perp', p);  put(file, '/conv/aSV', Lc.aSV);  put(file, '/conv/aSH', Lc.aSH);
% free-surface energy coefficients (P1 and SV1 incident)
I = M.iface;  pP = linspace(0, 0.999, 41)/I.lower.alpha;  pS = linspace(0, 0.999, 41)/I.lower.beta;
rp = lamb.energy.rtCoefficients(I, 'P1', pP, M.omega);  rs = lamb.energy.rtCoefficients(I, 'SV1', pS, M.omega);
fprintf('rt fields P1: %s | SV1: %s\n', strjoin(fieldnames(rp).', ' '), strjoin(fieldnames(rs).', ' '));
put(file, '/rt/pP', pP);  put(file, '/rt/PP', rp.P1);  put(file, '/rt/PS', rp.SV1);
put(file, '/rt/pS', pS);  put(file, '/rt/SP', rs.P1);  put(file, '/rt/SS', rs.SV1);
% cellSample
C = M.T.solid.body(1).cells;  u = rand(size(C, 1), 1);
put(file, '/cell/cells', C);  put(file, '/cell/u', u);  put(file, '/cell/k', lamb.quad.cellSample(C, u));
% slab table interpolation (as lambSlabRate / cumAbs / lambSlabForm in propagateParticleLamb)
L = M.loc;  az = abs(L.z);  nq = 40;
kq = L.k(1) + rand(nq, 1)*(L.k(end) - L.k(1));  aq = az(1) + rand(nq, 1)*(az(end) - az(1));
b = randi(3, nq, 1);  rin = zeros(nq, 1);  Hq = zeros(9, 9, nq);
for q = 1:nq
    rin(q) = interp2(az, L.k, L.rin(:, :, b(q)), aq(q), kq(q), 'linear');
    T = L.Hout;  ik = min(find(L.k <= kq(q), 1, 'last'), numel(L.k) - 1);  fk = (kq(q) - L.k(ik))/(L.k(ik+1) - L.k(ik));
    iz = min(find(az <= aq(q), 1, 'last'), numel(az) - 1);  fz = (aq(q) - az(iz))/(az(iz+1) - az(iz));
    Hq(:, :, q) = double((1 - fk)*(1 - fz)*T(:, :, ik, iz, b(q)) + fk*(1 - fz)*T(:, :, ik+1, iz, b(q)) + ...
                         (1 - fk)*fz*T(:, :, ik, iz+1, b(q)) + fk*fz*T(:, :, ik+1, iz+1, b(q)));
end
put(file, '/tab/k', kq);  put(file, '/tab/a', aq);  put(file, '/tab/b', b);  put(file, '/tab/rin', rin);  put(file, '/tab/Hout', Hq);
% depth correlation g and Shat (rational fit)
het = M.het{1};  nq = 200;
K = (randn(nq, 1)*3) + 1i*abs(randn(nq, 1));  y = abs(randn(nq, 1))*het.a*2;  dk = abs(randn(nq, 1))*2;
g = lambDepthCorr(het, K, y, dk);
q = linspace(0, 6, 50)';  Sh = (2*pi)^3*het.a^3*het.Phi(het.a*q);
put(file, '/g/K', K);  put(file, '/g/y', y);  put(file, '/g/dk', dk);  put(file, '/g/g', g);
put(file, '/g/q', q);  put(file, '/g/Shat', Sh);
% Hermitian 9x9 eigenvalues
X = randn(9) + 1i*randn(9);  X = (X + X')/2;
put(file, '/eig/H', X);  put(file, '/eig/lam', sort(real(eig(X))));
% Born random medium dsigma (incident P/S, out P/S) at a few cos(theta)
ct = linspace(-1, 1, 9)';  D = zeros(9, 4);  ty = 'PS';  c = 0;
for a = 1:2, for bb = 1:2, c = c + 1;  D(:, c) = lambBulkScatter('dsigma', I.lower, het, M.omega, ty(a), ty(bb), ct); end, end
put(file, '/born/ct', ct);  put(file, '/born/D', D);
end

function put(file, name, v)
if islogical(v), v = uint8(v); end
if ~isreal(v), put(file, [name '_re'], real(v));  put(file, [name '_im'], imag(v));  return, end
sz = size(v);  if isvector(v) && numel(sz) == 2, sz = [numel(v) 1]; v = v(:); end
h5create(file, name, sz, 'Datatype', class(v));  h5write(file, name, v);
end
