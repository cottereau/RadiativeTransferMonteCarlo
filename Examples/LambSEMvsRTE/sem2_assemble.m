function model = sem2_assemble(mesh, materials, elemMat)
%SEM2_ASSEMBLE  2D P-SV SEM model with a material per element (SEMWavePropagation's sem_assemble
%   is homogeneous). Built from the GLL operators of sem_pml_operators, so it is exactly the
%   stiffness sem_assemble would give for each element's material.
%
%   model = sem2_assemble(mesh, materials, elemMat)
%
%   materials  struct array with .E .nu .rho (as sem_assemble), or .rho .vp .vs (vs = 0: a fluid
%              in displacement form, mu = 0 -- inviscid, carries only the bulk stiffness)
%   elemMat    numel(conn rows)-by-1 index into materials
%   model      fields used by sem_solve_pml / sem2_solve_pml / sem_export_paraview, plus
%              .lamQ .muQ (Lame constants per quadrature point), .cp/.cs (fastest P, slowest S),
%              .waveSpeed (= fastest cp, for sem_pml_profile)
%
%   See also SEM2_SOLVE_PML, TEST_SEM2_HOMOGENEOUS.
assert(mesh.dim == 2, 'sem2_assemble is 2D P-SV only');
ops = sem_pml_operators(mesh);
nlocal = size(mesh.conn, 2);
if isfield(materials, 'vp')
    mu  = arrayfun(@(m) m.rho*m.vs^2, materials);
    lam = arrayfun(@(m) m.rho*m.vp^2, materials) - 2*mu;
else
    mu  = arrayfun(@(m) m.E/(2*(1 + m.nu)), materials);
    lam = arrayfun(@(m) m.E*m.nu/((1 + m.nu)*(1 - 2*m.nu)), materials);
end
rho = [materials.rho];
q = repelem(elemMat(:), nlocal);                   % material of each quadrature point
lamQ = lam(q).';  muQ = mu(q).';  rhoQ = rho(q).';
w = ops.weights;
B1 = ops.B{1};  B2 = ops.B{2};
d = @(c) spdiags(c.*w, 0, numel(w), numel(w));
Kxx = B1.'*d(lamQ + 2*muQ)*B1 + B2.'*d(muQ)*B2;
Kzz = B2.'*d(lamQ + 2*muQ)*B2 + B1.'*d(muQ)*B1;
Kxz = B1.'*d(lamQ)*B2 + B2.'*d(muQ)*B1;
nnode = size(mesh.nodes, 1);
P = sparse([1:2:2*nnode, 2:2:2*nnode], 1:2*nnode, 1);   % [ux; uz] blocks -> interleaved dofs
K = P*[Kxx Kxz; Kxz.' Kzz]*P.';
massNode = accumarray(ops.globalNodes, w.*rhoQ, [nnode 1]);
M = spdiags(reshape([massNode massNode].', [], 1), 0, 2*nnode, 2*nnode);
cp = sqrt((lam + 2*mu)./rho);  cs = sqrt(mu./rho);  cs = min(cs(cs > 0));
model = struct('mesh', mesh, 'material', materials(1), 'materials', materials, 'elemMat', elemMat, ...
    'mode', 'psv', 'ndof', 2, 'M', M, 'K', (K + K.')/2, 'cp', max(cp), 'cs', cs, ...
    'lamQ', lamQ, 'muQ', muQ);
[model.dtCritical, model.lambdaMax] = sem_critical_dt(model.K, model.M);
model.waveSpeed = max(cp);
end
