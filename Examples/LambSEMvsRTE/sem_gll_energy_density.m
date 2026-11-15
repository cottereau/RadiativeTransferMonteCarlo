function [e, ops] = sem_gll_energy_density(S, k, ops)
%SEM_GLL_ENERGY_DENSITY  Energy density (kinetic + strain) of a SEM 2D snapshot, computed
%   element by element exactly as the SEM itself stores it (sem_lamb_ricker_2d,
%   sem_stoneley_ricker_2d), 4th order in time.
%
%   [e, ops] = sem_gll_energy_density(S, k)        S = load(<run>.mat), k snapshot index
%   [e, ops] = sem_gll_energy_density(S, k, ops)   reuse the operators
%
%   e    nz-by-nx energy density on the saved grid S.z x S.x; sum(ops.W2.*e, 'all') is the
%        energy per unit length = 1/2 v'Mv + 1/2 u'Ku of the SEM on the physical domain
%   ops  .W2 (nz-by-nx nodal quadrature weights), and for snapshot k the nodal energies
%        .eP = (lambda + 2 mu)(div u)^2 w and .eS = mu (curl u)^2 w (nz-by-nx), from which
%        the P / S split is summed
%
%   Gradients are taken INSIDE each element (sem_pml_operators B, GLL), with that element's
%   material: across an interface the strain is discontinuous, and averaging derivatives at
%   the shared nodes (the first version of this function) put the fluid's free tangential
%   shear into the solid's mu at z = 0 and created energy (+10 % in the solid-fluid runs).
%   The quadrature-point contributions are then gathered on the nodes for the maps.
%   Needs k in 3 .. numel(S.t) - 2 (five-point time stencil).
if nargin < 3 || isempty(ops)
    addpath(S.opts.SemDir);
    x = S.x(:);  z = S.z(:);  p = S.opts.p;
    nel = round([numel(x) - 1, numel(z) - 1]/p);
    mesh = sem_mesh([x(1) x(end); z(1) z(end)], nel, p);
    zc = mean(reshape(mesh.nodes(mesh.conn.', 2), [], size(mesh.conn, 1)), 1).';
    up = isfield(S, 'vp2') & (zc < 0);                          % element in medium 2
    nO = size(mesh.nodes, 1);  ops.copy = zeros(0, 1);  ops.copyX = zeros(0, 1);
    if isfield(S, 'UxF0') && isfield(S, 'ifaceKind') && strcmp(S.ifaceKind, 'solid-fluid')
        [mesh, tie] = sem2_slip_mesh(mesh, up);                 % slip interface: fluid copies
        ops.copy = tie(:, 2);  ops.origOfCopy = tie(:, 1);
        ops.copyX = round(interp1(x, 1:numel(x), mesh.nodes(tie(:,2), 1)));
    end
    ixn = round(interp1(x, 1:numel(x), mesh.nodes(1:nO,1)));    % mesh node -> saved grid
    izn = round(interp1(z, 1:numel(z), mesh.nodes(1:nO,2)));
    assert(max(abs(x(ixn) - mesh.nodes(1:nO,1))) < 1e-6 && max(abs(z(izn) - mesh.nodes(1:nO,2))) < 1e-6, ...
        'Saved grid does not match the rebuilt element mesh');
    ops.lin = sub2ind([numel(z) numel(x)], izn, ixn);
    ops.copyLin = ops.lin(tie_or_empty(ops));                   % the copies' original grid points
    q = sem_pml_operators(mesh);
    ops.B1 = q.B{1};  ops.B2 = q.B{2};  ops.w = q.weights;  ops.gn = q.globalNodes;
    rho = S.rho + 0*zc;  vp = S.vp + 0*zc;  vs = S.vs + 0*zc;
    if isfield(S, 'vp2'), rho(up) = S.rho2;  vp(up) = S.vp2;  vs(up) = S.vs2; end
    nl = size(mesh.conn, 2);
    ops.rhoQ = repelem(rho, nl);  ops.muQ = repelem(rho.*vs.^2, nl);
    ops.lamQ = repelem(rho.*vp.^2, nl) - 2*ops.muQ;
    nn = size(mesh.nodes, 1);  ops.nn = nn;  ops.nO = nO;  ops.sz = [numel(z) numel(x)];
    ops.mass = accumarray(ops.gn, ops.w.*ops.rhoQ, [nn 1]);      % lumped GLL mass per node
    ops.W2 = toGrid(ops, accumarray(ops.gn, ops.w, [nn 1]));
end
t = S.t(:).';
dt = mean(diff(t(k-2:k+2)));
c = [1 -8 0 8 -1]/(12*dt);
vx = 0;  vz = 0;
for j = [1 2 4 5]
    vx = vx + c(j)*double(S.Ux(:,:,k-3+j));
    vz = vz + c(j)*double(S.Uz(:,:,k-3+j));
end
ux = double(S.Ux(:,:,k));  uz = double(S.Uz(:,:,k));
ux = ux(ops.lin);  uz = uz(ops.lin);  vx = vx(ops.lin);  vz = vz(ops.lin);   % mesh node order
if ~isempty(ops.copy)                                     % fluid side of the slip interface
    uxF = double(S.UxF0(ops.copyX, k));  vxF = 0;
    for j = [1 2 4 5], vxF = vxF + c(j)*double(S.UxF0(ops.copyX, k-3+j)); end
    ux = [ux; uxF];  vx = [vx; vxF];
    uz = [uz; uz(ops.origOfCopy)];  vz = [vz; vz(ops.origOfCopy)];
end
uxx = ops.B1*ux;  uxz = ops.B2*ux;  uzx = ops.B1*uz;  uzz = ops.B2*uz;      % per quadrature point
dv = uxx + uzz;  cu = uzx - uxz;  exz = 0.5*(uxz + uzx);
eStrain = ops.w.*(0.5*ops.lamQ.*dv.^2 + ops.muQ.*(uxx.^2 + uzz.^2 + 2*exz.^2));
nodalE = accumarray(ops.gn, eStrain, [ops.nn 1]) + 0.5*ops.mass.*(vx.^2 + vz.^2);
ops.eP = toGrid(ops, accumarray(ops.gn, ops.w.*(ops.lamQ + 2*ops.muQ).*dv.^2, [ops.nn 1]));
ops.eS = toGrid(ops, accumarray(ops.gn, ops.w.*ops.muQ.*cu.^2, [ops.nn 1]));
e = toGrid(ops, nodalE)./ops.W2;
end

function G = toGrid(ops, v)
% nodal values on the grid; a slip copy adds onto its original grid point
G = zeros(ops.sz);  G(ops.lin) = v(1:ops.nO);
if numel(v) > ops.nO, G(ops.copyLin) = G(ops.copyLin) + v(ops.nO+1:end); end
end

function i = tie_or_empty(ops)
i = zeros(0, 1);
if ~isempty(ops.copy), i = ops.origOfCopy; end
end
