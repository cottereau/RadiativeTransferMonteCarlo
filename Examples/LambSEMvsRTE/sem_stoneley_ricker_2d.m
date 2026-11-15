function out = sem_stoneley_ricker_2d(depthLambda, opts)
%SEM_STONELEY_RICKER_2D  2D P-SV spectral-element reference for the solid-solid Lamb RTE case:
%   vertical line force with a Ricker wavelet at z_s = depthLambda*lambda_S1 below a welded
%   interface.
%
%   out = sem_stoneley_ricker_2d(depthLambda)
%   out = sem_stoneley_ricker_2d(depthLambda, opts)
%
%   opts.Interface = 'solid-solid' (default): media as the solid-solid case of testInterfacePointSourceLamb (a Stoneley wave
%   exists): medium 1 (z > 0, source side) rho 2700, vp 6420, vs 3040; medium 2 (z < 0) rho
%   19300, vp 5220, vs 2890.
%   opts.Interface = 'solid-fluid': media as the solid-fluid case of testInterfacePointSourceLamb: soft rock rho 2400,
%   vp 2200, vs 1100; water rho 1000, c 1500 (mu = 0 elements, displacement form). Smaller,
%   finer default domain (scaled with lambda_S1 = 2.2 m), tags SEM_Scholte_*. f0 = 500 Hz.
%   Physical x in [-W, W], z in [-H2, D]; PML on all four sides; the interface z = 0 lies on
%   an element boundary. Uses sem2_assemble / sem2_solve_pml (material per element; checked
%   against SEMWavePropagation by testSem2Homogeneous).
%
%   Outputs in opts.OutDir (default /Volumes/Data/RTELamb/SEM_solidsolid), as sem_lamb_ricker_2d:
%     SEM_Stoneley_<d>lambda.mat (x, z, t, Ux, Uz, the interface traces surfUx/surfUz at z = 0,
%     both media; for solid-fluid the grid holds the solid side at z = 0 and UxF0 the fluid
%     side's slipping u_x there, sem2_slip_mesh), .gif and _section.png (sem_lamb_plots), paraview/<tag>/ every
%     opts.ParaViewEvery-th snapshot.
%
%   opts: f0 (500), p (4), hElem (2 m), halfWidth (120), depth (80, medium 1), height (60,
%         medium 2), pml (20), tEnd (0.05), nSnap (200), ParaView (true), ParaViewEvery (2),
%         OutDir, SemDir.
if nargin < 2, opts = struct; end
here = fileparts(mfilename('fullpath'));
def = struct('f0', 500, 'p', 4, 'hElem', 2, 'halfWidth', 120, 'depth', 80, 'height', 60, 'pml', 20, ...
    'tEnd', 0.05, 'nSnap', 200, 'ParaView', true, 'ParaViewEvery', 2, ...
    'OutDir', '/Volumes/Data/RTELamb/SEM_solidsolid', 'Interface', 'solid-solid', ...
    'SemDir', fullfile(here, '..', '..', '..', '..', 'SEMWavePropagation', 'src'));
if isfield(opts, 'Interface') && strcmp(opts.Interface, 'solid-fluid')
    % Scholte c = 943 m/s: 0.75 m elements give 5.1 GLL intervals per wavelength at 1.5 f0;
    % all extents are whole elements and z = 0 is an element boundary
    def.hElem = 0.75;  def.halfWidth = 52.5;  def.depth = 52.5;  def.height = 21;
    def.pml = 7.5;  def.tEnd = 0.06;  def.nSnap = 240;  def.ParaViewEvery = 4;
    def.OutDir = '/Volumes/Data/RTELamb/SEM_solidfluid';
end
for f = fieldnames(def).'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = def.(f{1}); end
end
addpath(opts.SemDir);
addpath(fullfile(here, '..', '..', 'lamb'));
if ~isfolder(opts.OutDir), mkdir(opts.OutDir); end

% --- media ------------------------------------------------------------------------------------
switch opts.Interface
    case 'solid-solid'
        rho = [2700 19300];  vp = [6420 5220];  vs = [3040 2890];
        iface = lamb.Interface(lamb.Medium(rho(1), vp(1), vs(1)), lamb.Medium(rho(2), vp(2), vs(2)));
        ifName = 'Stoneley';
    case 'solid-fluid'
        rho = [2400 1000];  vp = [2200 1500];  vs = [1100 0];
        iface = lamb.Interface(lamb.Medium(rho(1), vp(1), vs(1)), lamb.Medium(rho(2), vp(2)));
        ifName = 'Scholte';
end
mat = arrayfun(@(i) struct('rho', rho(i), 'vp', vp(i), 'vs', vs(i)), 1:2);
poles = lamb.findPoles(iface, 2*pi*opts.f0);
cSt = poles(1).c;
lambdaS = vs(1)/opts.f0;
zs = depthLambda*lambdaS;
assert(zs < opts.depth - 2*lambdaS, 'Source too deep for opts.depth');
tag = sprintf('SEM_%s_%glambda', ifName, depthLambda);
fprintf('\n=== %s: z_s = %.2f m (lambda_S1 = %.2f m, %s c = %.1f m/s) ===\n', tag, zs, lambdaS, ifName, cSt);

% --- mesh ---------------------------------------------------------------------------------
W = opts.halfWidth;  D = opts.depth;  H = opts.height;  L = opts.pml;
physicalBounds = [-W W; -H D];
thickness = [L L; L L];
lo = physicalBounds(:,1) - thickness(:,1);  hi = physicalBounds(:,2) + thickness(:,2);
nel = round((hi - lo).'/opts.hElem);
assert(abs((0 - lo(2))/opts.hElem - round((0 - lo(2))/opts.hElem)) < 1e-9, 'z = 0 must be an element boundary');
mesh = sem_mesh([lo hi], nel, opts.p);
cMin = min([vs(vs > 0), cSt]);                         % slowest wave, the interface wave included
ppw = min(arrayfun(@(a) (cMin/(1.5*opts.f0))/max(diff(unique(mesh.nodes(:,a)))), 1:2));
fprintf('    %d x %d elements, p = %d, %d nodes, %.1f GLL intervals per slowest wavelength at 1.5 f0\n', ...
    nel(1), nel(2), opts.p, size(mesh.nodes, 1), ppw);
assert(ppw >= 5, 'Mesh must have at least five GLL intervals per wavelength at 1.5 f0');
zc = mean(reshape(mesh.nodes(mesh.conn.', 2), [], size(mesh.conn, 1)), 1).';
elemMat = 1 + (zc < 0);                                  % medium 2 above the interface
nOrig = size(mesh.nodes, 1);  tie = zeros(0, 2);
if strcmp(opts.Interface, 'solid-fluid')                 % inviscid fluid: tangential slip
    [mesh, tie] = sem2_slip_mesh(mesh, elemMat == 2);
end
model = sem2_assemble(mesh, mat, elemMat);
model.tie = tie;
pml = sem_pml_profile(model, physicalBounds, thickness);

% --- Ricker source, vertical force -------------------------------------------------------
t0 = 1.5/opts.f0;
tw = linspace(0, 2*t0, 401);
a = (pi*opts.f0*(tw - t0)).^2;
source = struct('position', [0 zs], 'direction', 2, 'waveform', struct('time', tw, 'values', (1 - 2*a).*exp(-a)));
options.dt = 0.5*model.dtCritical;
options.snapshotEvery = max(1, round(opts.tEnd/options.dt/opts.nSnap));
tic;
result = sem2_solve_pml(model, pml, source, opts.tEnd, options);
fprintf('    solved in %.0f s (dt = %.3g s, %d snapshots)\n', toc, result.dt, numel(result.time));
if opts.ParaView
    sub = 1:opts.ParaViewEvery:numel(result.time);
    pvd = sem_export_paraview(model, struct('time', result.time(sub), 'U', result.U(:, sub)), ...
        fullfile(opts.OutDir, 'paraview', tag, tag));
    fprintf('    ParaView: %s (%d frames)\n', pvd, numel(sub));
end

% --- physical-domain grid ------------------------------------------------------------------
nodesO = mesh.nodes(1:nOrig, :);                          % solid-side / regular nodes
[xu, ~, ix] = unique(nodesO(:,1));
[zu, ~, iz] = unique(nodesO(:,2));
keepX = xu >= -W - 1e-9 & xu <= W + 1e-9;
keepZ = zu >= -H - 1e-9 & zu <= D + 1e-9;
nt = numel(result.time);  t = result.time;
Ux = zeros(numel(zu), numel(xu), nt, 'single');  Uz = Ux;
lin = sub2ind([numel(zu) numel(xu)], iz, ix);
[~, ixF] = ismember(mesh.nodes(tie(:,2), 1), xu);         % fluid-side copies on z = 0
UxF0 = zeros(numel(xu), nt, 'single');
for k = 1:nt
    u = reshape(result.U(:,k), 2, []).';
    g = zeros(numel(zu), numel(xu));  g(lin) = u(1:nOrig,1);  Ux(:,:,k) = g;
    g(lin) = u(1:nOrig,2);  Uz(:,:,k) = g;
    if ~isempty(tie), UxF0(ixF, k) = u(tie(:,2), 1); end
end
clear result
x = xu(keepX);  z = zu(keepZ);
Ux = Ux(keepZ, keepX, :);  Uz = Uz(keepZ, keepX, :);
UxF0 = UxF0(keepX, :);                                     % fluid-side u_x at z = 0 (slip)
[~, i0] = min(abs(z));
surfUx = squeeze(Ux(i0,:,:));  surfUz = squeeze(Uz(i0,:,:));    % interface row, nx-by-nt

% names read by sem_lamb_plots / the energy scripts: medium 1 as vp/vs/rho, the interface wave
% speed as cR, plus medium 2 and the interface kind
vp1 = vp(1); vs1 = vs(1); rho1 = rho(1); vp2 = vp(2); vs2 = vs(2); rho2 = rho(2);
cR = cSt;  ifaceKind = opts.Interface;
save(fullfile(opts.OutDir, [tag '.mat']), 'x', 'z', 't', 'Ux', 'Uz', 'surfUx', 'surfUz', ...
    'zs', 'depthLambda', 'lambdaS', 't0', 'opts', 'cR', 'ifName', 'ifaceKind', 'UxF0', ...
    'vp1', 'vs1', 'rho1', 'vp2', 'vs2', 'rho2', '-v7.3');
S = struct('vp', vp1, 'vs', vs1, 'rho', rho1);                      %#ok<NASGU>
save(fullfile(opts.OutDir, [tag '.mat']), '-struct', 'S', '-append');
clear Ux Uz surfUx surfUz
sem_lamb_plots(fullfile(opts.OutDir, [tag '.mat']));
out = struct('tag', tag, 'zs', zs, 'cSt', cSt, 'x', x, 'z', z, 't', t);
fprintf('    outputs in %s\n', opts.OutDir);
end

