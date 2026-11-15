function out = sem_lamb_ricker_2d(depthLambda, opts)
%SEM_LAMB_RICKER_2D  2D P-SV spectral-element reference for the Lamb RTE cases: a vertical
%   point force with a Ricker wavelet at depth depthLambda*lambda_S below a free surface.
%
%   out = sem_lamb_ricker_2d(depthLambda)
%   out = sem_lamb_ricker_2d(depthLambda, opts)
%
%   Granite, f0 = 500 Hz, as the free surface of testInterfacePointSourceLamb (rho 2700, vp 5500, vs 3200);
%   lambda_S = vs/f0 = 6.4 m. Uses SEMWavePropagation (sem_mesh / sem_assemble /
%   sem_solve_pml) as is: free top (y = 0, depth positive downward), PML on the sides and
%   bottom. Plane strain, i.e. a LINE source -- not the 3D point source of the RTE cases,
%   so the energy split between body and Rayleigh waves is not expected to match the 3D
%   theory number for number; what is compared is how the Rayleigh wave appears with depth.
%
%   Outputs in opts.OutDir (default /Volumes/Data/RTELamb/SEM):
%     SEM_Lamb_<d>lambda.gif           |u| on the x-z plane, one frame per snapshot
%     SEM_Lamb_<d>lambda_section.png   surface record section u_z(x, t), with the P, S
%                                      and Rayleigh moveouts drawn on top
%     SEM_Lamb_<d>lambda.mat           surface traces and the x-z snapshots (single)
%   The GIF and the PNG are drawn by sem_lamb_plots from the .mat, so they can be redone
%   without rerunning the simulation: sem_lamb_plots('/Volumes/Data/RTELamb/SEM/SEM_Lamb_1lambda.mat').
%
%   See also SEM_LAMB_PLOTS.
%
%   opts: f0 (500), p (4), hElem (2.5 m), halfWidth (120 m), depth (110 m), pml (20 m),
%         tEnd (0.05 s), nSnap (250), GifResolution (72), ParaView (true: .pvd + .vtu of the
%         whole mesh, PML included, in OutDir/paraview/<tag>/), OutDir, SemDir (path to
%         SEMWavePropagation/src), TopPML (false; true: PML on the top face too = full space,
%         tag SEM_Full_<d>lambda).

if nargin < 2, opts = struct; end
here = fileparts(mfilename('fullpath'));
def = struct('f0', 500, 'p', 4, 'hElem', 2.5, 'halfWidth', 120, 'depth', 110, 'pml', 20, ...
    'tEnd', 0.05, 'nSnap', 250, 'GifResolution', 72, 'ParaView', true, 'OutDir', '/Volumes/Data/RTELamb/SEM', 'TopPML', false, ...
    'SemDir', fullfile(here, '..', '..', '..', '..', 'SEMWavePropagation', 'src'));
for f = fieldnames(def).'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = def.(f{1}); end
end
addpath(opts.SemDir);
if ~isfolder(opts.OutDir), mkdir(opts.OutDir); end

% --- material: granite, as in the RTE free-surface cases ---------------------------------
rho = 2700; vp = 5500; vs = 3200;
mu = rho*vs^2;  nu = (vp^2 - 2*vs^2)/(2*(vp^2 - vs^2));
material = struct('E', 2*mu*(1 + nu), 'nu', nu, 'rho', rho);
cR = rayleighSpeed(vp, vs);
lambdaS = vs/opts.f0;
zs = depthLambda*lambdaS;
assert(zs < opts.depth - 2*lambdaS, 'Source too deep for opts.depth');
tag = sprintf('SEM_Lamb_%glambda', depthLambda);
if opts.TopPML, tag = sprintf('SEM_Full_%glambda', depthLambda); end   % full space: PML on all four faces
fprintf('\n=== %s: z_s = %.2f m (lambda_S = %.2f m, c_R = %.1f m/s) ===\n', tag, zs, lambdaS, cR);

% --- mesh: physical [-W, W] x [0, D], PML on sides and bottom, none on top (TopPML: also top) -
W = opts.halfWidth;  D = opts.depth;  L = opts.pml;
physicalBounds = [-W W; 0 D];
thickness = [L L; L*opts.TopPML L];
nel = round([(2*W + 2*L) (D + sum(thickness(2,:)))]/opts.hElem);
mesh = sem_mesh([physicalBounds(:,1) - thickness(:,1), physicalBounds(:,2) + thickness(:,2)], nel, opts.p);
ppw = sem_points_per_wavelength(mesh, material, 'PSV', 1.5*opts.f0);
fprintf('    %d x %d elements, p = %d, %d nodes, %.1f GLL intervals per lambda_S at 1.5 f0\n', ...
    nel(1), nel(2), opts.p, size(mesh.nodes, 1), ppw);
% ponytail: resolution checked at 1.5 f0 (the Ricker still has energy above), not 2.5 f0 --
% raise opts.p or lower opts.hElem if the dispersion at the highest frequencies matters
assert(ppw >= 5, 'Mesh must have at least five GLL intervals per wavelength at 1.5 f0');
model = sem_assemble(mesh, material, 'PSV');
pml = sem_pml_profile(model, physicalBounds, thickness);

% --- Ricker source, vertical force -------------------------------------------------------
t0 = 1.5/opts.f0;
tw = linspace(0, 2*t0, 401);
a = (pi*opts.f0*(tw - t0)).^2;
waveform = struct('time', tw, 'values', (1 - 2*a).*exp(-a));
source = struct('position', [0 zs], 'direction', 2, 'waveform', waveform);

options.dt = 0.5*model.dtCritical;
options.snapshotEvery = max(1, round(opts.tEnd/options.dt/opts.nSnap));
tic;
result = sem_solve_pml(model, pml, source, opts.tEnd, options);
fprintf('    solved in %.0f s (dt = %.3g s, %d snapshots)\n', toc, result.dt, numel(result.time));
if opts.ParaView
    pvd = sem_export_paraview(model, result, fullfile(opts.OutDir, 'paraview', tag, tag));
    fprintf('    ParaView: %s\n', pvd);
end

% --- physical-domain grid (the GLL nodes form a tensor grid) ------------------------------
[xu, ~, ix] = unique(mesh.nodes(:,1));
[zu, ~, iz] = unique(mesh.nodes(:,2));
keepX = xu >= -W - 1e-9 & xu <= W + 1e-9;
keepZ = zu >= -1e-9 & zu <= D + 1e-9;
nt = numel(result.time);
t = result.time;
Ux = zeros(numel(zu), numel(xu), nt, 'single');  Uz = Ux;
lin = sub2ind([numel(zu) numel(xu)], iz, ix);
for k = 1:nt
    u = reshape(result.U(:,k), 2, []).';
    g = zeros(numel(zu), numel(xu));  g(lin) = u(:,1);  Ux(:,:,k) = g;
    g(lin) = u(:,2);  Uz(:,:,k) = g;
end
clear result
x = xu(keepX);  z = zu(keepZ);
Ux = Ux(keepZ, keepX, :);  Uz = Uz(keepZ, keepX, :);
surfUx = squeeze(Ux(1,:,:));  surfUz = squeeze(Uz(1,:,:));      % z = 0 row, nx-by-nt

% --- outputs --------------------------------------------------------------------------------
save(fullfile(opts.OutDir, [tag '.mat']), 'x', 'z', 't', 'Ux', 'Uz', 'surfUx', 'surfUz', ...
    'zs', 'depthLambda', 'lambdaS', 'vp', 'vs', 'cR', 'rho', 't0', 'opts', '-v7.3');
clear Ux Uz surfUx surfUz
sem_lamb_plots(fullfile(opts.OutDir, [tag '.mat']));          % GIF + record section, from the .mat
out = struct('tag', tag, 'zs', zs, 'cR', cR, 'x', x, 'z', z, 't', t);
fprintf('    outputs in %s\n', opts.OutDir);
end

% ===========================================================================================
function c = rayleighSpeed(vp, vs)
% Root of the Rayleigh function (2 - c^2/vs^2)^2 = 4 sqrt(1 - c^2/vp^2) sqrt(1 - c^2/vs^2).
f = @(c) (2 - c.^2/vs^2).^2 - 4*sqrt(1 - c.^2/vp^2).*sqrt(1 - c.^2/vs^2);
c = fzero(f, [0.8 0.99]*vs);
end
