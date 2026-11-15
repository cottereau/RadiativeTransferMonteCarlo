function lambCylK1Ref(file, opts)
%LAMBCYLK1REF  MATLAB reference for the C++ cylinder with a K1 source.
%   lambCylK1Ref(file)   homogeneous free cylinder of the SEM case (R 55 mm, h 230 mm at 500 kHz),
%   explosion 0.1 mm below the top face, no scattering. Writes to file (lambExportCpp: model,
%   geometry, edge table, the K1 particles) and, under /ref, the MATLAB propagation:
%     /ref/t, /ref/E (5 x nt: P, S, Rayleigh top, bottom, wall, after each step);
%     /ref/snapT, /ref/rEdges, /ref/zEdges, /ref/H (nr x nz x 2 x nsnap: P, S energy per cell).
%   Tested by cpp_rtmclib/src/test_lamb_k1cyl.cpp (same particles, same dt).
arguments
    file (1,:) char
    opts.N (1,1) double = 2e4
    opts.dt (1,1) double = 1
    opts.tEnd (1,1) double = 250
    opts.seed (1,1) double = 1
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
vp = 4814.4/2962.1;  f0 = 500e3;  L0 = 2962.1/(2*pi*f0);           % length unit vs/omega [m]
M = LambModel(lamb.Interface(lamb.Medium(1, vp, 1)), 1);
M.geom = struct('R', 0.055/L0, 'h', 0.23/L0);  M.edge = lambEdgeTable(vp);
P = initializeParticlesLamb(M, lamb.PointSource('moment', eye(3), 1e-4/L0), opts.N);
P.face = ones(P.N, 1);
if isfile(file), delete(file); end
lambExportCpp(M, file, P);
nt = round(opts.tEnd/opts.dt);  E = zeros(5, nt);
snapT = [40 120 250];  rEdges = linspace(0, M.geom.R, 7);  zEdges = linspace(0, M.geom.h, 13);
H = zeros(numel(rEdges) - 1, numel(zEdges) - 1, 2, numel(snapT));  t0 = tic;
for it = 1:nt
    P = propagateParticleCylinder(M, P, opts.dt);
    a = P.alive;  iw = a & P.mode == 11;
    E(:, it) = [sum(P.E(a & P.mode == 1)); sum(P.E(a & P.mode == 2));
                sum(P.E(iw & P.face == 1)); sum(P.E(iw & P.face == 2)); sum(P.E(iw & P.face == 3))];
    k = find(abs(snapT - it*opts.dt) < opts.dt/2);
    if ~isempty(k)
        ir = discretize(hypot(P.x(:, 1), P.x(:, 2)), rEdges);  iz = discretize(P.x(:, 3), zEdges);
        for m = 1:2
            s = a & P.mode == m & ~isnan(ir) & ~isnan(iz);
            H(:, :, m, k) = accumarray([ir(s) iz(s)], P.E(s), size(H, 1:2));
        end
    end
    if mod(it, 50) == 0, fprintf('  t %4.0f: P %.4g S %.4g R %.4g/%.4g/%.4g  [%.0f s]\n', it*opts.dt, E(:, it), toc(t0)); end
end
h5create(file, '/ref/t', [1 nt]);  h5write(file, '/ref/t', (1:nt)*opts.dt);
h5create(file, '/ref/E', size(E));  h5write(file, '/ref/E', E);
h5create(file, '/ref/snapT', size(snapT));  h5write(file, '/ref/snapT', snapT);
h5create(file, '/ref/rEdges', size(rEdges));  h5write(file, '/ref/rEdges', rEdges);
h5create(file, '/ref/zEdges', size(zEdges));  h5write(file, '/ref/zEdges', zEdges);
h5create(file, '/ref/H', size(H));  h5write(file, '/ref/H', H);
h5create(file, '/ref/L0', [1 1]);  h5write(file, '/ref/L0', L0);
fprintf('lambCylK1Ref: %d particles, %.0f s, written to %s\n', P.N, toc(t0), file);
end
