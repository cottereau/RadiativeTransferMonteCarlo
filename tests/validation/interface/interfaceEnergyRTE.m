function out = interfaceEnergyRTE(matArray, modeIn, thetaDeg, N, opts)
%INTERFACEENERGYRTE  Run the RTE through one flat interface and log energy.
%
%   out = interfaceEnergyRTE(matArray, modeIn, thetaDeg, N, opts) launches a
%   finite plane-wave packet of N particles of type modeIn ('P', 'SV' or
%   'SH') at thetaDeg from the normal, inside matArray{1} (z > 0, incidence
%   side), lets radiativeTransfer carry it across the interface at z = 0 into
%   matArray{2} (z < 0), and records the energy in each outgoing channel at
%   every output time. Same convention and channels as planeWaveParticles and
%   energyTimeSeries, on which it is built.
%
%   out.t          1 x nTime, output times (s)
%   out.tHitCenter time at which the packet centre reaches z = 0 (s)
%   out.tHitMax    time by which every particle has reached z = 0 (s)
%   out.E          nTime x 7, columns
%                    1 P1    2 SV1   3 SH1    (reflected, still in medium 1)
%                    4 P2    5 SV2   6 SH2    (transmitted into medium 2)
%                    7 total
%                  a fluid medium carries its energy in its P column (Pf)
%   out.final      1 x 7, energies averaged over the settled window
%   out.labels     channel names
%
%   opts (optional): .aperture (20), .zCenter (80), .nTime (160), .tEndFactor (1.25)
%
%   Called with no arguments it runs a self-check on a shale/sandstone pair
%   at 25 degrees and compares every channel against ZoeppritzSolid, which is
%   also the smallest useful example of how to call it:
%
%     m1  = makeInterfaceMaterial(3000,1500,2200);   % medium 1, z > 0
%     m2  = makeInterfaceMaterial(4500,2600,2600);   % medium 2, z < 0
%     out = interfaceEnergyRTE({m1,m2}, 'P', 25, 50000);
%
%   See also PLANEWAVEPARTICLES, ENERGYTIMESERIES, RADIATIVETRANSFER.

if nargin == 0
    out = selfCheck();
    return
end
if nargin < 5, opts = struct; end
opts = applyDefaults(opts, struct('aperture', 20, 'zCenter', 80, 'nTime', 160, 'tEndFactor', 1.25));

[P, geometry, tEnd] = planeWaveParticles(matArray, modeIn, thetaDeg, N, ...
    'aperture', opts.aperture, 'zCenter', opts.zCenter);
tHitMax = tEnd/1.25;
c = [matArray{1}.vp matArray{1}.vs];
tHitCenter = opts.zCenter/(c(1 + ~strcmpi(modeIn, 'P'))*cosd(thetaDeg));

s = energyTimeSeries(matArray, geometry, P, opts.tEndFactor*tHitMax, opts.nTime);
labels = {'P1','SV1','SH1','P2','SV2','SH2','total'};
E = zeros(opts.nTime, 7);
for k = 1:6
    n = labels{k};
    if ~isfield(s.E, n) && n(1) == 'P', n = 'Pf'; end      % fluid medium
    if isfield(s.E, n), E(:,k) = s.E.(n).'; end
end
E(:,7) = sum(E(:,1:6), 2);

settled = s.t > 1.10*tHitMax;
out = struct('t', s.t, 'tHitCenter', tHitCenter, 'tHitMax', tHitMax, ...
             'E', E, 'final', mean(E(settled,:), 1), 'labels', {labels});
end

% -------------------------------------------------------------------------
function out = selfCheck()
% Smallest run that would fail if the transport, the channel bookkeeping or
% the polarization handling broke: one pair, one angle, every channel checked
% against ZoeppritzSolid and the total required to close at 1.
fprintf('interfaceEnergyRTE self-check: shale/sandstone, P at 25 deg\n');
N = 50000; theta = 25;
vp1 = 3000; vs1 = 1500; rho1 = 2200;
vp2 = 4500; vs2 = 2600; rho2 = 2600;
matArray = {makeInterfaceMaterial(vp1,vs1,rho1), makeInterfaceMaterial(vp2,vs2,rho2)};

out = interfaceEnergyRTE(matArray, 'P', theta, N);

j1 = linspace(0,90,361);
z  = MaterialClass.ZoeppritzSolid(j1, vp1,vs1,rho1, vp2,vs2,rho2);
expected = [interp1(j1,z.E_Rpp,theta),  interp1(j1,z.E_Rpsv,theta), 0, ...
            interp1(j1,z.E_Tpp,theta),  interp1(j1,z.E_Tpsv,theta), 0, 1];

tol = 5/sqrt(N);
fprintf('  %-6s %10s %10s %10s\n','channel','should','actual','|diff|');
for k = 1:7
    d = abs(expected(k) - out.final(k));
    fprintf('  %-6s %10.4f %10.4f %10.4f   %s\n', out.labels{k}, ...
        expected(k), out.final(k), d, passTag(d < tol));
end
assert(all(abs(expected - out.final) < tol), ...
    'interfaceEnergyRTE self-check failed against ZoeppritzSolid');
assert(abs(out.final(7) - 1) < 1e-12, ...
    'interfaceEnergyRTE lost or duplicated particles: total = %.6f', out.final(7));
fprintf('  self-check PASSED (tolerance %.4f at N = %d)\n', tol, N);
end

% -------------------------------------------------------------------------
function s = passTag(ok)
if ok, s = '[PASS]'; else, s = '[FAIL]'; end
end
