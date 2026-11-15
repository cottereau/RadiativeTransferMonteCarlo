% testAcousticFluidInterface.m — acoustic fluid-fluid interface in
% propagateParticleMultiMaterial and the material = {..} path of radiativeTransfer.
%   (a) R(theta) Monte Carlo vs closed form, both sides, incl. beyond critical
%   (b) two identical materials across an interface == single-material run (statistically)
%   (c) energy conservation in a closed reflective box with an interface
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root); AddRTMCLib(root, false);
rng(1);

%% (a) R(theta)
m1 = MaterialClass(); m1.vp = 1500; m1.vs = 0; m1.rho = 1000; m1.meanFreeTime = Inf; m1.acoustics = true;
m2 = MaterialClass(); m2.vp = 1374; m2.vs = 0; m2.rho = 875;  m2.meanFreeTime = Inf; m2.acoustics = true;
mats = {m1, m2};
geo = struct('dimension', 2);
geo.bnd = struct('dir', 2, 'val', 0, 'mat', [1 2], 'type', '');
N = 2e5;
Rth = @(cA, rA, cB, rB, th) rfun(cA*rA, cB*rB, cos(th), (cB/cA)*sin(th));
for from = 1:2
    A = mats{from}; B = mats{3-from};
    sgn = 3 - 2*from;                 % 1 -> 2 moves +y, 2 -> 1 moves -y
    for thd = [0 30 60 75]
        th = deg2rad(thd);
        P = struct('d', 2, 'N', N, 'x', repmat([0 -sgn*1e-4 0], N, 1), ...
            'dir', repmat([sin(th) sgn*cos(th) 0], N, 1), 'perp', repmat([cos(th) -sgn*sin(th) 0], N, 1), ...
            'p', true(N, 1), 't', zeros(N, 1), 'alive', true(N, 1), 'matIdx', from*ones(N, 1));
        P = propagateParticleMultiMaterial(mats, geo, P, 1e-3/A.vp);   % 1 mm of travel, one crossing
        Rmc = mean(P.matIdx == from);
        Rex = Rth(A.vp, A.rho, B.vp, B.rho, th);
        tol = 5*sqrt(max(Rex*(1-Rex), 1/N)/N);
        fprintf('(a) %d->%d  %2d deg  R_mc %.5f  R %.5f  R+T %.3f\n', from, 3-from, thd, Rmc, Rex, Rmc + mean(P.matIdx ~= from));
        assert(abs(Rmc - Rex) < tol, 'R mismatch');
        assert(all(P.matIdx == from | P.matIdx == 3-from) && all(P.alive), 'R+T != 1');
        tr = P.matIdx ~= from;        % Snell on the transmitted ones
        if any(tr)
            assert(max(abs(abs(P.dir(tr, 1)) - (B.vp/A.vp)*sin(th))) < 1e-12, 'Snell');
        end
    end
end

%% (b) identical materials across an interface vs single material
geo2 = struct('dimension', 2, 'frame', 'spherical');
src = struct('numberParticles', 1e5, 'position', [0 0], 'lambda', 1e-3);
obsv = struct('x', 0:0.25:6, 'y', [-pi pi], 'directions', [0 pi], 'time', 0:0.25:6);
newMat = @() setRho(MaterialClass(geo2, 1, true, 1, [0.3 0.3], 0, 'exp', 0.3), 1);
rng(2); oS = radiativeTransfer(geo2, src, newMat(), obsv);
geo2.bnd = struct('dir', 2, 'val', 0.5, 'mat', [1 2], 'type', '');
rng(3); oM = radiativeTransfer(geo2, src, {newMat(), newMat()}, obsv);
eS = squeeze(oS.energyDensity); eM = squeeze(oM.energyDensity);
sig = max(eS(:)) > 0;
big = eS > 0.05*max(eS(:));
relErr = max(abs(eM(big) - eS(big)) ./ eS(big));
fprintf('(b) max rel diff where E > 5%% of max: %.3f  (total energy %.4f vs %.4f)\n', relErr, oM.energy(end), oS.energy(end));
assert(sig && relErr < 0.12, 'identical-material interface changes the result');

%% (c) energy conservation, closed reflective box with a contrasted interface
geo3 = struct('dimension', 2, 'frame', 'spherical');
geo3.bnd = [struct('dir', 1, 'val', -1, 'mat', [], 'type', 'reflective'), ...
            struct('dir', 1, 'val',  1, 'mat', [], 'type', 'reflective'), ...
            struct('dir', 2, 'val', -1, 'mat', [], 'type', 'reflective'), ...
            struct('dir', 2, 'val',  1, 'mat', [], 'type', 'reflective'), ...
            struct('dir', 2, 'val', 0.3, 'mat', [1 2], 'type', '')];
w1 = MaterialClass(geo3, 1, true, 1, [0.3 0.3], 0, 'exp', 0.3); w1.rho = 1;
w2 = MaterialClass(geo3, 1, true, 0.8, [0 0], 0, 'exp', 0.3);   w2.rho = 0.6;   % non-scattering region
obs3 = struct('x', 0:0.05:1.5, 'y', [-pi pi], 'directions', [0 pi], 'time', 0:0.5:10);
src3 = struct('numberParticles', 2e4, 'position', [0 0], 'lambda', 1e-3);
o3 = radiativeTransfer(geo3, src3, {w1, w2}, obs3);
fprintf('(c) total energy min %.6f max %.6f\n', min(o3.energy(2:end)), max(o3.energy(2:end)));
assert(max(abs(o3.energy(2:end) - 1)) < 1e-12, 'energy not conserved');

disp('testAcousticFluidInterface: all passed');

function m = setRho(m, r)
m.rho = r;
end

function R = rfun(ZA, ZB, cos1, sin2)
if sin2 >= 1, R = 1; return; end
cos2 = sqrt(1 - sin2^2);
R = ((ZB*cos1 - ZA*cos2) / (ZB*cos1 + ZA*cos2))^2;
end
