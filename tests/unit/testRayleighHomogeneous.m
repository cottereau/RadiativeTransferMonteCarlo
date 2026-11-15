function testRayleighHomogeneous
%TESTRAYLEIGHHOMOGENEOUS  Self-check for rayleighHomogeneous.
%   Uses the cylinder of Homogeneo.m: 55 mm radius, 230 mm high, 500 kHz.

fprintf('testRayleighHomogeneous\n');

geometry = struct('dimension',3,'frame','cylindrical');
geometry.bnd(1) = struct('dir',3,'val',0,'axis',0);
geometry.bnd(2) = struct('dir',3,'val',-0.23,'axis',0);
geometry.bnd(3) = struct('dir',4,'val',0.055,'axis',3);

material = struct('vp',4814.4,'vs',2962.1,'rho',2210.1,'Frequency',500e3);
source   = struct('numberParticles',1,'type','point','position',[1e-9 0 0], ...
                  'direction','uniform');

xx = [0 2.5e-3:5e-4:5.5e-2];
observation = struct('x',xx,'y',[-pi pi],'z',-0.23:5e-4:0, ...
                     'directions',[0 pi],'time',0:0.5e-6:2e-4);

%% 1. Rayleigh velocity of this material
rng(11);
R = rayleighHomogeneous(geometry,source,material,observation, ...
        struct('numberParticles',4e4,'edge',[0 1]));
assert(abs(R.cR-2696.1) < 0.5,'cR = %.1f m/s, expected 2696.1',R.cR);
fprintf('  cR %.1f m/s   lambda_R %.3f mm\n',R.cR,1e3*R.lambdaR);

%% 2. with no radiation at the edges the Rayleigh energy is conserved
fR = R.partition(3);
assert(max(abs(R.energy/fR-1)) < 1e-6, ...
    'energy drifts by %.2g with purely reflecting edges',max(abs(R.energy/fR-1)));
assert(all(R.radiated == 0),'energy radiated although the edge cannot radiate');
fprintf('  energy conserved to %.1e with reflecting edges\n',max(abs(R.energy/fR-1)));

%% 3. the depth profile is the Rayleigh eigenfunction profile
% a point source on the surface puts every particle on the ring r = cR*t,
% so take the bin that carries the front
it = find(R.t >= 1e-5,1);
[~,ir] = max(sum(R.energyDensity(:,:,it),2));
prof = squeeze(R.energyDensity(ir,:,it));
zc   = R.z;
ref  = (R.M.r1(-zc).^2 + R.M.r2(-zc).^2);       % depth = -z from the top face
prof = prof/max(prof);  ref = ref/max(ref);
sel  = zc > -4*R.lambdaR;
assert(max(abs(prof(sel)-ref(sel))) < 0.02, ...
    'depth profile departs from r1^2+r2^2 by %.3f',max(abs(prof(sel)-ref(sel))));
fprintf('  depth profile matches r1^2+r2^2 to %.3f\n',max(abs(prof(sel)-ref(sel))));

%% 4. the front travels at cR
tp = [4 8 12 16]*1e-6;
for k = 1:numel(tp)
    it = find(R.t >= tp(k),1);
    surfE = sum(R.energyDensity(:,R.z > -R.lambdaR,it),2);
    [~,im] = max(surfE);
    rf = R.x(im);
    assert(abs(rf-R.cR*R.t(it)) < 2e-3, ...
        'front at %.1f mm, expected %.1f mm',1e3*rf,1e3*R.cR*R.t(it));
end
fprintf('  front tracks cR*t to better than 2 mm out to 16 us\n');

%% 5. radiating edges: Rayleigh energy plus radiated energy is conserved
rng(11);
R2 = rayleighHomogeneous(geometry,source,material,observation, ...
        struct('numberParticles',4e4,'edge',[0.30 0.12]));
bal = (R2.energy + R2.radiated)/fR;
assert(max(abs(bal-1)) < 1e-6,'edge budget off by %.2g',max(abs(bal-1)));
assert(R2.radiated(end) > 0.3*fR,'the edges radiated almost nothing');
fprintf('  edge budget closes; %.0f%% of the Rayleigh energy radiated by %.0f us\n', ...
    100*R2.radiated(end)/fR,1e6*R2.t(end));

%% 6. a non-uniform observation grid must still put the front at cR*t
% A mean step size, mean(diff(tobs)), advances every interval by the same
% amount and silently misplaces the front whenever the grid is not uniform.
rng(11);
obsNU = observation;
obsNU.time = [0 2e-6 4e-6 8e-6 16e-6 32e-6];
R3 = rayleighHomogeneous(geometry,source,material,obsNU, ...
        struct('numberParticles',4e4,'edge',[0 1]));
for it = 2:numel(R3.t)
    expected = R3.cR*R3.t(it);
    if expected > R3.x(end), continue; end          % front already past the rim
    surfE = sum(R3.energyDensity(:,R3.z > -R3.lambdaR,it),2);
    [~,im] = max(surfE);
    assert(abs(R3.x(im)-expected) < 2e-3, ...
        'non-uniform grid: front at %.1f mm at t = %.1f us, expected %.1f mm', ...
        1e3*R3.x(im),1e6*R3.t(it),1e3*expected);
end
fprintf('  front tracks cR*t on a non-uniform time grid\n');

fprintf('all checks passed\n');
end
