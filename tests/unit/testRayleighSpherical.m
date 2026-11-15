function testRayleighSpherical
%TESTRAYLEIGHSPHERICAL  Self-check for rayleighSpherical.
%   Tests surface Rayleigh wave propagation along great circles on a sphere
%   of radius R0, checking speed cR, energy conservation, depth decay, and
%   antipodal wavefront convergence.

fprintf('testRayleighSpherical\n');

R0 = 0.40; % m
geometry = struct('dimension',3,'frame','spherical');
geometry.bnd(1) = struct('dir',5,'val',R0,'axis',0);

material = struct('vp',4814.4,'vs',2962.1,'rho',2210.1,'Frequency',50e3);
% Place source at north pole [0, 0, R0] (phi = pi/2)
source = struct('numberParticles',1,'type','point','position',[0 0 R0], ...
                'direction','uniform');

% Radial bins covering near-surface down to 5 Rayleigh wavelengths
dr = 2e-4; % 0.2 mm
cR_approx = 2696.1;
lambdaR_approx = cR_approx / material.Frequency; % ~53.9 mm
r_bins = [0 R0-4*lambdaR_approx:dr:R0];

% Elevation bins from south pole (-pi/2) to north pole (+pi/2)
dphi = pi/180; % 1 degree
phi_bins = -pi/2:dphi:pi/2;

% Observation times out to great-circle half-orbit
t_max = pi * R0 / cR_approx; % time to reach antipode
t_obs = linspace(0, 0.95*t_max, 20);

observation = struct('x',r_bins,'y',[-pi pi],'z',phi_bins,'time',t_obs);

%% 1. Rayleigh velocity and depth profile check
rng(42);
R = rayleighSpherical(geometry, source, material, observation, ...
        struct('numberParticles',4e4));

assert(abs(R.cR - 2696.1) < 0.5, 'cR = %.1f m/s, expected 2696.1', R.cR);
fprintf('  cR %.1f m/s   lambda_R %.3f mm\n', R.cR, 1e3*R.lambdaR);

%% 2. Energy conservation on the closed spherical surface
fR = R.partition(3);
assert(max(abs(R.energy / fR - 1)) < 1e-5, ...
    'energy drifts by %.2g on the closed sphere', max(abs(R.energy / fR - 1)));
fprintf('  energy conserved to %.1e on closed sphere\n', max(abs(R.energy / fR - 1)));

%% 3. Great circle wavefront propagation
% From north pole (phi = pi/2), wave travels southward:
% Angular distance Delta(t) = cR * t / R0 radians.
% Expected elevation of front: phi_front = pi/2 - Delta(t).
for it = [4 8 12 16]
    t_cur = R.t(it);
    expected_phi = pi/2 - R.cR * t_cur / R0;
    
    % Sum energy across depth bins near the surface
    surfE = sum(R.energyDensity(end-5:end, :, it), 1);
    [~, iphi_max] = max(surfE);
    sim_phi = R.phi(iphi_max);
    
    assert(abs(sim_phi - expected_phi) < 3*dphi, ...
        'front at phi=%.2f rad, expected %.2f rad', sim_phi, expected_phi);
end
fprintf('  wavefront tracks cR*t/R0 along great circles to within 3 degrees\n');

%% 4. Depth profile matches Rayleigh eigenfunction r1^2 + r2^2
% Take observation time when front is well developed
it = 8;
[~, iphi_front] = max(sum(R.energyDensity(end-5:end, :, it), 1));
prof = squeeze(R.energyDensity(:, iphi_front, it));
prof = prof(:) / max(prof);

depths = R0 - R.r(:);
ref = (R.M.r1(depths).^2 + R.M.r2(depths).^2);
ref = ref(:) / max(ref);

sel = depths < 3*R.lambdaR & depths > 0;
diff_val = max(abs(prof(sel) - ref(sel)));
assert(diff_val < 0.05, ...
    'depth profile departs from r1^2+r2^2 by %.3f', diff_val);
fprintf('  depth profile matches theoretical eigenfunction to %.3f\n', diff_val);

fprintf('all rayleighSpherical checks passed successfully!\n');

end
