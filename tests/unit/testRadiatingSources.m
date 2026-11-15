function testRadiatingSources()
%TESTRADIATINGSOURCES  Point-force and moment-tensor sources in initializeParticle.
%   Checks, with N = 2e5 particles and 4-sigma Monte Carlo tolerances:
%     - P fraction of the particles = fP of the source;
%     - <cos^2 theta> (theta from z) of P and S directions against the exact
%       pattern-weighted averages:
%         vertical force:      P 3/5, S 1/5
%         explosion M = I:     P 1/3, no S
%         double couple M = xy + yx:  P 1/7, S 5/21
%           (R_P = 4x^2y^2, R_S = x^2+y^2-4x^2y^2; sphere moments <x^2> = 1/3,
%            <x^2y^2> = 1/15, <x^2y^2z^2> = 1/105: S = (2/15-4/105)/(2/3-4/15) = 5/21)
%     - S polarization normal to the direction and along the far-field S amplitude;
%     - radiativeTransfer runs end to end with both source builders;
%     - energy ratios of a point force and a double couple, multi-source particle counts and
%       radiation-pattern reweighting (energyRatiosMultiSourceReweighting).
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(1);
N = 2e5;  vp = sqrt(3);  vs = 1;

src = sourcePointForce([0 0 1], vp, vs);
check('vertical force', src, N, 3/5, 1/5, @(g) repmat([0 0 1], size(g,1), 1));

src = sourceMomentTensor(eye(3), vp, vs);
check('explosion', src, N, 1/3, NaN, @(g) g);

Mdc = [0 1 0; 1 0 0; 0 0 0];
src = sourceMomentTensor(Mdc, vp, vs);
check('double couple', src, N, 1/7, 5/21, @(g) g*Mdc);

% end to end, from the repository root: parfor workers resolve classes through the
% saved path and the current folder, and another MaterialClass may come first there
back = cd(fullfile(here, '..', '..'));  restore = onCleanup(@() cd(back));
g = struct('dimension', 3);
m = MaterialClass.preset(3);  m.Q = [Inf Inf];  c = 1/(4*pi);
m.sigma = {@(t) c*ones(size(t)), @(t) c*ones(size(t)); @(t) c*ones(size(t)), @(t) c*ones(size(t))};
o = struct('x', 0:1:10, 'y', [-pi pi], 'z', [-pi/2 pi/2], 'directions', [0 pi], 'time', 0:0.5:1);
for s = {sourcePointForce([1 0 0], m.vp, m.vs, 1, struct('numberParticles', 4000)), ...
         sourceMomentTensor(Mdc, m.vp, m.vs, 1, struct('numberParticles', 4000))}
    obs = radiativeTransfer(g, s{1}, m, o);
    assert(all(isfinite(obs.energyDensity(:))), 'radiativeTransfer output not finite');
end
energyRatiosMultiSourceReweighting();
fprintf('testRadiatingSources: PASS\n');
end

function check(name, src, N, c2P, c2S, a)
P = initializeParticle(N, 3, false, src);
nP = nnz(P.p);  sd = sqrt(N*src.fP*(1 - src.fP));
assert(abs(nP - N*src.fP) <= 4*max(sd, 1), '%s: P count %d vs %.1f', name, nP, N*src.fP);
c2 = P.dir(:,3).^2;
mP = mean(c2(P.p));
assert(abs(mP - c2P) <= 4*std(c2(P.p))/sqrt(nP), '%s: <cos^2>_P = %.4f, expected %.4f', name, mP, c2P);
if isnan(c2S)
    assert(nnz(~P.p) == 0, '%s: S particles where fS = 0', name);
else
    mS = mean(c2(~P.p));
    assert(abs(mS - c2S) <= 4*std(c2(~P.p))/sqrt(nnz(~P.p)), '%s: <cos^2>_S = %.4f, expected %.4f', name, mS, c2S);
    gS = P.dir(~P.p,:);  ag = a(gS);  aS = ag - sum(gS.*ag, 2).*gS;
    assert(max(abs(sum(P.perp(~P.p,:).*gS, 2))) < 1e-10, '%s: S perp not normal to dir', name);
    assert(min(sum(P.perp(~P.p,:).*aS, 2)./vecnorm(aS, 2, 2)) > 1 - 1e-10, '%s: S perp not along A_S', name);
end
assert(max(abs(vecnorm(P.dir, 2, 2) - 1)) < 1e-12 && max(abs(sum(P.dir.*P.perp, 2))) < 1e-10, ...
    '%s: dir/perp not orthonormal', name);
fprintf('  %-14s fP %.4f (drawn %.4f)  <cos^2>_P %.4f (%.4f)', name, src.fP, nP/N, mP, c2P);
if ~isnan(c2S), fprintf('  <cos^2>_S %.4f (%.4f)', mean(c2(~P.p)), c2S); end
fprintf('\n');
end

function energyRatiosMultiSourceReweighting()
vp = 4000; vs = 2000; rho = 2500;

% 1. Test Point Force Source
% Single force along z-axis: F = [0 0 1]
srcF = sourcePointForce([0 0 1], vp, vs, rho);
expected_ratio = 2 * (vp / vs)^3; % 2 * 2^3 = 16
assert(abs(srcF.ratio_SP - expected_ratio) < 1e-12, 'Point force ratio mismatch');
fprintf('  Point force ES/EP ratio: %.2f (expected %.2f)\n', srcF.ratio_SP, expected_ratio);

% Sample particles and verify distribution
P_F = srcF.sampleParticles(50000);
assert(P_F.N == 50000);
sim_ratio = sum(~P_F.p) / sum(P_F.p);
assert(abs(sim_ratio - expected_ratio) / expected_ratio < 0.05, ...
    'Sampled S/P energy ratio %.2f differs from theory %.2f', sim_ratio, expected_ratio);
fprintf('  Sampled point force S/P ratio: %.2f (within 5% of %.2f)\n', sim_ratio, expected_ratio);

% 2. Test Moment Tensor Source
% Explosive source (isotropic P only): M = eye(3)
srcExpl = sourceMomentTensor(eye(3), vp, vs, rho);
assert(srcExpl.fP == 1 && srcExpl.fS == 0, 'Explosive source should have 100% P wave');
P_expl = srcExpl.sampleParticles(10000);
assert(all(P_expl.p), 'Explosive source produced S particles');
fprintf('  Explosive moment tensor: 100% P waves confirmed\n');

% Pure strike-slip double-couple: strike=0, dip=90, rake=0
% M_xy = M_yx = M0
srcDC = sourceMomentTensor([0 90 0 1e16], vp, vs, rho);
expected_DC_ratio = 1.5 * (vp / vs)^5; % 1.5 * 2^5 = 48
sim_DC_ratio = srcDC.fS / srcDC.fP;
assert(abs(sim_DC_ratio - expected_DC_ratio) / expected_DC_ratio < 0.05, ...
    'Double couple ES/EP ratio %.2f differs from theory %.2f', sim_DC_ratio, expected_DC_ratio);
fprintf('  Double-couple ES/EP ratio: %.2f (theory 1.5*(vp/vs)^5 = %.2f)\n', sim_DC_ratio, expected_DC_ratio);

% 3. Test Multi-Source Initialization with exact count
s1 = struct('fraction', 0.25, 'type', 'point', 'position', [-1 0 0], 'lambda', 1e-3);
s2 = struct('fraction', 0.40, 'type', 'point', 'position', [ 0 0 0], 'lambda', 1e-3);
s3 = struct('fraction', 0.35, 'type', 'point', 'position', [ 1 0 0], 'lambda', 1e-3);

Ntotal = 33333;
P_multi = initializeParticlesMultiSource({s1, s2, s3}, Ntotal, 3, false);
assert(P_multi.N == Ntotal);
assert(size(P_multi.x, 1) == Ntotal);
assert(sum(P_multi.sourceIdx == 1) == round(0.25 * Ntotal));
assert(sum(P_multi.sourceIdx == 2) == round(0.40 * Ntotal));
assert(sum(P_multi.sourceIdx == 3) == Ntotal - sum(P_multi.sourceIdx <= 2));
fprintf('  Multi-source: exact conservation of %d particles across 3 sources\n', Ntotal);

% 4. Test Radiation Pattern Reweighting (quantitative)
% Isotropic P launch; move each particle one unit along its direction so
% its elevation equals its launch elevation. Reweight to cos^2(theta):
% the fraction with sin(elevation) in [0.5,1] is (1-1/8)/2 = 0.4375.
N = 20000;
P0 = initializeParticle(N, 3, false, struct('type','point','position',[0 0 0],'lambda',0));
P1 = P0; P1.x = P0.dir;
geometry = struct('dimension', 3, 'frame', 'spherical');
observation = struct('x',[0.5 1.5],'y',[-pi pi],'z',[-pi/2 -pi/6 pi/6 pi/2], ...
    'directions',[0 pi],'time',[0 1]);
radPattern = @(dir0, isP) dir0(:,3).^2;
obsW = reweightRadiationPattern(geometry, false, observation, {P0, P1}, radPattern);
upper = obsW.energyDensity(1,3,2,1)*obsW.cellMeasure(1,3);
assert(abs(sum(obsW.energy(2,:))-1) < 1e-12, 'Reweighted energy must sum to one');
assert(abs(upper-0.4375) < 0.02, 'Reweighted upper-cap energy %.4f differs from 0.4375', upper);
fprintf('  Reweighting: upper-cap energy %.4f (exact 0.4375)\n', upper);
end
