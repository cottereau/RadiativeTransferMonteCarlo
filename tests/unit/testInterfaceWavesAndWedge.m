% TESTINTERFACEWAVESANDWEDGE
% Tests rayleighWedgeCoefficients, scholteModel, and stoneleyModel
%
%   References:
%     - Xu, Z., Margerin, L. & Mikesell, T.D. (2021), Monte Carlo simulations of coupled
%       body- and Rayleigh-wave multiple scattering in elastic media, Geophys. J. Int. 228,
%       1213-1236. doi:10.1093/gji/ggab370

fprintf('=======================================================\n');
fprintf('  Testing Rayleigh 90-degree Wedge Formal Formulation  \n');
fprintf('=======================================================\n');

% Test across Poisson ratios from 0.05 to 0.45
nus = [0.05, 0.17, 0.25, 0.33, 0.45];
for nu = nus
    c = rayleighWedgeCoefficients(nu);
    fprintf('nu = %.2f: TR = %.3f, RR = %.3f, DP = %.3f, DS = %.3f | Sum = %.6f\n', ...
        nu, c.TR, c.RR, c.DP, c.DS, sum(c.split));
    assert(abs(sum(c.split) - 1.0) < 1e-12, 'Energy not conserved for 90-degree wedge');
    assert(c.TR > 0 && c.RR > 0 && c.DP > 0 && c.DS > 0, 'Invalid energy fraction');
end
fprintf('>>> 90-degree wedge validation PASSED! <<<\n\n');

fprintf('=======================================================\n');
fprintf('  Testing Scholte Interface Wave (Solid-Fluid)        \n');
fprintf('=======================================================\n');

% Granite / Water interface
% Granite: vp = 5500 m/s, vs = 3200 m/s, rho = 2700 kg/m^3
% Water:   vf = 1500 m/s, rho = 1000 kg/m^3
M_sc = scholteModel(5500, 3200, 2700, 1500, 1000, 500);
fprintf('Scholte wave on Granite-Water:\n');
fprintf('  c_Scholte = %.2f m/s (strictly < min(vf, vs) = 1500.00)\n', M_sc.c_Scholte);
fprintf('  Energy in Solid = %.1f%%, Energy in Fluid = %.1f%%\n', ...
    M_sc.frac_solid * 100, M_sc.frac_fluid * 100);
assert(M_sc.c_Scholte < 1500.0, 'Scholte speed exceeds sound speed in fluid');
assert(abs(M_sc.frac_solid + M_sc.frac_fluid - 1.0) < 1e-10, 'Energy partition failed');
assert(isreal(M_sc.E_solid) && isreal(M_sc.E_fluid) && M_sc.E_solid > 0 && M_sc.E_fluid > 0, ...
    'Scholte total energies must be real and positive');
assert(abs(M_sc.frac_solid - 0.00800794901714528) < 1e-8, ...
    'Scholte energy partition no longer includes elastic/compressional energy');
fprintf('  Scholte Scattering: Sigma_tot = %.4e 1/m, MFP = %.2f m, tau = %.4e s\n', ...
    M_sc.Sigma_total, M_sc.meanFreePath, M_sc.meanFreeTime);
fprintf('  Channels: in-plane = %.2e, fluid P = %.2e, solid P = %.2e, Sv = %.2e, Sh = %.2e\n', ...
    M_sc.sig_SS, M_sc.sig_SPf, M_sc.sig_SPs, M_sc.sig_SSvs, M_sc.sig_SShs);
assert(M_sc.Sigma_total > 0 && M_sc.meanFreePath > 0 && M_sc.meanFreeTime > 0, 'Invalid Scholte Sigma');
assert(M_sc.sig_SS > 0 && M_sc.sig_SPf > 0 && M_sc.sig_SPs > 0 && M_sc.sig_SSvs > 0 && M_sc.sig_SShs > 0, ...
    'All Scholte scattering channels must be positive');

% Cross-section consistency.  With identical scatterer densities on both
% sides, the reported total is the sum of all public channels.  Changing
% V, drho, n, and frequency independently exercises the Born scalings.
fprintf('  Checking Scholte cross-section scalings and closure...\n');
sc_channels = [M_sc.sig_SS, M_sc.sig_SPf, M_sc.sig_SPs, M_sc.sig_SSvs, M_sc.sig_SShs];
assert(isreal(M_sc.Inorm) && isfinite(M_sc.Inorm) && M_sc.Inorm > 0 && ...
    all(isreal(sc_channels) & isfinite(sc_channels) & sc_channels >= 0), ...
    'Scholte normalization and channels must be real, finite, and non-negative');
assertScaled(M_sc.Sigma_total, sum(sc_channels), 1, ...
    'Scholte Sigma_total does not close over its channels for equal n');
assertScaled(M_sc.sig_SS, M_sc.sig_SS_solid + M_sc.sig_SS_fluid, 1, ...
    'Scholte in-plane channel must equal the sum of its per-medium parts');
assertScaled(M_sc.Sigma_total, M_sc.Sigma_solid + M_sc.Sigma_fluid, 1, ...
    'Scholte Sigma_total must equal the exposed per-medium rates');

het_sc_V = struct('V', 2, 'drho', 0.05, 'n', 1);
M_sc_V = scholteModel(5500, 3200, 2700, 1500, 1000, 500, het_sc_V, het_sc_V);
assertScaled([M_sc_V.sig_SS, M_sc_V.sig_SPf, M_sc_V.sig_SPs, M_sc_V.sig_SSvs, M_sc_V.sig_SShs], ...
    sc_channels, 4, 'Scholte channels must scale as V^2');
assertScaled(M_sc_V.Sigma_total, M_sc.Sigma_total, 4, ...
    'Scholte Sigma_total must scale as V^2');

het_sc_drho = struct('V', 1, 'drho', 0.10, 'n', 1);
M_sc_drho = scholteModel(5500, 3200, 2700, 1500, 1000, 500, het_sc_drho, het_sc_drho);
assertScaled([M_sc_drho.sig_SS, M_sc_drho.sig_SPf, M_sc_drho.sig_SPs, M_sc_drho.sig_SSvs, M_sc_drho.sig_SShs], ...
    sc_channels, 4, 'Scholte channels must scale as drho^2');

het_sc_n = struct('V', 1, 'drho', 0.05, 'n', 3);
M_sc_n = scholteModel(5500, 3200, 2700, 1500, 1000, 500, het_sc_n, het_sc_n);
assertScaled([M_sc_n.sig_SS, M_sc_n.sig_SPf, M_sc_n.sig_SPs, M_sc_n.sig_SSvs, M_sc_n.sig_SShs], ...
    sc_channels, 1, 'Scholte per-scatterer channels may not depend on n');
assertScaled(M_sc_n.Sigma_total, M_sc.Sigma_total, 3, ...
    'Scholte Sigma_total must scale linearly with n');

het_sc_asym_s = struct('V', 1, 'drho', 0.05, 'n', 2);
het_sc_asym_f = struct('V', 1, 'drho', 0.10, 'n', 7);
M_sc_asym = scholteModel(5500, 3200, 2700, 1500, 1000, 500, het_sc_asym_s, het_sc_asym_f);
assertScaled(M_sc_asym.Sigma_solid, M_sc.Sigma_solid, 2, ...
    'Scholte solid rate must depend only on solid heterogeneity');
assertScaled(M_sc_asym.Sigma_fluid, M_sc.Sigma_fluid, 28, ...
    'Scholte fluid rate must apply its own drho^2 and n factors');
assertScaled(M_sc_asym.Sigma_total, M_sc_asym.Sigma_solid + M_sc_asym.Sigma_fluid, 1, ...
    'Asymmetric Scholte rates do not close to Sigma_total');

het_sc_zero = struct('V', 0, 'drho', 0.05, 'n', 1);
M_sc_zero = scholteModel(5500, 3200, 2700, 1500, 1000, 500, het_sc_zero, het_sc_zero);
assert(all([M_sc_zero.sig_SS, M_sc_zero.sig_SPf, M_sc_zero.sig_SPs, ...
    M_sc_zero.sig_SSvs, M_sc_zero.sig_SShs] == 0) && M_sc_zero.Sigma_total == 0 && ...
    isinf(M_sc_zero.meanFreePath) && isinf(M_sc_zero.meanFreeTime), ...
    'Zero Scholte heterogeneity must produce zero scattering and infinite MFP');

M_sc_f2 = scholteModel(5500, 3200, 2700, 1500, 1000, 1000);
assertScaled(M_sc_f2.c_Scholte, M_sc.c_Scholte, 1, ...
    'Scholte phase speed must be frequency-independent in non-dispersive media');
assertScaled([M_sc_f2.sig_SS, M_sc_f2.sig_SPf, M_sc_f2.sig_SPs, M_sc_f2.sig_SSvs, M_sc_f2.sig_SShs], ...
    sc_channels, 16, 'Scholte channels must scale as f^4');

% The two P-radiation channels share one modal normalization, so their
% kernels (r1^2 + r2^2, Xu et al. 2021 B.6) must exhaust it exactly.  This is
% the only check that constrains the P prefactor away from the vacuum limit.
assertScaled(M_sc.Inorm_solid / M_sc.Inorm + ...
    (1000/2700) * M_sc.Inorm_fluid / M_sc.Inorm, 1, 1, ...
    'Scholte P-channel kernels must exhaust the modal normalization');

% Explicit boundary-condition residual.  The eigenfunctions normalise the
% solid and the fluid independently to uz(0) = 1, so continuity of normal
% displacement is trivial -- but vanishing shear traction and continuity of
% normal traction against the fluid pressure are not.  They hold only if the
% secular equation, the sign of p_fluid and the relative solid/fluid amplitude
% are all right, and nothing else in the suite tests them.
checkScholteBoundary(5500, 3200, 2700, 1500, 1000, 500);
checkScholteBoundary(2200, 1100, 2400, 1500, 1000, 500);
checkScholteBoundary(5500, 3200, 2700, 1500,   10, 500);
checkScholteBoundary(5500, 3200, 2700, 1500,  1e5, 500);
checkScholteBoundary(2000,  600, 1800, 1500, 1000, 500);
fprintf('  Scholte interface conditions (uz, tau_xz, tau_zz+p) satisfied\n');

% Virial identity: for any lossless eigenmode the time-averaged kinetic and
% strain energies are equal.  This is an independent check on the whole energy
% density -- eigenfunctions, analytic z-derivatives, the lambda/mu assignment
% and the acoustic term |p|^2/(4 rho vf^2) -- none of which the energy
% partition regression can falsify on its own.
checkVirialScholte(5500, 3200, 2700, 1500, 1000, 500);
checkVirialScholte(2200, 1100, 2400, 1500, 1000, 500);
checkVirialScholte(5500, 3200, 2700, 1500,  1e5, 500);
fprintf('  Scholte virial identity <K> = <U> holds\n');

% Detailed balance between the two directions. This is the check that makes
% the inverse (bulk -> Scholte) channels worth having: the ratio has to come
% out MEDIUM-INDEPENDENT, pi*v^3/(w*c*U), with the (rho_j/rho_s) weights and
% the Inorm_j kernels all cancelling. They only cancel if the forward
% channels carry the right kernel -- with the old sig_SPs bug the P ratio
% would be off by a factor Inorm_solid/Inorm, i.e. 395x for granite-water.
checkDetailedBalance(M_sc, ...
    [5500 3200 3200 1500], ...
    [M_sc.sigBar_PsS  M_sc.sigBar_SvsS M_sc.sigBar_ShsS M_sc.sigBar_PfS], ...
    [M_sc.sig_SPs     M_sc.sig_SSvs    M_sc.sig_SShs    M_sc.sig_SPf], ...
    M_sc.c_Scholte, M_sc.U_Scholte, 2*pi*500, 'Scholte');
fprintf('  Scholte bulk<->interface detailed balance holds in all 4 channels\n');

% delta-lambda and delta-mu channels. Activating them must not disturb the
% delta-rho ones, and each must satisfy the same density-of-states ratio --
% which is independent of WHICH parameter is perturbed, so it is a real
% check on the Lame kernels and not a restatement of how they were built.
hetL = struct('V',1,'drho',0.05,'n',1,'dlam',0.05,'dmu',0.05);
M_lam = scholteModel(5500, 3200, 2700, 1500, 1000, 500, hetL, hetL);
assertScaled(M_lam.sig_SS, M_sc.sig_SS, 1, ...
    'switching on dlam/dmu changed the density channels');
checkLameBalance(M_lam.lameSolid, [5500 5500 3200 3200], ...
    M_lam.c_Scholte, M_lam.U_Scholte, 2*pi*500, 'Scholte solid');
checkLameBalance(M_lam.lameFluid, 1500, ...
    M_lam.c_Scholte, M_lam.U_Scholte, 2*pi*500, 'Scholte fluid');
% and with dlam = dmu = 0 (the default) they contribute nothing
assertScaled(M_sc.lameSolid.sig_lam_P + M_sc.lameSolid.sig_mu_P, 0, 1, ...
    'Lame channels must vanish when dlam = dmu = 0');
fprintf('  Scholte Lame channels: detailed balance holds, zero by default\n');

% Near-vacuum limit (rho_f = 0): matches Rayleigh wave!
M_vac = scholteModel(5500, 3200, 2700, 1500, 0, 500);
c_Rayleigh_approx = 3200 * (0.862 + 1.14 * ((5500^2 - 2*3200^2)/(2*(5500^2 - 3200^2)))) / ...
                    (1 + ((5500^2 - 2*3200^2)/(2*(5500^2 - 3200^2))));
fprintf('Near-vacuum limit check:\n');
fprintf('  c_Scholte (rho_f = 0) = %.2f m/s vs Rayleigh = %.2f m/s\n', ...
    M_vac.c_Scholte, c_Rayleigh_approx);
fprintf('  Rayleigh limit Sigma_tot = %.4e 1/m (fluid radiation = %.1e)\n', ...
    M_vac.Sigma_total, M_vac.sig_SPf);
assert(M_vac.sig_SPf == 0, 'Fluid radiation must be zero in vacuum limit');
assert(M_vac.Sigma_total > 0, 'Rayleigh limit Sigma must be positive');

% In the exact vacuum limit, Scholte becomes Rayleigh.  The four solid-side
% scattering channels must therefore match the independently implemented
% RayleighModel formulas channel by channel.
M_rayleigh = RayleighModel(5500, 3200, 500, 1.0, 0.05, 1.0, 100);
assert(abs(M_vac.sig_SS   / M_rayleigh.sigRR    - 1.0) < 1e-6, ...
    'Vacuum limit: Scholte-to-Scholte differs from Rayleigh-to-Rayleigh');
assert(abs(M_vac.sig_SPs  / M_rayleigh.sigRB(1) - 1.0) < 1e-6, ...
    'Vacuum limit: Scholte-to-P differs from Rayleigh-to-P');
assert(abs(M_vac.sig_SSvs / M_rayleigh.sigRB(2) - 1.0) < 1e-6, ...
    'Vacuum limit: Scholte-to-Sv differs from Rayleigh-to-Sv');
assert(abs(M_vac.sig_SShs / M_rayleigh.sigRB(3) - 1.0) < 1e-6, ...
    'Vacuum limit: Scholte-to-Sh differs from Rayleigh-to-Sh');

% Root-search regressions.  A light, non-zero fluid has a root extremely
% close to vf; a heavily loaded interface can have a speed below the former
% 5%% lower cut-off.  Neither case may produce a complex fluid decay rate.
M_light = scholteModel(5500, 3200, 2700, 1500, 10, 500);
assert(isreal(M_light.c_Scholte) && M_light.c_Scholte > 0 && M_light.c_Scholte < 1500, ...
    'Light-fluid Scholte root is not bound below vf');
assert(isreal(M_light.b_f) && M_light.b_f > 0, ...
    'Light-fluid Scholte root must decay in the fluid');

M_heavy = scholteModel(5500, 3200, 2700, 1500, 1e7, 500);
assert(M_heavy.c_Scholte < 0.05 * 1500 && isreal(M_heavy.b_f) && M_heavy.b_f > 0, ...
    'Slow Scholte root below the former lower search bound was missed');

M_precision = scholteModel(5500, 3200, 2700, 1500, 1e-5, 500);
assert(isreal(M_precision.b_f) && M_precision.b_f > 0 && ...
    M_precision.deltaFluid > 0 && M_precision.cDeficit > 0, ...
    'Near-vf Scholte root must retain a positive fluid decay and velocity deficit');
assert(M_precision.c_Scholte <= 1500, ...
    'Rounded near-vf Scholte speed may not exceed the fluid sound speed');
fprintf('>>> Scholte model validation PASSED! <<<\n\n');

fprintf('=======================================================\n');
fprintf('  Testing Stoneley Interface Wave (Solid-Solid)        \n');
fprintf('=======================================================\n');

% Pair 1: Aluminium / Tungsten pair (classic pair that admits a bound Stoneley wave)
% Al: vp = 6420 m/s, vs = 3040 m/s, rho = 2700 kg/m^3
% W:  vp = 5220 m/s, vs = 2890 m/s, rho = 19300 kg/m^3
M_st1 = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500);
fprintf('Classic solid pair (Al-W, vs1=3040, vs2=2890):\n');
fprintf('  Stoneley wave EXISTS = %d\n', M_st1.exists);
assert(M_st1.exists, 'Stoneley mode should exist for Al-W pair');
assert(M_st1.boundaryResidual < 1e-8, ...
    'Stoneley boundary-condition residual is too large');
assert(M_st1.searchLowerBound == 1e-4 * min(3040, 2890) && ...
    M_st1.searchUpperBound < min(3040, 2890), ...
    'Stoneley result must disclose the dynamic search interval');
fprintf('  c_Stoneley = %.2f m/s (limit < min(vs1, vs2) = %.2f)\n', ...
    M_st1.c_Stoneley, min(3040, 2890));
fprintf('  Energy in Al = %.1f%%, Energy in W = %.1f%%\n', ...
    M_st1.frac1 * 100, M_st1.frac2 * 100);
assert(M_st1.c_Stoneley < min(3040, 2890), 'Stoneley speed exceeds shear speed');
assert(abs(M_st1.frac1 + M_st1.frac2 - 1.0) < 1e-10, 'Energy partition failed');
assert(isreal(M_st1.E1) && isreal(M_st1.E2) && M_st1.E1 > 0 && M_st1.E2 > 0, ...
    'Stoneley total energies must be real and positive');
assert(abs(M_st1.frac1 - 0.0706732048133749) < 1e-6, ...
    'Stoneley energy partition no longer includes strain energy');
fprintf('  Stoneley Scattering: Sigma_tot = %.4e 1/m, MFP = %.2f m, tau = %.4e s\n', ...
    M_st1.Sigma_total, M_st1.meanFreePath, M_st1.meanFreeTime);
fprintf('  Channels: in-plane = %.2e, Al (P=%.1e, Sv=%.1e, Sh=%.1e), W (P=%.1e, Sv=%.1e, Sh=%.1e)\n', ...
    M_st1.sig_StSt, M_st1.sig_StP1, M_st1.sig_StSv1, M_st1.sig_StSh1, ...
    M_st1.sig_StP2, M_st1.sig_StSv2, M_st1.sig_StSh2);
assert(M_st1.Sigma_total > 0 && M_st1.meanFreePath > 0 && M_st1.meanFreeTime > 0, 'Invalid Stoneley Sigma');
assert(M_st1.sig_StSt > 0 && M_st1.sig_StP1 > 0 && M_st1.sig_StP2 > 0, 'All Stoneley channels must be positive');

fprintf('  Checking Stoneley cross-section scalings and closure...\n');
st_channels = [M_st1.sig_StSt, M_st1.sig_StP1, M_st1.sig_StSv1, M_st1.sig_StSh1, ...
    M_st1.sig_StP2, M_st1.sig_StSv2, M_st1.sig_StSh2];
assert(isreal(M_st1.Inorm) && isfinite(M_st1.Inorm) && M_st1.Inorm > 0 && ...
    all(isreal(st_channels) & isfinite(st_channels) & st_channels >= 0), ...
    'Stoneley normalization and channels must be real, finite, and non-negative');
assertScaled(M_st1.Sigma_total, sum(st_channels), 1, ...
    'Stoneley Sigma_total does not close over its channels for equal n');
assertScaled(M_st1.sig_StSt, M_st1.sig_StSt_1 + M_st1.sig_StSt_2, 1, ...
    'Stoneley in-plane channel must equal the sum of its per-medium parts');
assertScaled(M_st1.Sigma_total, M_st1.Sigma_1 + M_st1.Sigma_2, 1, ...
    'Stoneley Sigma_total must equal the exposed per-medium rates');

checkDetailedBalance(M_st1, ...
    [6420 3040 3040 5220 2890 2890], ...
    [M_st1.sigBar_P1St M_st1.sigBar_Sv1St M_st1.sigBar_Sh1St ...
     M_st1.sigBar_P2St M_st1.sigBar_Sv2St M_st1.sigBar_Sh2St], ...
    [M_st1.sig_StP1    M_st1.sig_StSv1    M_st1.sig_StSh1 ...
     M_st1.sig_StP2    M_st1.sig_StSv2    M_st1.sig_StSh2], ...
    M_st1.c_Stoneley, M_st1.U_Stoneley, 2*pi*500, 'Stoneley');
fprintf('  Stoneley bulk<->interface detailed balance holds in all 6 channels\n');

M_stL = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500, hetL, hetL);
assertScaled(M_stL.sig_StSt, M_st1.sig_StSt, 1, ...
    'switching on dlam/dmu changed the Stoneley density channels');
checkLameBalance(M_stL.lame1, [6420 6420 3040 3040], ...
    M_stL.c_Stoneley, M_stL.U_Stoneley, 2*pi*500, 'Stoneley medium 1');
checkLameBalance(M_stL.lame2, [5220 5220 2890 2890], ...
    M_stL.c_Stoneley, M_stL.U_Stoneley, 2*pi*500, 'Stoneley medium 2');
fprintf('  Stoneley Lame channels: detailed balance holds in both media\n');

assertScaled(M_st1.Inorm_1 / M_st1.Inorm + ...
    (19300/2700) * M_st1.Inorm_2 / M_st1.Inorm, 1, 1, ...
    'Stoneley P-channel kernels must exhaust the modal normalization');

het_st_V = struct('V', 2, 'drho', 0.05, 'n', 1);
M_st_V = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500, het_st_V, het_st_V);
assertScaled([M_st_V.sig_StSt, M_st_V.sig_StP1, M_st_V.sig_StSv1, M_st_V.sig_StSh1, ...
    M_st_V.sig_StP2, M_st_V.sig_StSv2, M_st_V.sig_StSh2], st_channels, 4, ...
    'Stoneley channels must scale as V^2');
assertScaled(M_st_V.Sigma_total, M_st1.Sigma_total, 4, ...
    'Stoneley Sigma_total must scale as V^2');

het_st_drho = struct('V', 1, 'drho', 0.10, 'n', 1);
M_st_drho = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500, het_st_drho, het_st_drho);
assertScaled([M_st_drho.sig_StSt, M_st_drho.sig_StP1, M_st_drho.sig_StSv1, M_st_drho.sig_StSh1, ...
    M_st_drho.sig_StP2, M_st_drho.sig_StSv2, M_st_drho.sig_StSh2], st_channels, 4, ...
    'Stoneley channels must scale as drho^2');

het_st_n = struct('V', 1, 'drho', 0.05, 'n', 3);
M_st_n = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500, het_st_n, het_st_n);
assertScaled([M_st_n.sig_StSt, M_st_n.sig_StP1, M_st_n.sig_StSv1, M_st_n.sig_StSh1, ...
    M_st_n.sig_StP2, M_st_n.sig_StSv2, M_st_n.sig_StSh2], st_channels, 1, ...
    'Stoneley per-scatterer channels may not depend on n');
assertScaled(M_st_n.Sigma_total, M_st1.Sigma_total, 3, ...
    'Stoneley Sigma_total must scale linearly with n');

het_st_asym_1 = struct('V', 1, 'drho', 0.05, 'n', 2);
het_st_asym_2 = struct('V', 1, 'drho', 0.10, 'n', 7);
M_st_asym = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500, ...
    het_st_asym_1, het_st_asym_2);
assertScaled(M_st_asym.Sigma_1, M_st1.Sigma_1, 2, ...
    'Stoneley medium-1 rate must depend only on heterogeneity 1');
assertScaled(M_st_asym.Sigma_2, M_st1.Sigma_2, 28, ...
    'Stoneley medium-2 rate must apply its own drho^2 and n factors');
assertScaled(M_st_asym.Sigma_total, M_st_asym.Sigma_1 + M_st_asym.Sigma_2, 1, ...
    'Asymmetric Stoneley rates do not close to Sigma_total');

het_st_zero = struct('V', 0, 'drho', 0.05, 'n', 1);
M_st_zero = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500, het_st_zero, het_st_zero);
assert(all([M_st_zero.sig_StSt, M_st_zero.sig_StP1, M_st_zero.sig_StSv1, M_st_zero.sig_StSh1, ...
    M_st_zero.sig_StP2, M_st_zero.sig_StSv2, M_st_zero.sig_StSh2] == 0) && ...
    M_st_zero.Sigma_total == 0 && isinf(M_st_zero.meanFreePath) && isinf(M_st_zero.meanFreeTime), ...
    'Zero Stoneley heterogeneity must produce zero scattering and infinite MFP');

M_st_f2 = stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 1000);
assertScaled(M_st_f2.c_Stoneley, M_st1.c_Stoneley, 1, ...
    'Stoneley phase speed must be frequency-independent in non-dispersive media');
assertScaled([M_st_f2.sig_StSt, M_st_f2.sig_StP1, M_st_f2.sig_StSv1, M_st_f2.sig_StSh1, ...
    M_st_f2.sig_StP2, M_st_f2.sig_StSv2, M_st_f2.sig_StSh2], st_channels, 16, ...
    'Stoneley channels must scale as f^4');

% Pair 2: High-contrast pair (known NOT to admit bound Stoneley wave)
% Solid 1: vp = 2000, vs = 1000, rho = 1800
% Solid 2: vp = 6000, vs = 3500, rho = 3000
M_st2 = stoneleyModel(2000, 1000, 1800, 6000, 3500, 3000, 500);
fprintf('High-contrast solid pair (vs1=1000, vs2=3500):\n');
fprintf('  Stoneley wave exists = %d (Expected: 0 / No bound mode)\n', M_st2.exists);
assert(~M_st2.exists, 'Stoneley wave should not exist for high contrast pair');
assert(M_st2.boundaryResidual > 1e-8, ...
    'Non-existent Stoneley mode must not satisfy the boundary residual tolerance');
assert(M_st2.searchLowerBound == 1e-4 * min(1000, 3500) && ...
    M_st2.searchUpperBound < min(1000, 3500), ...
    'No-mode result must disclose the search interval');
assert(isnan(M_st2.Sigma_total) && isnan(M_st2.meanFreePath), 'Sigma should be NaN when mode does not exist');
expected_fields = {'k_Stoneley', 'lambda_St', 'searchLowerBound', 'searchUpperBound', ...
    'bp1', 'bs1', 'bp2', 'bs2', ...
    'u_x1', 'u_z1', 'u_x2', 'u_z2', 'W1', 'W2', 'E1', 'E2', ...
    'Inorm', 'Inorm_1', 'Inorm_2', ...
    'sig_StSt', 'sig_StSt_1', 'sig_StSt_2', 'sig_StP1', 'sig_StSv1', 'sig_StSh1', ...
    'sig_StP2', 'sig_StSv2', 'sig_StSh2', 'Sigma_1', 'Sigma_2', 'eff_sigma'};
assert(all(isfield(M_st2, expected_fields)), ...
    'Non-existent Stoneley result must retain the documented struct schema');
assert(isempty(M_st2.u_x1) && isempty(M_st2.W1) && isnan(M_st2.sig_StSt), ...
    'Non-existent Stoneley fields must use documented empty/NaN sentinels');
% Two identical solids have no interface, so no Stoneley mode.  The boundary
% matrix nevertheless becomes singular as c -> min(vs1,vs2): the relative
% singular value decays like sqrt(c_limit-c) whether or not a mode exists, and
% under the old residual threshold this pair sat at 1.4e-8 against a 1e-8
% cut-off.  The determinant sign test settles it exactly.
% Weakly bound mode near the existence threshold: the shear decay rate is
% 2.8e-7 of the wavenumber, so a fixed 30/min(b) integration window would span
% ~1e8 m.  The kernel closure is the sensitive part -- it only sums to 1 if
% both semi-infinite tails are captured.
M_weak = stoneleyModel(6420, 3040, 2700, 6420, 3040, 2700 * 1.001, 500);
assert(M_weak.exists, 'Near-threshold Stoneley mode must still be resolved');
assert(M_weak.bs1 / M_weak.k_Stoneley < 1e-6, ...
    'This regression is only meaningful while the mode is weakly bound');
assert(isfinite(M_weak.Sigma_total) && M_weak.Sigma_total > 0, ...
    'Near-threshold Stoneley cross-sections must stay finite and positive');
assert(abs(M_weak.frac1 + M_weak.frac2 - 1.0) < 1e-10, ...
    'Near-threshold energy partition failed');
assertScaled(M_weak.Inorm_1 / M_weak.Inorm + ...
    (2700 * 1.001 / 2700) * M_weak.Inorm_2 / M_weak.Inorm, 1, 1, ...
    'Near-threshold depth integrals must capture both semi-infinite tails');
fprintf('Weakly bound pair: bs1/k = %.2e, Sigma_tot = %.4e 1/m\n', ...
    M_weak.bs1 / M_weak.k_Stoneley, M_weak.Sigma_total);

M_same = stoneleyModel(6420, 3040, 2700, 6420, 3040, 2700, 500);
assert(~M_same.exists, 'Identical solids must not report a Stoneley mode');
assert(M_same.boundaryResidual < 1e-7, ...
    'Identical solids are expected to be near-singular: that is why the residual cannot decide existence');
fprintf('Identical solids: exists = %d (boundary residual %.2e, decided by determinant sign)\n', ...
    M_same.exists, M_same.boundaryResidual);
fprintf('>>> Stoneley model validation PASSED! <<<\n\n');

fprintf('=======================================================\n');
fprintf('  Testing Interface-Wave Input Validation              \n');
fprintf('=======================================================\n');
try
    scholteModel(5500, 3200, 2700, 1500, -1, 500);
    error('Expected invalid-density error was not raised');
catch ME
    assert(strcmp(ME.identifier, 'scholteModel:InvalidInput'), ...
        'Negative fluid density must be rejected');
end
try
    stoneleyModel(2500, 3000, 2700, 5220, 2890, 19300, 500);
    error('Expected invalid-velocity error was not raised');
catch ME
    assert(strcmp(ME.identifier, 'stoneleyModel:InvalidInput'), ...
        'A solid with vp <= vs must be rejected');
end
try
    stoneleyModel(6420, 3040, 2700, 5220, 2890, 19300, 500, ...
        struct('V', 1, 'drho', 0.05, 'n', -1));
    error('Expected invalid-heterogeneity error was not raised');
catch ME
    assert(strcmp(ME.identifier, 'stoneleyModel:InvalidInput'), ...
        'Negative scatterer density must be rejected');
end
fprintf('>>> Interface-wave input validation PASSED! <<<\n\n');

disp('>>> ALL INTERFACE WAVE AND 90-DEG WEDGE CHECKS PASSED 100%! <<<');

function checkLameBalance(C, v, c, U, w, name)
    % Same density-of-states ratio as the density channels. A fluid has
    % mu = 0, so only the lambda channel is present there.
    fwd = [C.sig_lam_P, C.sig_mu_P, C.sig_mu_Sv, C.sig_mu_Sh];
    bar = [C.c_lam_P*C.IK_lam, C.c_mu_P*C.IK_mu_P, ...
           C.c_mu_Sv*C.IK_mu_Sv, C.c_mu_Sh*C.IK_mu_Sh];
    nCh = numel(v);
    for i = 1:nCh
        if fwd(i) == 0, continue; end
        lhs = v(i)*bar(i) / (c*fwd(i));
        rhs = pi*v(i)^3 / (w*c*U);
        assert(abs(lhs/rhs - 1) < 1e-9, ...
            '%s Lame channel %d: %.6e vs %.6e (ratio %.9f)', ...
            name, i, lhs, rhs, lhs/rhs);
    end
end

function checkDetailedBalance(~, v, sigBar, sigFwd, c, U, w, name)
    % v(i)*sigBar_i / (c*sigFwd_i) must equal pi*v(i)^3/(w*c*U), the ratio of
    % the 3D bulk to 2D guided density of states. It is independent of the
    % medium, of the density weighting and of the eigenfunction integrals --
    % they all cancel -- which is exactly why it tests the forward channels
    % rather than merely restating how the inverse ones were built.
    for i = 1:numel(v)
        lhs = v(i)*sigBar(i) / (c*sigFwd(i));
        rhs = pi*v(i)^3 / (w*c*U);
        assert(abs(lhs/rhs - 1) < 1e-9, ...
            '%s detailed balance fails in channel %d: %.6e vs %.6e (ratio %.6f)', ...
            name, i, lhs, rhs, lhs/rhs);
    end
end

function checkScholteBoundary(vp, vs, rho, vf, rho_f, freq)
    M = scholteModel(vp, vs, rho, vf, rho_f, freq);
    w = 2*pi*freq;  k = M.k_Scholte;
    mu = rho*vs^2;  lambda = rho*vp^2 - 2*mu;
    ux = M.u_x_solid;  uz = M.u_z_solid;
    h  = 1e-4/k;                              % 4th-order stencil on analytic exponentials
    dd = @(g) (-g(2*h) + 8*g(h) - 8*g(-h) + g(-2*h))/(12*h);
    dux = dd(ux);  duz = dd(uz);
    tau_xz = mu*(dux + 1i*k*uz(0));
    tau_zz = lambda*(1i*k*ux(0) + duz) + 2*mu*duz;
    p0 = -rho_f*w^2/M.b_f;                    % fluid pressure at the interface
    assert(abs(uz(0) - 1) < 1e-12, 'Scholte normal displacement is not continuous');
    assert(abs(tau_xz)/abs(mu*k) < 1e-8, ...
        'Scholte shear traction does not vanish (residual %.2e)', abs(tau_xz)/abs(mu*k));
    assert(abs(tau_zz + p0)/max(abs(tau_zz), abs(p0)) < 1e-8, ...
        'Scholte normal traction does not match the fluid pressure (residual %.2e)', ...
        abs(tau_zz + p0)/max(abs(tau_zz), abs(p0)));
end

function checkVirialScholte(vp, vs, rho, vf, rho_f, freq)
    M = scholteModel(vp, vs, rho, vf, rho_f, freq);
    w = 2*pi*freq;  k = M.k_Scholte;  b_f = M.b_f;
    mu = rho*vs^2;  lambda = rho*vp^2 - 2*mu;
    ux = M.u_x_solid;  uz = M.u_z_solid;
    h  = 1e-4/k;
    dux = @(z) (-ux(z+2*h) + 8*ux(z+h) - 8*ux(z-h) + ux(z-2*h))/(12*h);
    duz = @(z) (-uz(z+2*h) + 8*uz(z+h) - 8*uz(z-h) + uz(z-2*h))/(12*h);
    Ks = integral(@(z) 0.25*rho*w^2*(abs(ux(z)).^2 + abs(uz(z)).^2), -Inf, 0, ...
        'RelTol', 1e-10, 'AbsTol', 0);
    Us = integral(@(z) strainEnergy(z, lambda, mu, k, ux, uz, dux, duz), -Inf, 0, ...
        'RelTol', 1e-9, 'AbsTol', 0);
    Kf = rho_f*w^2*(1 + (k/b_f)^2)/(8*b_f);
    Uf = rho_f*w^4/(8*vf^2*b_f^3);
    assert(abs((Us + Uf)/(Ks + Kf) - 1) < 1e-8, ...
        'Scholte virial identity fails: (U-K)/K = %.2e', (Us + Uf)/(Ks + Kf) - 1);
    assert(abs((Ks + Kf + Us + Uf)/(M.E_solid + M.E_fluid) - 1) < 1e-8, ...
        'Scholte total energy disagrees with the recomputed K + U');
end

function U = strainEnergy(z, lambda, mu, k, ux, uz, dux, duz)
    exx = 1i*k*ux(z);  ezz = duz(z);  exz = 0.5*(1i*k*uz(z) + dux(z));
    U = 0.25*lambda*abs(exx + ezz).^2 + ...
        0.5*mu*(abs(exx).^2 + abs(ezz).^2 + 2*abs(exz).^2);
end

function assertScaled(actual, reference, factor, diagnostic)
    % Relative comparison that remains well-defined for zero-valued channels.
    scale = max(1, max(abs(factor * reference(:))));
    assert(max(abs(actual(:) - factor * reference(:))) <= 1e-7 * scale, diagnostic);
end
