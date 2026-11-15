% lambCylK1Variants.m -- lambCylK1Obs emission / interference options (short runs)
%   far: no Rayleigh ever, energy kept;  hybrid: K1 Rayleigh share at t0, energy kept;
%   interference: body densities change only near the faces (interior bins within MC noise of none).
d = tempname;  mkdir(d);  c = onCleanup(@() rmdir(d, 's'));
o = {'N', 2e4, 'tEnd', 60, 'seed', 3};
f = @(n) fullfile(d, [n '.h5']);
lambCylK1Obs(f('k1'), o{:});
lambCylK1Obs(f('far'), o{:}, 'Emission', 'far');
lambCylK1Obs(f('hyb'), o{:}, 'Emission', 'hybrid');
lambCylK1Obs(f('hybC'), o{:}, 'Emission', 'hybrid', 'Interference', 'cos');
T = @(n) h5read(f(n), '/obs/tot');
k1 = T('k1');  fa = T('far');  hy = T('hyb');
assert(all(sum(fa(3:5, :), 'all') == 0), 'far: Rayleigh energy appeared');
assert(max(abs(sum(fa) - sum(k1(:, 1))))/sum(k1(:, 1)) < 1e-9, 'far: energy not kept');
assert(max(abs(sum(hy) - sum(k1(:, 1))))/sum(k1(:, 1)) < 1e-9, 'hybrid: energy not kept');
assert(abs(hy(3, 1)/sum(hy(:, 1)) - k1(3, 1)/sum(k1(:, 1))) < 0.02, 'hybrid: Rayleigh share differs from K1');
r = h5read(f('hyb'), '/obs/r');  z = h5read(f('hyb'), '/obs/z');
Pn = h5read(f('hyb'), '/obs/S');  Pc = h5read(f('hybC'), '/obs/S');      % same seed: same particles
lam = 2*pi;  in = r(:) < max(r) - 3*lam;  iz = z(:) > 3*lam & z(:) < max(z) - 3*lam;
dn = Pn(in, iz, :);  dc = Pc(in, iz, :);
assert(abs(sum(dc, 'all')/sum(dn, 'all') - 1) < 1e-3, 'interference changed the interior');
fprintf('lambCylK1Variants: PASS (R share K1 %.3f, hybrid %.3f)\n', k1(3, 1)/sum(k1(:, 1)), hy(3, 1)/sum(hy(:, 1)));
