function W = elasticEnergyDensity(ux, uz, dux_dz, duz_dz, k, rho, vp, vs, w)
% Time-averaged energy density for a 2-D plane-strain elastic phasor.
mu = rho * vs^2;
lambda = rho * vp^2 - 2 * mu;
exx = @(z) 1i * k * ux(z);
ezz = @(z) duz_dz(z);
exz = @(z) 0.5 * (1i * k * uz(z) + dux_dz(z));
K = @(z) 0.25 * rho * w^2 * (abs(ux(z)).^2 + abs(uz(z)).^2);
U = @(z) 0.25 * lambda * abs(exx(z) + ezz(z)).^2 + ...
         0.5 * mu * (abs(exx(z)).^2 + abs(ezz(z)).^2 + 2 * abs(exz(z)).^2);
W = @(z) K(z) + U(z);
end
