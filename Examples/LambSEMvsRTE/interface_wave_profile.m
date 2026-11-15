function e = interface_wave_profile(iface, omega, z)
%INTERFACE_WAVE_PROFILE  Time-averaged energy density of the interface wave (Rayleigh /
%   Stoneley / Scholte, first real pole) versus depth, from its pole null vector.
%
%   e = interface_wave_profile(iface, omega, z)      z [m], positive into the lower medium
%
%   Lower solid (z > 0): phi = A1 e^{-nu_a z}, psi = B1 e^{-nu_b z}; upper solid (z < 0):
%   A2, B2 with e^{+nu z}; upper fluid: displacement potential Af e^{+nu_f z} (u = grad phi,
%   p = rho w^2 phi). Free surface: e = 0 for z < 0. Energy density 1/4 rho w^2 |u|^2 +
%   1/4 Re(sigma:eps*) (fluid: + 1/4 |p|^2/(rho c^2)); arbitrary overall scale -- used as the
%   depth distribution of the RTE interface-wave particles (rte2d_lamb_line_force).
poles = lamb.findPoles(iface, omega);
p = poles(1);  k = p.k;
r = lamb.poleNullVectors(iface, k, omega);
names = iface.unknowns();
for i = 1:numel(names), x.(names{i}) = r(i); end
z = z(:).';  e = zeros(size(z));
lo = z >= 0;
e(lo) = solidPart(iface.lower, k, omega, x.A1, x.B1, -1, z(lo));
if any(~lo)
    switch iface.kind
        case 'solid-solid'
            e(~lo) = solidPart(iface.upper, k, omega, x.A2, x.B2, +1, z(~lo));
        case 'solid-fluid'
            if isfield(x, 'Af')
                f = iface.upper;  nf = f.verticalWavenumber(k, omega, 'P');
                E = x.Af*exp(nf*z(~lo));
                u2 = abs(1i*k*E).^2 + abs(nf*E).^2;
                e(~lo) = 0.25*f.rho*omega^2*u2 + 0.25*f.rho*omega^4*abs(E).^2/f.alpha^2;
            end
    end
end
e = real(e);
end

function e = solidPart(m, k, omega, a, b, s, z)
% phi = a e^{s nu_a z}, psi = b e^{s nu_b z}; u = grad phi + curl(psi y)
na = m.verticalWavenumber(k, omega, 'P');  nb = m.verticalWavenumber(k, omega, 'S');
Ea = a*exp(s*na*z);  Eb = b*exp(s*nb*z);
ik = 1i*k;  da = s*na;  db = s*nb;
ux = ik*Ea - db*Eb;           uz = da*Ea + ik*Eb;
exx = ik*ux;                  ezz = da^2*Ea + ik*db*Eb;
exz = 0.5*((ik*da*Ea - db^2*Eb) + (ik*da*Ea + ik^2*Eb));
e = 0.25*m.rho*omega^2*(abs(ux).^2 + abs(uz).^2) + 0.25*(m.lambda*abs(exx + ezz).^2 ...
    + 2*m.mu*(abs(exx).^2 + abs(ezz).^2 + 2*abs(exz).^2));
end
