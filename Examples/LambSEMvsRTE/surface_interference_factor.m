function F = surface_interference_factor(iface, mode, p, omega, z, variant, Lcut)
%SURFACE_INTERFERENCE_FACTOR  Coherent / incoherent energy density of a plane wave reflected by
%   a free surface, as a function of depth -- the elastic version of the acoustic boundary
%   "amplification factor" (Messaoudi, Cottereau & Gomez: Neumann doubles, Dirichlet cancels).
%
%   F = surface_interference_factor(iface, 'P' | 'SV', p, omega, z)
%   F = surface_interference_factor(..., variant)
%
%   variant  'exact' (default): the coherent / incoherent ratio below, all waves and mode
%            conversion included;
%            'exactProp': as 'exact' but without the evanescent reflected P (post-critical SV):
%                       near the critical angle its decay length diverges and the steady
%                       plane-wave field stores a large energy near the surface that a finite
%                       pulse / point source does not build up (5 lambda_S check vs SEM);
%            'exactCut': as 'exact', but an evanescent component is kept only if its decay
%                       length 1/nu is shorter than Lcut [m] (argument 7): far from the critical
%                       angle (grazing) it stays, close to it (slow decay) it is dropped. Lcut
%                       has no derivation; it is a parameter to scan (e.g. a fraction of the
%                       S wavelength at f0, the scale a pulse of that length can build);
%            'cos':     1 + Re(R e^{2 i k_z z})            (Messaoudi's thesis form, acoustic)
%            'sin2cos': 1 + sin^2(theta) Re(R e^{2 i k_z z}) (total acoustic energy of a plane
%                       wave, kinetic + potential)
%            'cosN', 'sin2cosN': the same with the oscillating term times 2/(1 + |R|^2), the
%                       incident + reflected normalisation of the acoustic derivation
%                       (validacaoHomogeneo/derivacao_fatores_interferencia); = the above when |R| = 1
%            R = same-mode reflection coefficient of the potentials (A1/P0 or B1/S0), complex
%            beyond the critical angle; k_z, theta of the incident wave. The two closed forms
%            have no derivation for the elastic case: they are compared with 'exact' and SEM.
%
%   iface  free-surface lamb.Interface;  p  horizontal slowness [s/m] (vector, n-by-1);
%   omega  [rad/s];  z  depth below the surface [m] (vector, 1-by-m).   F  n-by-m.
%
%   Field: the incident wave (unit potential toward the surface) plus the reflected P and SV
%   from iface.solve, P-SV potentials phi, psi (u = grad phi + curl(psi y)). F = time-averaged
%   (1/2 sigma:eps + 1/2 rho v^2) of the coherent sum, divided by the sum of the energy densities
%   of the propagating plane waves taken one by one -- what the RTE adds up (it carries no
%   phase). An evanescent reflected P (post-critical SV) has no RTE particle: it only enters the
%   coherent sum. Far from the surface F oscillates around 1 (its band average is 1).
%
%   Acoustic check (same construction, R = +-1): F = 1 + R sin^2(theta) cos(2 k_z z) for the
%   total (kinetic + potential) energy; at grazing incidence 1 + R cos(2 k_z z).
%
%   See also RTE2D_LAMB_LINE_FORCE (opts.SurfaceInterference).
%
%   References:
%     - Messaoudi, M., Cottereau, R. & Gomez, C. (2023), Boundary effects in radiative
%       transfer of acoustic waves in a randomly fluctuating half-space, Multiscale Model.
%       Simul. 21, 1299-1321. doi:10.1137/22M1537795
if nargin < 6 || isempty(variant), variant = 'exact'; end
m = iface.lower;
k = omega*p(:);  n = numel(k);  o = ones(n, 1);  zz = zeros(n, 1);
switch upper(mode)
    case 'P',  amp = struct('P0', o, 'S0', zz, 'C0', zz);
    case 'SV', amp = struct('P0', zz, 'S0', o, 'C0', zz);
end
x  = iface.solve(amp, k, omega);
na = m.verticalWavenumber(k, omega, 'P');  nb = m.verticalWavenumber(k, omega, 'S');
lam = m.lambda;  mu = m.mu;  rho = m.rho;
z = z(:).';
if ~any(strcmp(variant, {'exact', 'exactProp', 'exactCut'}))   % closed forms
    if strcmpi(mode, 'P'), R = x.A1;  nu = na;  c = m.alpha;  else, R = x.B1;  nu = nb;  c = m.beta; end
    kz = abs(imag(nu));                          % incident: nu = -i k_z
    osc = real(R(:).*exp(2i*kz(:).*z));
    if startsWith(variant, 'sin2cos'), osc = (p(:)*c).^2.*osc; end
    if endsWith(variant, 'N'), osc = 2*osc./(1 + abs(R(:)).^2); end
    F = 1 + osc;
    return
end
% four plane waves: [amplitude, nu, potential type (1 phi, 2 psi), sign of z-dependence]
W = {amp.P0, na, 1, +1;  amp.S0, nb, 2, +1;  x.A1, na, 1, -1;  x.B1, nb, 2, -1};
coh = zeros(n, numel(z), 5);                     % accumulated ux uz exx ezz exz
inc = zeros(n, 1);
for w = 1:4
    [a, nu, typ, s] = W{w, :};
    if all(a == 0), continue, end                % (an absent wave: avoid 0*Inf for e^{+nu z})
    evan = abs(real(nu)) >= 1e-12*abs(k + 1);       % evanescent component (real nu)
    if strcmp(variant, 'exactProp'), a = a.*~evan; end
    if strcmp(variant, 'exactCut'), a = a.*~(evan & 1./real(nu) > Lcut); end
    E = exp(s*nu.*z);                            % n-by-m
    g = fieldParts(a, nu, typ, s, k);            % n-by-5 coefficients of E
    coh = coh + reshape(g, n, 1, 5).*E;
    prop = abs(real(nu)) < 1e-12*abs(k + 1);     % propagating: purely imaginary nu
    inc = inc + prop.*energy(g, lam, mu, rho, omega);   % |E| = 1 for a propagating wave
end
F = energy3(coh, lam, mu, rho, omega)./inc;
end

% ------------------------------------------------------------------------------------------
function g = fieldParts(a, nu, typ, s, k)
% ux uz exx ezz exz of one plane wave per unit e^{s nu z} (and e^{ikx}); d/dz -> s nu
d = s*nu;  ik = 1i*k;
if typ == 1                                      % phi:  ux = ik phi,  uz = d phi
    ux = ik.*a;  uz = d.*a;
else                                             % psi:  ux = -d psi,  uz = ik psi
    ux = -d.*a;  uz = ik.*a;
end
g = [ux, uz, ik.*ux, d.*uz, 0.5*(d.*ux + ik.*uz)];
end

function e = energy(g, lam, mu, rho, omega)
% time-averaged energy density of a harmonic field with complex parts g (n-by-5)
e = 0.25*rho*omega^2*(abs(g(:,1)).^2 + abs(g(:,2)).^2) + 0.25*real(lam*abs(g(:,3) + g(:,4)).^2 ...
    + 2*mu*(abs(g(:,3)).^2 + abs(g(:,4)).^2 + 2*abs(g(:,5)).^2));
end

function e = energy3(c, lam, mu, rho, omega)
e = 0.25*rho*omega^2*(abs(c(:,:,1)).^2 + abs(c(:,:,2)).^2) + 0.25*(lam*abs(c(:,:,3) + c(:,:,4)).^2 ...
    + 2*mu*(abs(c(:,:,3)).^2 + abs(c(:,:,4)).^2 + 2*abs(c(:,:,5)).^2));
end
