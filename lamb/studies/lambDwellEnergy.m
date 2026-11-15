function out = lambDwellEnergy(nr)
%LAMBDWELLENERGY  Stored-energy dwell of the glass sphere in mortar:
%   Delta = phi (rho_g <|u_in|^2> / rho_h - 1) per incident mode (unit plane wave, 2 x kinetic energy), tau = Delta tau_s.
if nargin < 1, nr = 40; end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
w0 = 2*pi*500e3;  a = 4e-3;  V = 4/3*pi*a^3;  phi = 0.4003;  ts = [4.36 7.39];    % us, T-matrix S(q) mean free times
H = struct('lam', 2050*(3950^2 - 2*2250^2), 'mu', 2050*2250^2, 'rho', 2050);
G = struct('lam', 2450*(5800^2 - 2*3400^2), 'mu', 2450*3400^2, 'rho', 2450);
L = struct('lam', 2000*(1500^2 - 2*500^2), 'mu', 2000*500^2, 'rho', 2000);           % V1: slow soft sphere
dl = @(g) phi*(g.rho*getfield(TMatrix.sphereScattering(a, H, g, w0, struct('inner', nr)), 'U2in')/(H.rho*V) - 1);
out.Delta = dl(G);  out.tau = out.Delta.*ts;
fprintf('glass: Delta P %.4f S %.4f -> tau P %.3f us, S %.3f us (criterion tau_S 0.7-4 us)\n', out.Delta, out.tau);
fprintf('V3 inclusion = host: Delta %s (|.| < 1e-3)\n', mat2str(dl(H), 3));
fprintf('V1 slow soft sphere: Delta %s (> 0, large)\n', mat2str(dl(L), 3));
out.Delta80 = phi*(G.rho*getfield(TMatrix.sphereScattering(a, H, G, w0, struct('inner', 2*nr)), 'U2in')/(H.rho*V) - 1);
fprintf('V2 nr %d: Delta %s (rel %s)\n', 2*nr, mat2str(out.Delta80, 4), mat2str(out.Delta80./out.Delta - 1, 2));
end
