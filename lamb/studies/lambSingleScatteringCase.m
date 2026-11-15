function C = lambSingleScatteringCase()
%LAMBSINGLESCATTERINGCASE  The end-to-end single-scattering case of testLambSingleScatteringDWN.
%   Free surface (Poisson solid, rho = beta = 1), incident plane P at 25 deg, scatterers with
%   dmu = 0.3 (V = 1) uniformly in depth on the axis x = y = 0, 0 < z < 3 lambda_S (ensemble mean
%   over random depths = integral over depth: Gauss–Legendre nodes C.zj, weights C.wj).
%   Narrow-band burst s(t) = sin(w0 (t - t0)) exp(-(t - t0)^2/(2 sig^2)), w0 = 1, sig = 6, t0 = 4 sig.
%   Observation: hemisphere of radius R = 80 lambda_S around the origin; body channels on the part
%   below z = 3 lambda_S (time windows P / S, SV-SH by polarisation), the interface wave on the band
%   0 < z < 3 lambda_S (window of c_IW). Receivers on a (depth x azimuth) grid; weights = area.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
lam = 2*pi;
C.sol = lamb.Medium(1, sqrt(3), 1);  C.I = lamb.Interface(C.sol);
C.het = struct('n', 4e-3, 'V', 1, 'dmu', 0.3);       % n only scales the MC rates (divided out)
C.inc = 'P1';  C.theta = 25;  C.p = sind(C.theta)/C.sol.alpha;
C.w0 = 1;  C.sig = 6;  C.t0 = 4*C.sig;
C.W = @(w) exp(1i*w*C.t0)*C.sig*sqrt(2*pi)/(2i).*(exp(-C.sig^2*(w + C.w0).^2/2) - exp(-C.sig^2*(w - C.w0).^2/2));
C.Zl = 3*lam;  [C.zj, C.wj] = lamb.quad.gaussLegendre(20, 0, C.Zl);  C.zj = C.zj.';  C.wj = C.wj.';         % scatterer depths
C.R = 80*lam;  C.zb = C.Zl;                          % shell radius; band depth
poles = lamb.findPoles(C.I, 1);  C.cIW = poles(1).c;
% receivers: band 0..zb (uniform, lambda/10) and below (Gauss–Legendre in z): area R dz dphi
nb = 30;  zbnd = ((1:nb) - 0.5)/nb*C.zb;  wbnd = (C.zb/nb)*ones(1, nb);
[zlow, wlow] = lamb.quad.gaussLegendre(32, C.zb, C.R*cosd(1));  zlow = zlow.';  wlow = wlow.';
C.zr = [zbnd, zlow];  C.wz = C.R*[wbnd, wlow];  C.band = [true(1, nb), false(1, numel(zlow))];
C.nphi = 16;  C.phi = 2*pi*(0:C.nphi - 1)/C.nphi;  C.dphi = 2*pi/C.nphi;
[Z, PH] = ndgrid(C.zr, C.phi);  RH = sqrt(C.R^2 - Z.^2);
C.rcv = struct('x', RH(:).*cos(PH(:)), 'y', RH(:).*sin(PH(:)), 'z', Z(:));
C.area = repmat(C.wz(:), C.nphi, 1)*C.dphi;  C.isBand = repmat(C.band(:), C.nphi, 1);
% windows (centre = t0 + R/c; half widths: burst 3 sig + depth spread of the scatterers)
C.win.P  = [C.R/C.sol.alpha, 3*C.sig + 2*C.Zl/C.sol.alpha] + [C.t0, 0];
C.win.S  = [C.R/C.sol.beta,  3*C.sig + 2*C.Zl/C.sol.beta]  + [C.t0, 0];
C.win.IW = [C.R/C.cIW + 5,   3*C.sig + 2*C.Zl/C.sol.beta]  + [C.t0, 0];
C.T = C.t0 + C.R/C.cIW + 120;  C.dt = 0.5;  C.kMax = 4;
C.criteria = '2 % per channel (channels > 5 %), centroid within 1 period (2 pi)';
end

