%TESTLAMBEMISSIONWAVEFORM  The densities sampled by K1 vs full waveform.
%
%   K1 (initializeParticlesLamb) samples body directions from the far-field angular density
%       dW_c/dOmega = (k_m^2 cos(theta)/4 pi^2) E_m(k) |D_c(k, phi)|^2,  k = k_m sin(theta)
%   and interface-wave azimuths from dW_j/dphi = |h_j(phi).' s|^2 (lamb.rte tables). This script
%   measures both on DWN synthetics (lamb.wavefield.synthetics), independently:
%     body : E(Omega) = R^2 rho c int |v_c|^2 dt in the P or S window at distance R, with the
%            S displacement split into SV (e_SV) and SH (t) at the receiver azimuth. The
%            integral is spectral, (1/pi) int omega^2 |U_c|^2 domega: a finite-difference
%            velocity loses (omega dt)^2/6 in amplitude, i.e. ~7 % of the energy here;
%     IW   : E(phi) = r (2/pi) int g(omega) |U_z(omega)|^2 domega from the Rayleigh window of
%            u_z(t) on the surface, g = W2D/|u_z(0)|^2 of the mode (per unit wavefront width).
%   Prediction for a transient (Parseval): E = (2/pi) int_0^inf |S(omega)|^2 W(omega) domega.
%   The comparison is ABSOLUTE (no fitted constant). Tolerance: 2 % relative + 1 % of the
%   energy in that direction (near-field terms ~1/(kR), R ~ 40 lambda_S; windows).
%   The directions avoid the S critical angle asin(beta/alpha) = 35.26 deg: stationary phase
%   needs k R (theta - theta_c)^2 >> 1, i.e. |theta - theta_c| >> 3.6 deg here, because the
%   SV density has an integrable 1/sqrt singularity there (the Weyl factor of the P wave).
%   Beyond it, the SP head wave arrives at R (sin(theta)/alpha + cos(theta) cos(theta_c)/beta),
%   only 3 time units before S at 45 deg with R = 200: it is real but decays faster than
%   1/R^2 (finite-range, not a far-field channel), so the angles keep it out of the S window
%   (separation 26 at 60 deg, 43 at 70, 58 at 80).
%
%   Case: free surface, Poisson solid (rho = beta = 1), general moment tensor at h = 0.5,
%   Ricker fp = 0.2 (omega_p = 1.26). ~1-2 min.

here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
sol = lamb.Medium(1, sqrt(3), 1);  I = lamb.Interface(sol);
h = 0.5;  fp = 0.2;  t0 = 1.5/fp;
Mt = [1 .4 -.7; .4 -.3 .5; -.7 .5 .6];
src = lamb.PointSource('moment', Mt, h, 'Wavelet', lamb.PointSource.ricker(fp, t0));
sv = lamb.rte.sourceVector(src);
T = lamb.rte.radiationTables(I);

% --- receivers ----------------------------------------------------------------------------
R = 200;                                      % ~40 lambda_S at omega_p
th = [15 25 60 70 80];  ph = [0 60 135];
[TH, PH] = ndgrid(th, ph);  TH = TH(:);  PH = PH(:);
rb = struct('x', R*sind(TH).*cosd(PH), 'y', R*sind(TH).*sind(PH), 'z', R*cosd(TH));
ri = struct('x', R*cosd(ph(:)), 'y', R*sind(ph(:)), 'z', zeros(3, 1));
rcv = struct('x', [rb.x; ri.x], 'y', [rb.y; ri.y], 'z', [rb.z; ri.z]);
nB = numel(TH);

cR = T.omega0/T.poles.k;  dt = 0.25;  Tw = R/cR + t0 + 25;
fprintf('DWN synthetics: %d receivers, R = %g, T = %g ...\n', numel(rcv.x), R, Tw);
tic
[t, u] = lamb.wavefield.synthetics(I, src, rcv, 'T', Tw, 'dt', dt, 'kMax', 70);
fprintf('done in %.0f s\n', toc);
Nt = numel(t);  wf = 2*pi*(0:floor(Nt/2)).'/(Nt*dt);  dwf = wf(2) - wf(1);
spec = @(x) dt*fft(x);                               % continuous-transform approximation
v2int = @(x) sum(wf.^2.*abs(subsref(spec(x), struct('type', '()', 'subs', {{1:numel(wf)}}))).^2)*dwf/pi;

% --- measured body energies per solid angle --------------------------------------------------
half = 2/fp;                                  % Ricker envelope e^{-39} at 2/fp
names = {'P1', 'SV1', 'SH1'};
Emeas = zeros(nB, 3);
for r = 1:nB
    d = [sind(TH(r))*cosd(PH(r)), sind(TH(r))*sind(PH(r)), cosd(TH(r))];
    tt = [-sind(PH(r)), cosd(PH(r)), 0];  eSV = cross(d, tt);
    wP = abs(t - (R/sol.alpha + t0)) < half;  wS = abs(t - (R/sol.beta + t0)) < half;
    ur = u(:, :, r);
    Emeas(r, 1) = R^2*sol.rho*sol.alpha*v2int((ur*d.').*wP);
    Emeas(r, 2) = R^2*sol.rho*sol.beta *v2int((ur*eSV.').*wS);
    Emeas(r, 3) = R^2*sol.rho*sol.beta *v2int((ur*tt.').*wS);
end

% --- predicted: (2/pi) int |S|^2 dW/dOmega domega, D straight from the solver -------------------
w = linspace(1e-3, 6, 1200);  dw = w(2) - w(1);
S2 = abs(src.wavelet(w)).^2;
Epred = zeros(nB, 3);
wv = lamb.energy.outgoingWaves(I, true);
for q = 1:3
    wq = wv(strcmp({wv.name}, names{q}));
    for r = 1:nB
        acc = 0;
        for iw = find(S2 > 1e-12*max(S2))
            km = wq.med.wavenumber(w(iw), wq.type);
            k  = km*sind(TH(r));
            amp = lamb.incidentAmplitudes(src, I, k, deg2rad(PH(r)), w(iw), true);
            x = I.solve(amp, k, w(iw));
            D = x.(wq.field) + amp.(wq.away);
            E = lamb.energy.fluxDensity(wq.med, k, w(iw), wq.type);
            acc = acc + S2(iw)*km^2*cosd(TH(r))/(4*pi^2)*E*abs(D)^2;
        end
        Epred(r, q) = 2/pi*acc*dw;
    end
end

% --- interface wave: measured per azimuth and predicted from the tables ----------------------
EiwMeas = zeros(3, 1);  EiwPred = zeros(3, 1);
wR = abs(t - (R/cR + t0)) < 2*half;
for j = 1:3
    uz = u(:, 3, nB + j).*wR;
    Nf = numel(uz);  Uz = dt*fft(uz);  Uz = conj(Uz);   % e^{+i omega t} forward transform
    wf = 2*pi*(0:floor(Nf/2)).'/(Nf*dt);  Uz = Uz(1:numel(wf));
    g = arrayfun(@(om) iwFluxPerUz2(I, om), wf(2:end));
    EiwMeas(j) = R*2/pi*sum(g.*abs(Uz(2:end)).^2)*(wf(2) - wf(1));
    hs = arrayfun(@(om) abs(lamb.rte.channelAmplitudes(T, 'IW1', om*h/sol.beta, om) ...
                        *lamb.rte.rotationMatrix(-deg2rad(ph(j)))*sv)^2, w);
    EiwPred(j) = 2/pi*sum(S2.*hs)*dw;
end

% --- report --------------------------------------------------------------------------------
fprintf('\nBody waves: energy per solid angle (measured / predicted - 1)\n');
fprintf('%6s %6s | %9s %9s %9s\n', 'theta', 'phi', 'P1', 'SV1', 'SH1');
rel = Emeas./Epred - 1;
for r = 1:nB
    fprintf('%6g %6g | %+8.2f%% %+8.2f%% %+8.2f%%\n', TH(r), PH(r), 100*rel(r, :));
end
relIW = EiwMeas./EiwPred - 1;
fprintf('\nRayleigh wave: energy per unit azimuth (measured / predicted - 1)\n');
for j = 1:3, fprintf('phi %4g : %+8.2f%%\n', ph(j), 100*relIW(j)); end
tolB = 0.02*Epred + 0.01*sum(Epred, 2);             % 2 % relative + 1 % of the direction
okB  = abs(Emeas - Epred) <= tolB;
fprintf('\nbody entries within 2 %% + 1 %% of direction: %d / %d; worst relative (entries > 5 %% of\n', ...
        nnz(okB), numel(okB));
big = Epred > 0.05*sum(Epred, 2);
fprintf('their direction): %.2f %%; Rayleigh worst: %.2f %%\n', 100*max(abs(rel(big))), 100*max(abs(relIW)));
assert(all(okB(:)) && all(abs(relIW) < 0.02), 'K1 angular densities differ from the full waveform');
fprintf('PASS testLambEmissionWaveform: K1 angular densities (body and interface wave) = full waveform.\n');

function g = iwFluxPerUz2(I, om)
% power per unit wavefront width of the Rayleigh mode per |u_z(z = 0)|^2, at frequency om
p = lamb.findPoles(I, om);  kp = p(1).k;
[r, ~, ~] = lamb.poleNullVectors(I, kp, om);
res = struct('A1', r(1), 'B1', r(2));
W2 = lamb.energy.interfaceFlux2D(I, kp, om, res);
na = I.lower.verticalWavenumber(kp, om, 'P');
uz = -na*r(1) + 1i*kp*r(2);                   % lower solid, e^{-nu z} at z = 0
g  = W2/abs(uz)^2;
end
