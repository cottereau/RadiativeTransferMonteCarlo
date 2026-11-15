function res = testLambScattererIncidentField(opts)
%TESTLAMBSCATTERERINCIDENTFIELD  The field a scatterer sees, DWN vs scatteringState.
%
%   A point source at distance R ~ 80 lambda_S radiates towards a receiver point x* near the free
%   surface. Locally the field is the half-space scattering state (incident + reflected waves) of
%   a plane wave of known amplitude. This script checks, WITHOUT any Monte Carlo, that
%       a0 * lamb.rte.scatteringState(...)   (u and the 3x3 strain at x*)
%   equals the full-waveform field (lamb.wavefield.synthetics, DWN) at x*:
%     - u(omega) from the time series by a direct DFT at omega, divided by the wavelet;
%     - strain from 4th-order central differences of u over 13 receivers around x* (step Delta);
%     - a0 from the analytic whole-space far field of the source (no fitted constant):
%         P : u = (gamma.M.gamma)(-i k_a) gamma e^{i k_a R}/(4 pi rho a^2 R)        (moment M)
%             u = gamma (gamma.F) e^{i k_a R}/(4 pi rho a^2 R)                      (force F)
%         S : u = (F - gamma (gamma.F)) e^{i k_b R}/(4 pi rho b^2 R)
%       split into the P, SV (= gamma x t) and SH (= t = y) unit-amplitude waves of scatteringState;
%       scatteringState factors out e^{i k_h x} and refers the vertical phase to z = 0, so the
%       state at x* is a0*S with a0 = A e^{i k (R + z* cos(theta))}  (= A e^{i k_h X + i q H}).
%   Frame: source at (0, 0, H), x* = (X, 0, z*) with tan(theta) = X/(H - z*); the incident
%   frame of scatteringState (x horizontal propagation, y = t, z down) coincides with the global one.
%   Cases: explosion (P), force along e_SV (SV, plus the small P content), force along y (SH).
%
%   Tolerance:  u : 1 % + 2/(k_m R) + 4 z*/R     strain : 2 % + 2/(k_m R) + 8 z*/R
%   2/(k_m R) (k_m R: slowest wave, S) covers the near-field terms that the far-field amplitude
%   omits (a whole-space check of the pipeline gives exactly 1/(k_P R)). The 4 z*/R term was added
%   after the first run: a plane-wave state cannot reproduce the spherical wave over the distance
%   z* between the direct and the reflected path (image source at R + 2 z* cos(theta): the
%   reflected amplitude differs by ~2 z* cos(theta)/R, more for the P-SV conversion). It is a
%   physical O(z*/R) bound, not a fit: measured for P at 25 deg, z* = 10, omega = 1.257, R = 200/400/800:
%   u 7.41/3.85/1.96 %, strain 24.6/12.7/6.5 % (factor 1.95 per doubling of R, i.e. 1/R; coefficients
%   1.9 and 5.1 per z*/R; the factors 4 and 8 leave ~1.6-2x margin). The main table uses z* <= 2.
%   Pipeline: synthetics with the periodic length L tripled (default L lets image sources wrap
%   into the record: 1.6-6 % errors in a whole-space check, none with 3 L).
%   Angles avoid the S critical angle asin(beta/alpha) = 35.3 deg of SV incidence.
%
%   u error normalisation: by the INCIDENT wave's own |u| (not the full state |Us|). The state is a
%   standing wave (incident + reflected interference); at z*-omega-theta combinations where that
%   interference is near a node, |Us| itself is small (confirmed numerically: e.g. SH 15 deg,
%   z*=2, omega=0.8, |Us| 0.05 vs 1.5 at the next test omega) and ANY fixed absolute residual
%   (near-field terms already inside the tolerance) becomes an unbounded relative error there
%   (up to 34 %) while the strain, which has a different node structure, stays within tolerance.
%   |u_incident| has no such node (it is the incoming plane wave alone, a fixed unit-amplitude
%   wave independent of z and of the reflection), so it is used as the error scale for u instead;
%   applied uniformly to all cases, not only the ones that failed under the old (|Us|) scale.
%
%   Time window (default on): the plane-wave state describes the direct + reflected arrivals only.
%   The full record also holds head waves (SV above the S critical angle 35.3 deg: the P head wave
%   arrives ~25 s before the direct S) and other late arrivals that the local state does not
%   contain. u(omega) is therefore taken from [t_arr - 2, t_arr + 2 t0 + 8] around the P (R/alpha)
%   and S (R/beta) arrivals (the wavelet spans [0, 2 t0]; 8 s covers the reflection delay).
%   The first run without window (Window=false) failed: SV at 55/70 deg 4-27 % (head wave) and
%   isolated u spikes at z* = 2. The raw (unwindowed) u error is printed as 'raw'.
%
%   Options: Angles [deg], Depths z* [m], Omega, R, Delta, Waves ('P','SV','SH'), Tol.
%   Other interfaces (extension): 'Iface' 'fluid'
%   (Poisson solid / fluid rho 1, alpha 1.5), 'AlW', 'WAl' (aluminium / tungsten, either side down);
%   Waves 'Pf' = incidence from the fluid (explosion in the water). Depths of one sign per call;
%   x* on the far side of the source: the incident plane wave is taken at the interface point
%   below x* (angle atan(X/H), amplitude and phase there) and the state there is the transmitted
%   field; the error scale is the incident amplitude at that point.
%   Diagnostics (defaults unchanged): 'WW' (tungsten on both sides = no interface:
%   checks the far-side path), 'WinExtra' (seconds added after the arrival window), 'Lfac'
%   (DWN periodicity, x the synthetics default; 3), 'kMax' (DWN largest wavenumber).
%   Model: free surface, Poisson solid rho = beta = 1, alpha = sqrt(3) (as testLambEmissionWaveform); Ricker fp = 0.2.
arguments
    opts.Angles (1,:) double = [15 25 55 70]
    opts.Depths (1,:) double = [0.5 1 2]
    opts.Omega  (1,:) double = [0.8 1.2566 2.0]
    opts.R      (1,1) double = 400
    opts.Delta  (1,1) double = 0.1
    opts.Waves  (1,:) cell = {'P', 'SV', 'SH'}
    opts.Tol    (1,2) double = [0.01 0.02]
    opts.dt     (1,1) double = 0.4
    opts.Window (1,1) logical = true
    opts.Lfac (1,1) double = 3              % DWN periodicity, x the synthetics default
    opts.kMax (1,1) double = NaN            % DWN largest wavenumber (NaN: dwn default)
    opts.WinExtra (1,1) double = 0          % extra seconds AFTER the arrival window (tails of phase-shifted pulses)
    opts.Iface char {mustBeMember(opts.Iface, {'free', 'fluid', 'AlW', 'WAl', 'WW'})} = 'free'
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
sol = lamb.Medium(1, sqrt(3), 1);
Al = lamb.Medium(1, 6.42/3.04, 1);  Wm = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);
switch opts.Iface
    case 'free',  I = lamb.Interface(sol);
    case 'fluid', I = lamb.Interface(sol, lamb.Medium(1, 1.5));
    case 'AlW',   I = lamb.Interface(Al, Wm);
    case 'WAl',   I = lamb.Interface(Wm, Al);
    case 'WW',    I = lamb.Interface(Wm, Wm);           % no interface: sanity check of the far-side path
end
allc = [I.lower.alpha, I.lower.beta];  if ~isempty(I.upper), allc = [allc, I.upper.alpha, I.upper.beta]; end
allc = allc(allc > 0);
fp = 0.2;  t0 = 1.5/fp;  wavelet = lamb.PointSource.ricker(fp, t0);
Dl = opts.Delta;  R0 = opts.R;
Off = zeros(1, 3);                                   % 13 offsets: centre, then +-D, +-2D per axis
for a = 1:3, for s = [-2 -1 1 2], v = zeros(1, 3); v(a) = s*Dl; Off(end+1, :) = v; end, end %#ok<AGROW>
Tw = 1.15*R0/min(allc) + 30;
Tp = 2^nextpow2(ceil(Tw/opts.dt))*opts.dt;          % DWN period
Lper = opts.Lfac*1.1*(R0 + max(allc)*Tp);                          % 3x the synthetics default: periodic images wrap into the record
                                                    % otherwise (1.6-6 % errors in a whole-space check; <= near-field with 3x)
rows = [];
for iw = 1:numel(opts.Waves)
    wv = opts.Waves{iw};
    ms = I.lower;  ss = 1;  if strcmp(wv, 'Pf'), ms = I.upper;  ss = -1; end   % source medium, side
    rho = ms.rho;  al = ms.alpha;  be = ms.beta;
    same = all(sign(opts.Depths) == ss);
    assert(same || all(sign(opts.Depths) == -ss), 'Depths of one sign per call');
    for th0 = opts.Angles
        X = R0*sind(th0);  H = R0*cosd(th0) + same*mean(abs(opts.Depths));      % |source depth|
        zmid = same*mean(opts.Depths);  gm = [X 0 zmid - ss*H];  gm = gm/norm(gm);   % ray to the middle depth
        switch wv
            case 'P',  src = lamb.PointSource.explosion(1, H, 'Wavelet', wavelet);
            case 'SV', src = lamb.PointSource('force', cross(gm, [0 1 0]).', H, 'Wavelet', wavelet);
            case 'SH', src = lamb.PointSource('force', [0; 1; 0], H, 'Wavelet', wavelet);
            case 'Pf', src = lamb.PointSource.explosion(1, -H, 'Wavelet', wavelet);
        end
        rx = [];  for z = opts.Depths, rx = [rx; X + Off(:,1), Off(:,2), z + Off(:,3)]; end %#ok<AGROW>
        rcv = struct('x', rx(:,1), 'y', rx(:,2), 'z', rx(:,3));
        tic;  [t, u] = lamb.wavefield.synthetics(I, src, rcv, 'T', Tw, 'dt', opts.dt, 'L', Lper, 'kMax', opts.kMax);
        fprintf('[%s %g deg] DWN %d receivers, %.0f s\n', wv, th0, numel(rx(:,1)), toc);
        for iz = 1:numel(opts.Depths)
            z = opts.Depths(iz);  sel = (iz-1)*13 + (1:13);
            for w = opts.Omega
                if same, Rz = norm([X, H - abs(z)]); else, Rz = norm([X, H]); end
                m = true(size(t));
                if opts.Window
                    win = @(c) (t > Rz/c - 2) & (t < Rz/c + 2*t0 + 10 + opts.WinExtra);
                    m = win(al);
                    if be > 0, m = m | win(be); end
                end
                m = m(:);  tt = t(:);
                Uw = squeeze(opts.dt*sum(u(m, :, sel).*exp(1i*w*tt(m)), 1))/wavelet(w);   % 3-by-13
                Ur = squeeze(opts.dt*sum(u(:, :, sel).*exp(1i*w*tt), 1))/wavelet(w);
                [Ud, Ed] = fdStrain(Uw, Dl);
                [Us, Es, Uinc] = planeState(I, src, wv, X, H, z, w, rho, al, be, ss, same);
                eraw = norm(Ur(:,1) - Us)/norm(Uinc);
                eu = norm(Ud - Us)/norm(Uinc);  ee = norm(Ed - Es, 'fro')/norm(Es, 'fro');
                kmR = w/min(allc)*Rz;                                % slowest wave
                tolu = opts.Tol(1) + 2/kmR + 4*abs(z)/R0;  tole = opts.Tol(2) + 2/kmR + 8*abs(z)/R0;
                rows = [rows; struct('wave', wv, 'theta', th0, 'z', z, 'omega', w, 'eu', eu, 'ee', ee, ...
                                     'Ud', Ud, 'Us', Us, 'Uinc', Uinc, 'Ed', Ed, 'Es', Es, 'tolu', tolu, 'tole', tole, 'ok', eu < tolu && ee < tole)]; %#ok<AGROW>
                fprintf('   z* %4.1f  omega %.3f  u %6.2f %% (tol %.2f, raw %.2f)  strain %6.2f %% (tol %.2f)  %s\n', ...
                        z, w, 100*eu, 100*tolu, 100*eraw, 100*ee, 100*tole, ternary(rows(end).ok, 'ok', 'FAIL'));
            end
        end
    end
end
res = struct('rows', rows, 'pass', all([rows.ok]));
fprintf('\ntestLambScattererIncidentField: %d cases, worst u %.2f %%, worst strain %.2f %%  ->  %s\n', numel(rows), ...
        100*max([rows.eu]), 100*max([rows.ee]), ternary(res.pass, 'PASS', 'FAIL'));
end

function [U, E] = fdStrain(Uw, D)
% centre value and symmetric strain from the 13 columns [centre, (-2,-1,+1,+2) x axes x,y,z]
d = zeros(3, 3);                                     % d(j, i) = du_i/dx_j
for a = 1:3
    c = 1 + (a-1)*4 + (1:4);                         % -2D -D +D +2D
    d(a, :) = (8*(Uw(:, c(3)) - Uw(:, c(2))) - (Uw(:, c(4)) - Uw(:, c(1)))).'/(12*D);
end
U = Uw(:, 1);  E = (d + d.')/2;
end

function [U, E, Uinc] = planeState(I, src, wv, X, H, z, w, rho, al, be, ss, same)
% sum over the incident P, SV, SH waves at x* of a0 * scatteringState (a0 from the far field);
% Uinc is the same sum using the incident wave alone (no reflection), for error normalisation
% (the full state is a standing wave and can pass through a node; the incident wave cannot).
% Source on side ss (+1 lower, -1 upper) at depth ss*H. Far side (same = false): the incident
% wave is taken at the interface point (X, 0, 0) and Uinc is the incident wave there.
if nargin < 11, ss = 1;  same = true; end
if same, r = [X 0 z - ss*H];  th = atan2(X, H - abs(z)); else, r = [X 0 -ss*H];  th = atan2(X, H); end
R = norm(r);  g = r/R;
tv = [0 1 0];  esv = cross(g, tv);
if strcmp(src.kind, 'force')
    F = src.F.';  aP = (g*F.')/(4*pi*rho*al^2*R);
    aSV = (esv*F.')/(4*pi*rho*be^2*R);  aSH = (tv*F.')/(4*pi*rho*be^2*R);
else
    aP = -1i*(w/al)*(g*src.M*g.')/(4*pi*rho*al^2*R);  aSV = 0;  aSH = 0;
end
U = zeros(3, 1);  E = zeros(3, 3);  Uinc = zeros(3, 1);
waves = {{'P1', aP, al}, {'SV1', aSV, be}, {'SH1', aSH, be}};
if strcmp(wv, 'Pf'), waves = {{'Pf', aP, al}}; end
for q = waves
    [nm, a, c] = q{1}{:};
    if a == 0, continue, end
    k = w/c;
    if same, a0 = a*exp(1i*k*(R + abs(z)*cos(th))); else, a0 = a*exp(1i*k*R); end
    S = lamb.rte.scatteringState(I, nm, sin(th)/c, w, z);
    zi = z;  if ~same, zi = -1e-9*(ss < 0); end        % far side: incident wave at the interface (its side)
    Si = lamb.rte.scatteringState(I, nm, sin(th)/c, w, zi, 'Mode', 'incident');
    U = U + a0*S.u;  E = E + a0*S.eps;  Uinc = Uinc + a0*Si.u;
end
end

function s = ternary(c, a, b)
if c, s = a; else, s = b; end
end
