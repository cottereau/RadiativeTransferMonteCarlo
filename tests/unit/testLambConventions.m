function tests = testLambConventions
%TESTLAMBCONVENTIONS  Bridge between +lamb and the MC conventions.
%   results = runtests('testLambConventions')
%
%   testTwoSolid, testSolidFluid*  +lamb plane-wave energy coefficients == MaterialClass Zoeppritz (solid-solid,
%         solid-fluid solid-incident, solid-fluid fluid-incident), 0.5-89.5 deg
%   testRoundTrip ... testAgreesWithLambSplit  MC state <-> Lamb frame: exact round trip, orthonormal SV/SH split, and the SV/P
%         polarisation signs checked against the +lamb potentials by finite differences
tests = functiontests(localfunctions);
end

function setupOnce(tc)
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
tc.TestData.lambRoot = fullfile(here, '..', '..', 'lamb');
addpath(tc.TestData.lambRoot);                               % what AddRTMCLib now does
tc.TestData.th = 0.5:0.5:89.5;
% material pairs of Examples/InterfaceCoefficients and of the Zoeppritz validation
tc.TestData.solidPairs = {[3000 1500 2200], [4500 2600 2600]     % TwoSolid_* examples
                          [2500 1100 2200], [3000 1700 2300]     % shale / sandstone
                          [3000 1700 2300], [2500 1100 2200]};   % reversed (fast -> slow)
tc.TestData.fluidPairs = {[3000 1500 2200], [1500 1000]          % SolidFluid_* examples
                          [2500 1100 2200], [1500 1000]          % fluid faster than vs
                          [3000 1500 2200], [343 1]};            % air (MaterialClass free surface)
end

% ----------------------------------------------------------------------------
function testTwoSolid(tc)
th = tc.TestData.th;  w = 2*pi*25;
for i = 1:size(tc.TestData.solidPairs, 1)
    [a, b] = tc.TestData.solidPairs{i, :};
    I = lamb.Interface(lamb.Medium(a(3), a(1), a(2)), lamb.Medium(b(3), b(1), b(2)));
    Z = MaterialClass.ZoeppritzSolid(th, a(1), a(2), a(3), b(1), b(2), b(3));
    rp = lamb.energy.rtCoefficients(I, 'P1',  sind(th)/a(1), w);
    rs = lamb.energy.rtCoefficients(I, 'SV1', sind(th)/a(2), w);
    rh = lamb.energy.rtCoefficients(I, 'SH1', sind(th)/a(2), w);
    msg = sprintf('solid pair %d', i);  c = [a(1:2) b(1:2)];
    cmp(tc, [rp.P1 rp.SV1 rp.P2 rp.SV2], [Z.E_Rpp; Z.E_Rpsv; Z.E_Tpp; Z.E_Tpsv].', [msg ' P'],  th, crit(a(1), c));
    cmp(tc, [rs.P1 rs.SV1 rs.P2 rs.SV2], [Z.E_Rsp; Z.E_Rsvsv; Z.E_Tsp; Z.E_Tsvsv].', [msg ' SV'], th, crit(a(2), c));
    cmp(tc, [rh.SH1 rh.SH2], [Z.E_Rsh; Z.E_Tsh].', [msg ' SH'], th, crit(a(2), c));
end
end

function testSolidFluidSolidIncident(tc)
th = tc.TestData.th;  w = 2*pi*25;
for i = 1:size(tc.TestData.fluidPairs, 1)
    [a, f] = tc.TestData.fluidPairs{i, :};
    I = lamb.Interface(lamb.Medium(a(3), a(1), a(2)), lamb.Medium(f(2), f(1)));
    Z = MaterialClass.ZoeppritzFluid(th, a(1), a(2), a(3), f(1), 0, f(2));
    rp = lamb.energy.rtCoefficients(I, 'P1',  sind(th)/a(1), w);
    rs = lamb.energy.rtCoefficients(I, 'SV1', sind(th)/a(2), w);
    rh = lamb.energy.rtCoefficients(I, 'SH1', sind(th)/a(2), w);
    msg = sprintf('fluid pair %d', i);  c = [a(1:2) f(1)];
    cmp(tc, [rp.P1 rp.SV1 rp.Pf], [Z.E_Rpp; Z.E_Rpsv; Z.E_Tpp].', [msg ' P'],  th, crit(a(1), c));
    cmp(tc, [rs.P1 rs.SV1 rs.Pf], [Z.E_Rsp; Z.E_Rsvsv; Z.E_Tsp].', [msg ' SV'], th, crit(a(2), c));
    cmp(tc, rh.SH1, Z.E_Rsh.', [msg ' SH'], th, []);
end
end

function testSolidFluidFluidIncident(tc)
th = tc.TestData.th;  w = 2*pi*25;
for i = 1:size(tc.TestData.fluidPairs, 1)
    [a, f] = tc.TestData.fluidPairs{i, :};
    I = lamb.Interface(lamb.Medium(a(3), a(1), a(2)), lamb.Medium(f(2), f(1)));
    Z = MaterialClass.ZoeppritzFluidIncident(th, a(1), a(2), a(3), f(1), f(2));
    rf = lamb.energy.rtCoefficients(I, 'Pf', sind(th)/f(1), w);
    cmp(tc, [rf.Pf rf.P1 rf.SV1], [Z.E_R; Z.E_Tp; Z.E_Tsv].', sprintf('fluid pair %d, fluid incident', i), ...
        th, crit(f(1), [a(1:2) f(1)]));
end
end

% ----------------------------------------------------------------------------
function testRoundTrip(tc)
[dir, perp, nrm] = randomStates(1e4);
L = lambConventionMap(dir, perp, nrm);
[d2, p2] = lambConventionMap(L);
verifyLessThan(tc, max(abs(d2 - dir), [], 'all'), 1e-14);
verifyLessThan(tc, max(abs(p2 - perp), [], 'all'), 1e-14);
% orthonormal frame and SV/SH split
verifyLessThan(tc, max(abs(L.aSV.^2 + L.aSH.^2 - 1)), 1e-14);
verifyLessThan(tc, max(abs(L.aSH - sum(perp.*L.that, 2))), 1e-15);
G = [sum(L.eSV.*L.eSV,2)-1, sum(L.that.*L.that,2)-1, sum(L.eSV.*L.that,2), ...
     sum(L.eSV.*dir,2), sum(L.that.*dir,2), sum(L.lhat.*L.zhat,2)];
% frame identities go through two cross products and a normalisation: a few ulps
verifyLessThan(tc, max(abs(G), [], 'all'), 5e-14);
% right-handed (l, t, z) like (x, y, z)
verifyLessThan(tc, max(abs(cross(L.lhat, L.that, 2) - L.zhat), [], 'all'), 5e-14);
end

function testNormalIncidence(tc)
nrm = [0.2 -0.3 0.9];  nrm = nrm/norm(nrm);
dir = [nrm; -nrm];
perp = cross(dir, repmat([1 0 0], 2, 1), 2);  perp = perp./vecnorm(perp, 2, 2);
L = lambConventionMap(dir, perp, nrm);
verifyEqual(tc, L.aSH, [0; 0], 'AbsTol', 1e-15);             % all S energy is SV
verifyEqual(tc, abs(L.aSV), [1; 1], 'AbsTol', 1e-15);
[d2, p2] = lambConventionMap(L);
verifyLessThan(tc, max(abs([d2 - dir, p2 - perp]), [], 'all'), 1e-15);
end

function testPolarisationSigns(tc)
% +lamb convention: u = grad(phi) + curl(psi*that). For plane waves e^{i k d.x}:
%   P : grad(phi) = 1i*k_a*phi*dir           SV : curl(psi*that) = 1i*k_b*psi*eSV
% Checked by central differences in GLOBAL coordinates at random points.
[dir, perp, nrm] = randomStates(200);
L = lambConventionMap(dir, perp, nrm);
k = 3.7;  h = 1e-5;  err = 0;
for n = 1:size(dir, 1)
    x0  = randn(1, 3);
    f   = @(x) exp(1i*k*dot(dir(n,:), x));               % phi or psi (unit amplitude)
    g   = zeros(1, 3);                                    % gradient of f
    for q = 1:3
        e = zeros(1, 3);  e(q) = h;
        g(q) = (f(x0 + e) - f(x0 - e))/(2*h);
    end
    uP  = g;                                              % grad(phi)
    uSV = cross(g, L.that(n,:));                          % curl(psi*t) = grad(psi) x t
    err = max([err, norm(uP  - 1i*k*f(x0)*dir(n,:)),  norm(uSV - 1i*k*f(x0)*L.eSV(n,:))]/k);
end
verifyLessThan(tc, err, 1e-8);
end

function testAgreesWithLambSplit(tc)
% A shear force F along a random direction radiates, in each direction, SV and SH energy
% in the ratio of the +lamb whole-space amplitudes; the map must give the same ratio from
% the polarisation of the far-field S displacement (P_perp F).
m = lamb.Medium(1, sqrt(3), 1);  src = lamb.PointSource('force', [0.3; -0.5; 0.8], 0);
k = 0.7;  phi = 2*pi*(0:7)/8;  w = 1;
[~, Sig, H] = src.directAmplitudes(m, k, phi, w, +1);        % away (down) from zs
nb = m.verticalWavenumber(k, w, 'S');                        % propagating: -1i*gamma
d  = [k*cos(phi.') k*sin(phi.') 1i*nb*ones(8,1)]/w;          % (k l + gamma z)/k_b, real
d  = real(d);
F  = src.F.';
uFar = F - sum(d.*F, 2).*d;                                   % transverse part of F
uFar = uFar./vecnorm(uFar, 2, 2);
L = lambConventionMap(d, uFar, [0 0 1]);
ratioMap  = L.aSH.^2./L.aSV.^2;
ratioLamb = abs(H.').^2./abs(1i*w*Sig.').^2;                 % |C|^2 / |k_b B|^2
verifyEqual(tc, ratioMap, ratioLamb, 'RelTol', 1e-10);
end

% ---------------------------------------------------------------------------- helpers
function cmp(tc, A, B, msg, th, thc)
% 1e-12 away from critical angles. AT a critical angle the grazing wave has nu = 0 and its
% energy ~ sqrt(theta_c - theta): with theta_c on the grid, k - k_m is a rounding error and
% both codes return sqrt(eps)-level values for a limit that is 0 (measure-zero point; the MC
% interpolates tables and never evaluates there). There the tolerance is sqrt(eps).
atc = any(abs(th(:) - thc(:).') < 1e-6, 2);
verifyLessThan(tc, max(abs(A(~atc,:) - B(~atc,:)), [], 'all'), 1e-12, msg);
if any(atc)
    verifyLessThan(tc, max(abs(A(atc,:) - B(atc,:)), [], 'all'), 1e-7, [msg ' (critical angle)']);
end
end

function thc = crit(cInc, c)
% critical angles [deg] of an incident wave of speed cInc for outgoing speeds c > cInc
thc = asind(cInc./c(c > cInc));
end

function [dir, perp, nrm] = randomStates(N)
rng(1);
dir  = randn(N, 3);  dir = dir./vecnorm(dir, 2, 2);
perp = cross(dir, randn(N, 3), 2);  perp = perp./vecnorm(perp, 2, 2);
nrm  = randn(N, 3);  nrm = nrm./vecnorm(nrm, 2, 2);
end
