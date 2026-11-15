function Rf = lambSingleScatteringReference(opts)
%LAMBSINGLESCATTERINGREFERENCE  Full-wave reference (DWN), mean over random depths.
%   For every scatterer depth z_j of lambSingleScatteringCase: the scattered field of the Born source
%   s(omega) = equivalentSource(scatteringState(I, 'P1', p, omega, z_j)) of the incident plane
%   wave (dwn 'SourceFun'), at the shell receivers; v by spectral differentiation; energy flux
%   through the shell, time integrated per channel: rho c int |v_c|^2 dt (far field), body
%   channels below the band (P radial in the P window; SV / SH transverse in the S window), the
%   interface wave on the band (window of c_IW); summed over depths with the Gauss–Legendre
%   weights (incoherent sum = ensemble mean). Saves lambSingleScatteringReference.mat.
arguments
    opts.Depths (1,:) double = []          % subset of depth indices (default all)
    opts.Out char = ''
end
C = lambSingleScatteringCase();  here = fileparts(mfilename('fullpath'));
js = opts.Depths;  if isempty(js), js = 1:numel(C.zj); end
% self-check: a constant SourceFun is the same source as lamb.PointSource('general', s9, zs)
s9 = randn(9, 1) + 1i*randn(9, 1);  rc = struct('x', [40; 70], 'y', [10; -5], 'z', [3; 12]);  wc = [0.8; 1.1] + 0.01i;
U1 = lamb.wavefield.dwn(C.I, lamb.PointSource('general', s9, 2), rc, wc, 'L', 600, 'kMax', 4);
U2 = lamb.wavefield.dwn(C.I, lamb.PointSource('general', zeros(9, 1), 2), rc, wc, 'L', 600, 'kMax', 4, 'SourceFun', @(w) s9);
assert(max(abs(U1(:) - U2(:))) <= 1e-12*max(abs(U1(:))), 'SourceFun self-check');
Tp = 2^nextpow2(ceil(C.T/C.dt))*C.dt;  Lper = 3*1.1*(C.R + C.sol.alpha*Tp);
x = [C.rcv.x, C.rcv.y, C.rcv.z];  rh = x./vecnorm(x, 2, 2);
ph = [-rh(:, 2), rh(:, 1), zeros(size(rh, 1), 1)];  ph = ph./max(vecnorm(ph, 2, 2), eps);   % SH direction
body = ~C.isBand;  band = C.isBand;  rho = C.sol.rho;  al = C.sol.alpha;  be = C.sol.beta;
names = {'P1', 'SV1', 'SH1', 'IW', 'bandS'};
E = zeros(numel(js), numel(names));  env = [];
for jj = 1:numel(js)
    j = js(jj);  z = C.zj(j);
    f = @(w) lamb.rte.equivalentSource(lamb.rte.scatteringState(C.I, C.inc, C.p, w, z), C.het, w);
    src = lamb.PointSource('general', zeros(9, 1), z, 'Wavelet', C.W);
    tic;  [t, u] = lamb.wavefield.synthetics(C.I, src, C.rcv, 'T', C.T, 'dt', C.dt, 'L', Lper, 'kMax', C.kMax, 'SourceFun', f);
    Nt = numel(t);  om = [0:Nt/2, -Nt/2+1:-1].'*(2*pi/(Nt*C.dt));
    v = real(ifft(-1i*om.*fft(u, [], 1), [], 1));                 % Nt x 3 x Nr (spectral d/dt)
    vr = squeeze(sum(v.*reshape(rh.', 1, 3, []), 2));             % radial (P)
    vh = squeeze(sum(v.*reshape(ph.', 1, 3, []), 2));             % SH
    v2 = squeeze(sum(v.^2, 2));  vv = v2 - vr.^2 - vh.^2;         % SV = rest of the transverse
    inW = @(wn) abs(t - wn(1)) <= wn(2);
    ab = C.area.*body;  an = C.area.*band;                       % Nr x 1 area weights
    fl = struct('P1', rho*al*(vr.^2.*inW(C.win.P))*ab, 'SV1', rho*be*(vv.*inW(C.win.S))*ab, ...
                'SH1', rho*be*(vh.^2.*inW(C.win.S))*ab, 'IW', rho*C.cIW*(v2.*inW(C.win.IW))*an, ...
                'bandS', rho*be*(v2.*inW(C.win.S))*an);           % Nt x 1 flux through the shell
    if isempty(env), env = zeros(Nt, numel(names)); end
    for q = 1:numel(names)
        env(:, q) = env(:, q) + C.wj(j)*fl.(names{q});
        E(jj, q) = C.wj(j)*sum(fl.(names{q}))*C.dt;
    end
    fprintf('depth %2d/%d (z = %.2f): %.0f s, energies %s\n', jj, numel(js), z, toc, mat2str(E(jj, :), 4));
end
Rf = struct('names', {names}, 'E', sum(E, 1), 'Ej', E, 'env', env, 't', t, 'js', js, 'case', C);
out = opts.Out;  if isempty(out), out = fullfile(here, 'lambSingleScatteringReference.mat'); end
save(out, 'Rf', '-v7');
end
