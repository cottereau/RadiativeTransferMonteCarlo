function Rm = lambSingleScatteringMC(opts)
%LAMBSINGLESCATTERINGMC  The MC side of the end-to-end case (lambSingleScatteringCase).
%   Forced single scattering with the TRANSPORT's own tables (lambSlabRate / lambSlabForm, as in
%   propagateParticleLamb) at 5 frequencies of the burst band (Gauss–Hermite), absolute energy
%   E = (2/pi) int |W|^2 P domega (Parseval, as testLambEmissionWaveform). For every frequency, scatterer depth z_j and
%   leg: the incident wave passes (0,0,z_j) going up at t0 - z cos(theta_a)/alpha with power
%   N_a rin/(n cos theta_a); each reflected wave b passes it at t0 + z cos(theta_b)/c_b with power
%   |c_ab|^2 N_b rout_b/(n cos theta_b). Each leg emits Nper lambEmitLocal events (pattern = table
%   form); particles are carried without scattering until they cross the shell r = R, where time,
%   energy and channel are recorded (body below the band: P1, SV1, SH1 with the aSV^2 / aSH^2
%   split; band: IW particles, and body particles reported as bandBody). Saves lambSingleScatteringMC.mat.
arguments
    opts.Nper (1,1) double = 400
    opts.Batches (1,1) double = 5
    opts.Nf (1,1) double = 5
    opts.seed (1,1) double = 21
    opts.LocOpts cell = {'NkSeg', 160, 'Nz', 512}   % table resolution (lambSlabTablesAccuracy: 40/128 is not enough)
    opts.Out char = ''
end
C = lambSingleScatteringCase();  here = fileparts(mfilename('fullpath'));  rng(opts.seed);
[xg, wg] = gaussHermite(opts.Nf);  wf = C.w0 + xg/C.sig;             % int e^{-sig^2 (w-w0)^2} g dw
cells = lambMediumCells(C.I);  a = find(strcmp(cells(1).types, C.inc));
tiny = struct('n', 1e-12, 'V', 1, 'dmu', 0.3);
names = {'P1', 'SV1', 'SH1', 'IW', 'bandBody'};
E = zeros(opts.Batches, numel(names));  Tc = E;
for f = 1:opts.Nf
    w = wf(f);  M = lambScatteringModel(LambModel(C.I, w), C.het, struct(), 'LocOpts', opts.LocOpts);    % tables at w
    M0 = lambScatteringModel(LambModel(C.I, w), tiny, struct(), 'dslab', 0);   % emission + transport
    L = M.loc(1);  n0 = M.het{1}.n;  k = w*C.p;
    gw = (2/pi)*(1/C.sig)*wg(f)*exp(C.sig^2*(w - C.w0)^2)*abs(C.W(w))^2;      % quadrature weight x |W|^2
    Hs = zeros(9, 9, 0);  zs = [];  Ee = [];  te = [];
    for j = 1:numel(C.zj)
        z = C.zj(j);  F = lambLocalForms(M, 1, k, z);
        [~, ~, Na, c, Nq] = lambSingleScattererForms(M, cells, F, 1, a, C.p, z, M.het{1});
        legs = {1, a, Na*lambSlabRate(L, 1, a, k, z)/(n0*F.cos(a)), C.t0 - z*F.cos(a)/cells(1).c(a)};
        for b = find(F.prop)
            legs(end+1, :) = {2, b, abs(c(b))^2*Nq(b)*lambSlabRate(L, 2, b, k, z)/(n0*F.cos(b)), C.t0 + z*F.cos(b)/cells(1).c(b)}; %#ok<AGROW>
        end
        for q = 1:size(legs, 1)
            [sense, b, pw, t1] = legs{q, :};
            if pw == 0, continue, end
            Hs = cat(3, Hs, repmat(lambSlabForm(L, sense, b, k, z), 1, 1, opts.Nper));
            zs = [zs, z*ones(1, opts.Nper)]; %#ok<AGROW>
            Ee = [Ee; gw*C.wj(j)*pw/opts.Nper*ones(opts.Nper, 1)]; %#ok<AGROW>
            te = [te; t1*ones(opts.Nper, 1)]; %#ok<AGROW>
        end
    end
    for bt = 1:opts.Batches
        [e, tc] = shellRun(M0, Hs, zs, Ee, te, C, names);
        E(bt, :) = E(bt, :) + e;  Tc(bt, :) = Tc(bt, :) + tc;              % tc = sum(E t) here
    end
    fprintf('frequency %d/%d (w = %.3f): %d events\n', f, opts.Nf, w, numel(Ee));
end
Tm = Tc./max(E, realmin);                                               % centroids
Rm = struct('names', {names}, 'E', mean(E, 1), 'sigma', std(E, 0, 1)/sqrt(opts.Batches), ...
            'Ebatch', E, 'tcent', mean(Tm, 1), 'tsigma', std(Tm, 0, 1)/sqrt(opts.Batches), 'wf', wf, 'case', C);
out = opts.Out;  if isempty(out), out = fullfile(here, 'lambSingleScatteringMC.mat'); end
save(out, 'Rm', '-v7');
end

function [e, tc] = shellRun(M0, Hs, zs, Ee, te, C, names)
% emit, carry through the interface without scattering, record shell crossings
P = lambEmitLocal(M0, Hs, zs, zeros(numel(zs), 2), Ee);
P.t = te(P.from);
e = zeros(1, numel(names));  tc = e;  dt = 1;  speeds = [C.sol.alpha, C.sol.beta];
Tend = C.T;
while any(P.alive) && min(P.t(P.alive)) < Tend
    n0 = P.N;  r0 = vecnorm(P.x, 2, 2);  al0 = P.alive;
    P = propagateParticleLamb(M0, P, dt);
    r1 = vecnorm(P.x(1:n0, :), 2, 2);
    hit = find(al0 & P.alive(1:n0) & r0 < C.R & r1 >= C.R);
    if ~isempty(hit)
        md = P.mode(hit);  cc = C.cIW*ones(numel(hit), 1);  cc(md <= 2) = speeds(md(md <= 2)).';
        tx = P.t(hit) - (r1(hit) - C.R)./cc;  Eh = P.E(hit);  inBand = P.x(hit, 3) <= C.zb;
        L = lambConventionMap(P.dir(hit, :), P.perp(hit, :), [0 0 1]);
        g = ~inBand & md == 1;  e(1) = e(1) + sum(Eh(g));  tc(1) = tc(1) + sum(Eh(g).*tx(g));
        g = ~inBand & md == 2;  ev = Eh(g).*L.aSV(g).^2;  eh = Eh(g).*L.aSH(g).^2;
        e(2) = e(2) + sum(ev);  tc(2) = tc(2) + sum(ev.*tx(g));  e(3) = e(3) + sum(eh);  tc(3) = tc(3) + sum(eh.*tx(g));
        g = md > 10 & md < 20;  e(4) = e(4) + sum(Eh(g));  tc(4) = tc(4) + sum(Eh(g).*tx(g));
        g = inBand & md <= 2;  e(5) = e(5) + sum(Eh(g));  tc(5) = tc(5) + sum(Eh(g).*tx(g));
        P.alive(hit) = false;
    end
end
end

function [x, w] = gaussHermite(n)
k = (1:n - 1).';  b = sqrt(k/2);  [V, D] = eig(diag(b, 1) + diag(b, -1));
[x, i] = sort(diag(D));  w = sqrt(pi)*V(1, i).'.^2;
end
