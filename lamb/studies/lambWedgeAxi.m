function out = lambWedgeAxi(opts)
%LAMBWEDGEAXI  Rayleigh wave on the top face of a solid cylinder hitting its circular 90 degree edge
%   (axisymmetric 2-D SEM in (r, z)): the edge of the SEM cylinder, where the wave comes from a source
%   on the axis. Test of the straight-wedge table (lambWedgeSEM / lambWedge25D) on a curved edge.
%   out = lambWedgeAxi('Rc', 9.29)      edge radius Rc (lambda_S); Rc = 1e4: planar limit, same domain
%
%   Same construction as lambWedgeSEM / lambWedge25D at psi = 0 (units vs = 1, lambda_S = 1; solid
%   x < 0, y > 0, top y = 0, wall x = 0), with r = Rc + x: hoop strain u_r/r, and K, M, energies
%   weighted by r. The domain stops at r = rMin (free inner face; the measurement ends before its
%   echoes come back to the strips) and at y = Ly. Initial packet: the planar Rayleigh packet times
%   sqrt(Rc/r) (outgoing cylindrical wave, not exact: its small residual is the same in both runs).
%   R / T strips (Yc lambda_R along the top / wall), body = rest, energies / initial energy.
arguments
    opts.Rc (1,1) double = 9.29
    opts.ppw (1,1) double = 8
    opts.vpvs (1,1) double = 4814/2962
    opts.x0 (1,1) double = -4                 % packet centre (lambda_S from the edge)
    opts.rEnd (1,1) double = 6                % Rayleigh distance from the edge at tEnd
    opts.relWidth (1,1) double = 0.25
    opts.Yc (1,1) double = 2.5
    opts.rMin (1,1) double = 0.5
    opts.Lx (1,1) double = 8.79               % domain x in [-Lx, 0] (Rc - rMin for the SEM cylinder)
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', '..', 'SEMWavePropagation', 'src'));
assert(opts.Rc - opts.Lx >= opts.rMin - 1e-9, 'domain reaches r < rMin');
vs = 1;  vp = opts.vpvs;  rho = 1;  mu = rho*vs^2;  lam = rho*vp^2 - 2*mu;
xi = fzero(@(x) (2 - x)^2 - 4*sqrt(1 - x/vp^2)*sqrt(1 - x), [0.5 0.99]);
cR = sqrt(xi);  qa = sqrt(1 - xi/vp^2);  sa = sqrt(1 - xi);  k0 = 2*pi/cR;
sx = 1/(k0*opts.relWidth);
tEnd = (-opts.x0 + opts.rEnd)/cR;
p = 4;  h = p/opts.ppw;  Ly = opts.rEnd + 3.5*sx + 4;
mesh = sem_mesh([-opts.Lx 0; 0 Ly], round([opts.Lx Ly]/h), p);
op = sem_pml_operators(mesh);
nn = size(mesh.nodes, 1);  nq = numel(op.weights);
Q = sparse(1:nq, op.globalNodes, 1, nq, nn);  Z = sparse(nq, nn);
rq = opts.Rc + mesh.nodes(op.globalNodes, 1);  wr = op.weights.*rq;  W = spdiags(wr, 0, nq, nq);
B1 = op.B{1};  B2 = op.B{2};
Err = [B1 Z];  Ezz = [Z B2];  Ett = [spdiags(1./rq, 0, nq, nq)*Q Z];  Grz = [B2 B1];
Dv = Err + Ezz + Ett;
K = lam*(Dv'*W*Dv) + 2*mu*(Err'*W*Err + Ezz'*W*Ezz + Ett'*W*Ett) + mu*(Grz'*W*Grz);
K = (K + K')/2;
m = rho*full(Q'*wr);  Mv = [m; m];
dtC = sem_critical_dt(K, spdiags(Mv, 0, 2*nn, 2*nn));
dt = 0.8*dtC;  nSteps = ceil(tEnd/dt);  dt = tEnd/nSteps;
X = mesh.nodes(:, 1);  Y = mesh.nodes(:, 2);  Rn = opts.Rc + X;
kk = linspace(max(k0*(1 - 5*opts.relWidth), 0.05*k0), k0*(1 + 5*opts.relWidth), 600);  dk = kk(2) - kk(1);
Ak = exp(-(kk - k0).^2/(2*(opts.relWidth*k0)^2));
u = packet(0);  uPrev = packet(-dt);  Minv = 1./Mv;
E0 = en(u, uPrev);
for n = 1:nSteps
    uNext = 2*u - uPrev - dt^2*Minv.*(K*u);  uPrev = u;  u = uNext;
end
uNext = 2*u - uPrev - dt^2*Minv.*(K*u);
v = (uNext - uPrev)/(2*dt);
E1 = 0.5*sum(Mv.*v.^2) + 0.5*u'*K*u;
U = reshape(u, nn, 2);  V = reshape(v, nn, 2);
ur = U(:, 1);  uz = U(:, 2);
err = B1*ur;  ezz = B2*uz;  ett = (Q*ur)./rq;  grz = B2*ur + B1*uz;  dv = err + ezz + ett;
e = 0.5*rho*sum((Q*V).^2, 2) + 0.5*(lam*dv.^2 + 2*mu*(err.^2 + ezz.^2 + ett.^2) + mu*grz.^2);
xq = mesh.nodes(op.globalNodes, 1);  yq = mesh.nodes(op.globalNodes, 2);  Yc = opts.Yc*cR;
inR = yq < Yc & xq < -Yc;  inT = xq > -Yc & yq > Yc;  body = ~inR & ~inT;
out = struct('Rc', opts.Rc, 'ppw', opts.ppw, 'rEnd', opts.rEnd, 'conservation', E1/E0 - 1, 'qpVsMK', sum(wr.*e)/E1 - 1);
out.R = sum(wr(inR).*e(inR))/E0;  out.T = sum(wr(inT).*e(inT))/E0;  out.body = sum(wr(body).*e(body))/E0;
out.sum = out.R + out.T + out.body;
fprintf('wedge axi: Rc %g (k_R Rc %.0f), ppw %g, %d nodes, %d steps: R %.4f T %.4f body %.4f sum %.4f (E cons %.1e)\n', ...
        opts.Rc, k0*opts.Rc, opts.ppw, nn, nSteps, out.R, out.T, out.body, out.sum, out.conservation);

    function uu = packet(t)                                        % outgoing Rayleigh packet, amplitude ~ 1/sqrt(r)
        Ux = zeros(nn, 1);  Uy = Ux;
        for c = 1:20:numel(kk)
            kc = kk(c:min(c + 19, end));
            ph = exp(1i*(kc.*(X - opts.x0) - cR*kc*t));
            eq = exp(-qa*Y*kc);  es = exp(-sa*Y*kc);
            a = Ak(c:min(c + 19, end))*dk;
            Ux = Ux + real((ph.*(1i*(eq - 2*qa*sa/(sa^2 + 1)*es)))*a.');
            Uy = Uy + real((ph.*(-qa*(eq - 2/(sa^2 + 1)*es)))*a.');
        end
        g = sqrt(opts.Rc./Rn);  uu = [g.*Ux; g.*Uy];
    end

    function E = en(a, aPrev)
        aNext = 2*a - aPrev - dt^2*Minv.*(K*a);
        vv = (aNext - aPrev)/(2*dt);
        E = 0.5*sum(Mv.*vv.^2) + 0.5*a'*K*a;
    end
end
