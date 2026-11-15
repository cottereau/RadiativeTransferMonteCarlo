function testRayleighModel
%TESTRAYLEIGHMODEL  Self-check for RayleighModel / propagateParticleRayleigh.
%   Asserts the published values of Xu et al. (2021, Section 4) and the
%   invariants of the random walk. Run it after any change to either file.
%
%   References:
%     - Xu, Z., Margerin, L. & Mikesell, T.D. (2021), Monte Carlo simulations of coupled
%       body- and Rayleigh-wave multiple scattering in elastic media, Geophys. J. Int. 228,
%       1213-1236. doi:10.1093/gji/ggab370

fprintf('testRayleighModel\n');
M = RayleighModel(5,3,1,0.5,0.2,1,10);

%% 1. Rayleigh velocity solves the secular equation
assert(abs(M.secular(M.cR)) < 1e-10,'cR does not solve the secular equation');
assert(abs(M.cR-2.7426) < 1e-3,'cR = %.4f, expected 2.7426',M.cR);
fprintf('  cR         %8.4f km/s\n',M.cR);

%% 2. Rayleigh mean free path (Xu et al.: 35.8 km)
assert(abs(M.lR-35.8) < 0.1,'l_R = %.2f km, expected 35.8',M.lR);
fprintf('  l_R        %8.2f km   tau_R %6.2f s\n',M.lR,M.tauR);

%% 3. reciprocity: int sigma_BR(z) v_B dz / (sigma_RB U_R) = pi v_B^3/(w cR UR)
vB = [M.alpha0 M.beta0 M.beta0];
recip = (M.FBR(end,:)/M.n).*vB./(M.sigRB*M.UR);
assert(all(abs(recip./M.ratioRB-1) < 1e-4), ...
    'body<->Rayleigh cross sections violate reciprocity');
fprintf('  reciprocity %s\n',sprintf('%.4f ',recip));

%% 4. theoretical equipartition ratios (Eq. 17-19)
assert(abs(M.ratioRB(1)-8.310) < 0.01,'E_R/E_P = %.3f',M.ratioRB(1));
assert(abs(M.ratioRB(2)-1.795) < 0.01,'E_R/E_Sv = %.3f',M.ratioRB(2));
assert(abs(M.ratioSvP-4.630) < 0.01,'E_Sv/E_P = %.3f',M.ratioSvP);

%% 5. Rayleigh -> body emission reproduces the kernel in depth and angle
zf  = linspace(0,M.zmax,20001).';
R1  = M.r1(zf).^2;  R2 = M.r2(zf).^2;
mug = linspace(-1,1,4001).';
Iz1 = trapz(zf,R1);      Iz2  = trapz(zf,R2);
Iz1z= trapz(zf,zf.*R1);  Iz2z = trapz(zf,zf.*R2);
for t = 1:3
    switch t
        case 1, A = M.cP*(1-mug.^2);        Bk = 2*M.cP*mug.^2;
        case 2, A = M.cS*mug.^2;            Bk = 2*M.cS*(1-mug.^2);
        case 3, A = M.cS*ones(size(mug));   Bk = zeros(size(mug));
    end
    Ia = trapz(mug,A);           Ib  = trapz(mug,Bk);
    Ia2= trapz(mug,mug.^2.*A);   Ib2 = trapz(mug,mug.^2.*Bk);
    tot  = Ia*Iz1 + Ib*Iz2;
    zbar = (Ia*Iz1z + Ib*Iz2z)/tot;
    m2   = (Ia2*Iz1 + Ib2*Iz2)/tot;
    [zmc,mmc] = emitShot(M,t);
    assert(abs(zmc/zbar-1) < 0.03,'R->%d: <z> = %.3f km, expected %.3f',t,zmc,zbar);
    assert(abs(mmc/m2-1)   < 0.03,'R->%d: <mu^2> = %.3f, expected %.3f',t,mmc,m2);
    fprintf('  R -> mode %d   <z> %.3f km (%.3f)   <mu^2> %.3f (%.3f)\n', ...
        t,zmc,zbar,mmc,m2);
end

%% 5b. the azimuth of the emission follows B.3-B.5, not a uniform draw
% Nothing else in this file can see this: every other check integrates over
% the azimuth, and so does the Xu benchmark. Without it, adding the azimuthal
% dependence would be untested.
%
% For a pdf cos^2(phi)/pi, <cos^2 phi> = 3/4; for sin^2(phi)/pi it is 1/4;
% uniform gives 1/2. The emission is a mixture of the r1^2 component (which
% carries the azimuth law) and the r2^2 component (uniform), with weights
% emitP1 and 1-emitP1.
for t = 1:3
    p1  = M.emitP1(t);
    switch M.emitAzi(t,1)
        case 1, c2comp1 = 3/4;     % cos^2(phi)
        case 2, c2comp1 = 1/4;     % sin^2(phi)
        otherwise, c2comp1 = 1/2;
    end
    expect = p1*c2comp1 + (1-p1)*0.5;
    [~,~,c2mc] = emitShot(M,t);
    assert(abs(c2mc-expect) < 0.01, ...
        'R->%d: <cos^2 phi> = %.4f, expected %.4f', t, c2mc, expect);
    fprintf('  R -> mode %d   <cos^2 phi> %.4f (%.4f)   [uniform would be 0.5000]\n', ...
        t, c2mc, expect);
end

%% 6. free surface: Snell, mode conversion limits, unit directions
Mf = M;                                  % switch every volume rate off
Mf.rateBB(:) = 0; Mf.rateBtot(:) = 0; Mf.cP = 0; Mf.cS = 0;
Mf.rateRB(:) = 0; Mf.rateRR = 0; Mf.rateRtot = 0;
frac = @(i,mode) surfaceShot(Mf,i,mode);

assert(frac(0,1)   == 0,'P at normal incidence must not convert');
assert(frac(89.99,1) < 0.02,'P at grazing incidence must barely convert');
assert(frac(60,2)  == 0,'Sv beyond the critical angle must not convert');
f45 = frac(45,1);
assert(f45 > 0.01 && f45 < 0.99,'P at 45 deg: conversion fraction %.3f',f45);
fprintf('  P->Sv at 45 deg  %.3f of the energy\n',f45);

[Pout,inc] = surfaceShot(Mf,30,1);
cv = Pout.mode == 2;
assert(any(cv),'no P->Sv conversion at 30 deg');
sj = sqrt(1-Pout.dir(cv,3).^2);
assert(max(abs(sj/M.beta0 - sind(inc)/M.alpha0)) < 1e-12,'Snell violated');
assert(all(Pout.dir(:,3) > 0),'reflected particles must travel downwards');
assert(max(abs(vecnorm(Pout.dir,2,2)-1)) < 1e-12,'directions not unit');

[Pm,~] = surfaceShot(Mf,30,1,'mirror');
assert(all(Pm.mode == 1),'the mirror FSBC must not convert modes');

%% 7. random-walk invariants over a short run
rng(7);
N = 2e4;
P.x = [zeros(N,2) ones(N,1)];
mu = 2*rand(N,1)-1; ph = 2*pi*rand(N,1); st = sqrt(1-mu.^2);
P.dir  = [st.*cos(ph) st.*sin(ph) mu];
P.mode = ones(N,1);
for it = 1:200
    P = propagateParticleRayleigh(M,P,0.1,'modeconv');
end
assert(numel(P.mode) == N,'particles lost');
assert(all(P.x(:,3) >= 0),'particles below the free surface');
assert(all(ismember(P.mode,1:4)),'invalid mode label');
R = P.mode == 4;
assert(all(P.x(R,3) == 0),'Rayleigh particles off the free surface');
assert(all(P.dir(R,3) == 0),'Rayleigh particles with a vertical component');
assert(max(abs(vecnorm(P.dir,2,2)-1)) < 1e-12,'directions not unit');
assert(any(R),'no Rayleigh waves generated in 20 s');
fprintf('  after 20 s: %.1f%% R, %.1f%% P, %.1f%% Sv, %.1f%% Sh\n', ...
    100*mean(R),100*mean(P.mode==1),100*mean(P.mode==2),100*mean(P.mode==3));

fprintf('all checks passed\n');
end

% -------------------------------------------------------------------------
function [zbar,mu2,c2phi] = emitShot(M,t)
% force every Rayleigh particle through the R -> mode t channel once
M.rateBB(:) = 0;  M.rateBtot(:) = 0;  M.cP = 0;  M.cS = 0;  M.rateRR = 0;
M.rateRB = zeros(1,3);  M.rateRB(t) = 1e3;  M.rateRtot = 1e3;
N = 2e5;
P.x = zeros(N,3);  P.dir = [ones(N,1) zeros(N,2)];  P.mode = 4*ones(N,1);
P = propagateParticleRayleigh(M,P,0.05,'mirror');
ok = P.mode == t;
zbar = mean(P.x(ok,3));
mu2  = mean(P.dir(ok,3).^2);
% azimuth measured from the incoming Rayleigh direction, which is +x here
phi   = atan2(P.dir(ok,2), P.dir(ok,1));
c2phi = mean(cos(phi).^2);
end

% -------------------------------------------------------------------------
function [P,inc] = surfaceShot(M,inc,mode,fsbc)
% shoot 2e4 particles upwards at incidence angle inc and reflect them once
if nargin < 4, fsbc = 'modeconv'; end
N = 2e4;
P.x    = [zeros(N,2) 0.01*ones(N,1)];
P.dir  = repmat([sind(inc) 0 -cosd(inc)],N,1);
P.mode = mode*ones(N,1);
P = propagateParticleRayleigh(M,P,0.02,fsbc);
if nargout < 2, P = mean(P.mode ~= mode); end
end
