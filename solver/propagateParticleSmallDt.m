function P = propagateParticleSmallDt(mat,P,T)
%PROPAGATEPARTICLESMALLDT  RTE random walk in small time steps, one material, unbounded.
%   P = propagateParticleSmallDt(mat,P,T) advances the particles to time T with scattering
%   (mat.meanFreeTime, mat.invcdf, mat.P2P/S2S) and, for elastic waves, intrinsic attenuation
%   (mat.Q at mat.Frequency, absorbed stochastically). No boundary and no interface: bounded
%   or multi-material domains go through propagateParticleMultiMaterial. Without scattering
%   and attenuation the exact free flight of propagateParticle is used.
%
%   See also PROPAGATEPARTICLEMULTIMATERIAL, PROPAGATEPARTICLE.

lossless = mat.acoustics || isempty(mat.Q) || all(isinf(mat.Q(:)));
if all(isinf(mat.meanFreeTime(:))) && lossless
    P = propagateParticle(mat,P,T);      % acoustic attenuation is applied by the solver
    return
end

T = T - mean(P.t);
if T <= 0, return; end
dt = min(0.01*min(mat.meanFreeTime(:)),T);   % 0.01: scattering events missed at a rate ~1e-5
Nt = ceil(T/dt);
dt = T/Nt;

mft = mat.meanFreeTime(:);  mft = mft([1 end]);      % [P S]
pScat = -expm1(-dt./mft);                            % at least one event in dt (Poisson)
pKill = [0 0];
if ~lossless
    if isempty(mat.Frequency)
        error(['A finite quality factor Q was provided, but mat.Frequency is empty. ', ...
               'Please define mat.Frequency before using Q-based attenuation.']);
    end
    Q = mat.Q(:).';  Q = Q([1 end]);                 % [QP QS]
    pKill = 1 - exp(-2*pi*mat.Frequency*dt./Q);
end
vel = [mat.vp mat.vs];

for i1 = 1:Nt
    alive = P.alive;
    if ~any(alive), break; end

    if any(pKill > 0)                                % intrinsic attenuation
        P.alive(alive & rand(P.N,1) < reshape(pKill(2 - P.p), [], 1)) = false;
        alive = P.alive;
        if ~any(alive), break; end
    end

    if mat.acoustics                                 % straight-line advance
        P.x(alive,:) = P.x(alive,:) + (vel(1)*dt).*P.dir(alive,:);
    else
        v = reshape(vel(2 - P.p(alive)), [], 1);
        P.x(alive,:) = P.x(alive,:) + (v*dt).*P.dir(alive,:);
    end

    p = alive & P.p;  s = alive & ~P.p;              % scattering
    scat = (p & rand(P.N,1) < pScat(1)) | (s & rand(P.N,1) < pScat(2));
    Nscat = nnz(scat);
    if Nscat == 0, continue; end
    if P.d == 2
        flip = rand(Nscat,1) < 0.5;
        P.perp(scat,:) = (1 - 2*flip).*P.perp(scat,:);
    else
        phi = 2*pi*rand(Nscat,1);
        P.perp(scat,:) = cos(phi).*P.perp(scat,:) + sin(phi).*cross(P.dir(scat,:),P.perp(scat,:));
    end
    theta = zeros(P.N,1);
    if mat.acoustics
        theta(scat) = mat.invcdf(rand(Nscat,1));
    else
        pS = scat & p;  sS = scat & s;
        P.p(pS & rand(P.N,1) > mat.P2P) = false;
        P.p(sS & rand(P.N,1) > mat.S2S) = true;
        u = rand(P.N,1);
        theta( P.p & pS) = mat.invcdf{1,1}(u( P.p & pS));
        theta(~P.p & pS) = mat.invcdf{1,2}(u(~P.p & pS));
        theta( P.p & sS) = mat.invcdf{2,1}(u( P.p & sS));
        theta(~P.p & sS) = mat.invcdf{2,2}(u(~P.p & sS));
    end
    dir = P.dir(scat,:);  th = theta(scat);
    P.dir(scat,:)  =  cos(th).*dir + sin(th).*P.perp(scat,:);
    P.dir(scat,:)  = P.dir(scat,:)./vecnorm(P.dir(scat,:),2,2);
    P.perp(scat,:) = -sin(th).*dir + cos(th).*P.perp(scat,:);
    P.perp(scat,:) = P.perp(scat,:)./vecnorm(P.perp(scat,:),2,2);
end

P.t = P.t + T;
end
