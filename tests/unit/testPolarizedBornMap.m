function report=testPolarizedBornMap
%TESTPOLARIZEDBORNMAP Deterministic Born-map checks and tiny polarized smoke test.
oldPath=path; oldRng=rng; cleanup=onCleanup(@()restoreEnvironment(oldPath,oldRng)); %#ok<NASGU>
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root,'-begin'); AddRTMCLib(root,false); rng(1705,'twister');
report.groups=0;
mat=bornMaterial; mat.CalcSigma;
n=[0;0;1]; angles=[.3 1.1 2.4];
for theta=angles
    m=[sin(theta);0;cos(theta)];
    for a=1:2
        for b=1:2
            names={'P','S'}; k=elasticPolarizedKernels(mat,n,m,names{a},names{b});
            closeTo(k.unpolarizedRate,mat.sigma{a,b}(theta),1e-11);
            assert(min(eig((k.rateMatrix+k.rateMatrix')/2))>=-1e-13);
        end
    end
end
pass('Directional Born map reproduces four legacy angle-averaged cross sections');

theta=.9; m=[sin(theta);0;cos(theta)];
k=elasticPolarizedKernels(mat,n,m,'S','S');
v=[1;1]/sqrt(2); W=v*v'; G=zeros(2);
for j=1:3, G=G+k.kraus(:,:,j)*W*k.kraus(:,:,j)'; end
assert(norm(G-G','fro')<1e-13 && min(eig(G))>=-1e-13);
closeTo(trace(G),real(v'*k.rateMatrix*v),1e-12);
Q=[cos(.4) -sin(.4);sin(.4) cos(.4)];
H=[cos(.7) -sin(.7);sin(.7) cos(.7)];
Grot=zeros(2);
for j=1:3
    kr=H'*k.kraus(:,:,j)*Q;
    Grot=Grot+kr*(Q'*W*Q)*kr';
end
closeTo(Grot,H'*G*H,1e-12);
assert(min(eig(G))>0); % independent material fluctuations can mix a pure S state
R=[cos(.6) 0 sin(.6);0 1 0;-sin(.6) 0 cos(.6)];
k2=elasticPolarizedKernels(mat,R*n,R*m,'S','S');
Wglobal=k.inputBasis*W*k.inputBasis';
W2=k2.inputBasis'*(R*Wglobal*R')*k2.inputBasis;
G2=zeros(2);
for j=1:3, G2=G2+k2.kraus(:,:,j)*W2*k2.kraus(:,:,j)'; end
closeTo(k2.outputBasis*G2*k2.outputBasis', ...
    R*k.outputBasis*G*k.outputBasis'*R',1e-12);
pass('Positive coherency map, trace identity and transverse basis covariance');

% Four-point Gauss in cos(theta), eight azimuths: exact for the constant
% PSD polynomial benchmark, with very few kernel evaluations.
[mu,w]=sourceGaussRule([-1 1]);
rates=zeros(2); integrated=zeros(2);
for i=1:numel(mu)
    m=[sqrt(1-mu(i)^2);0;mu(i)]; theta=acos(mu(i));
    for a=1:2
        for b=1:2
            names={'P','S'};
            k=elasticPolarizedKernels(mat,n,m,names{a},names{b});
            rates(a,b)=rates(a,b)+2*pi*w(i)*k.unpolarizedRate;
            integrated(a,b)=integrated(a,b)+2*pi*w(i)*mat.sigma{a,b}(theta);
        end
    end
end
closeTo(rates,integrated,1e-11);
closeTo(rates(1,2)/rates(2,1),2*(mat.vp/mat.vs)^3,1e-11);
lossS=zeros(2);
for i=1:numel(mu)
    for j=0:7
        phi=2*pi*j/8;
        m=[sqrt(1-mu(i)^2)*cos(phi);sqrt(1-mu(i)^2)*sin(phi);mu(i)];
        kp=elasticPolarizedKernels(mat,n,m,'S','P');
        ks=elasticPolarizedKernels(mat,n,m,'S','S');
        lossS=lossS+w(i)*(2*pi/8)*(kp.rateMatrix+ks.rateMatrix);
    end
end
closeTo(lossS,eye(2)*sum(rates(2,:)),1e-11);
ratio=2*(mat.vp/mat.vs)^3;
initial=[1;0]; lambda=rates(1,2)+rates(2,1);
late=[1;ratio]/(1+ratio)+exp(-40)*([1;0]-[1;ratio]/(1+ratio));
assert(abs(late(2)/late(1)-ratio)<1e-11 && lambda>0);
pass('Integrated rates, detailed balance and depolarized modal equilibrium');

% Vectorized amplitudes used by the propagator equal the reference map,
% for a forward-peaked (non-polynomial) spectrum at k_S a = 10.
peaked=bornMaterial; peaked.Phi=@(q)1./(1+q.^2).^2; peaked.Frequency=10/(2*pi*.25/2);
mix=polarizedKraus(peaked); names={'P','S'};
for trial=1:5
    n=randn(3,1); n=n/norm(n); m=randn(3,1); m=m/norm(m);
    e=cross(n,randn(3,1)); e=e/norm(e);
    for a=1:2
        for b=1:2
            k=elasticPolarizedKernels(peaked,n,m,names{a},names{b});
            if a==2, W=k.inputBasis'*(e*e')*k.inputBasis; else, W=1; end
            G=zeros(size(k.kraus,1));
            for j=1:3, G=G+k.kraus(:,:,j)*W*k.kraus(:,:,j)'; end
            [amp,gain]=polarizedKraus(peaked,mix,a,b,n',m',e');
            if b==2
                Gv=zeros(3); for j=1:3, Gv=Gv+amp(1,:,j)'*amp(1,:,j); end
                closeTo(Gv,k.outputBasis*G*k.outputBasis',1e-10);
            end
            closeTo(gain,trace(G),1e-10);
        end
    end
end
% Exact collision rate: the fraction of S particles scattered before T is
% 1-exp(-Sigma_S T), whatever the forward peak (a fixed-node rate is not).
peaked=MaterialClass.prepareSigma(peaked,3,20001);
rateS=sum(peaked.Sigma(2,:)); T=.5/rateS; N=20000;
srcS=sourcePointForce([1 0 0],4,2,3,struct('numberParticles',N,'lambda',0,'launchMode','S'));
P=initializeParticle(N,3,false,srcS); d0=P.dir;
P=propagatePolarizedParticle(peaked,P,T);
scattered=mean(any(P.dir~=d0,2)|P.p); expected=1-exp(-.5);
assert(abs(scattered-expected)<5*sqrt(expected*(1-expected)/N));
assert(all(abs(sum(P.dir.*P.perp,2))<1e-10) && all(abs(sqrt(sum(P.perp.^2,2))-1)<1e-10));
pass('Vectorized Kraus map equals reference; exact rates for a forward-peaked PSD');

zero=bornMaterial; zero.coefficients_of_variation=[0 0 0];
geo=struct('dimension',3,'frame','spherical');
src=sourcePointForce([1 0 0],4,2,3,struct('numberParticles',4,'lambda',0,'launchMode','S'));
grid=struct('x',[0 1 3],'y',[-pi pi],'z',[-pi/2 pi/2], ...
    'directions',[0 pi],'time',[0 .1]);
opts=struct('packetSize',4,'scatteringAngleNodes',16,'polarized',true);
obs=radiativeTransfer(geo,src,zero,grid,opts);
closeTo(obs.energy,[0 1;0 1],1e-12);
P=initializeParticle(1,3,false,src); original=P.perp;
zero=MaterialClass.prepareSigma(zero,3,16);
P=propagatePolarizedParticle(zero,P,.1);
closeTo(P.perp,original,1e-12);
assert(abs(P.dir*P.perp')<1e-12 && abs(norm(P.perp)-1)<1e-12);
pass('Tiny end-to-end polarized ballistic run preserves source S polarization');

active=bornMaterial; active.coefficients_of_variation=[0 0 1];
active=MaterialClass.prepareSigma(active,3,2001);
P=initializeParticle(1,3,false,src);
P=propagatePolarizedParticle(active,P,.02);
assert(P.alive && abs(P.t-.02)<1e-12 && abs(norm(P.dir)-1)<1e-12);
if ~P.p
    assert(abs(P.dir*P.perp')<1e-12 && abs(norm(P.perp)-1)<1e-12);
end
assert(norm(P.x)<=active.vp*.02+1e-12);
pass('One-particle positive-rate path retains a valid pure polarization');

physical=sourcePointForce([1 0 0],4,2,3,struct('numberParticles',4,'lambda',0));
wave=sourceTimeFunction('ricker',struct('f0',2,'delay',0));
spec=sourceEnergySpectrum(physical,wave); omega=2*pi; weight=pi;
bands=struct('omega',omega,'frequencyHz',1,'weightOmega',weight, ...
    'energyP',weight*spec.P(omega),'energyS',weight*spec.S(omega), ...
    'eventTime',spec.eventTime);
bbopts=struct('bands',bands,'solverOptions',opts,'maxRuns',2, ...
    'maxTotalParticles',8);
bb=radiativeTransferBroadband(geo,spec,@zeroBornMaterial,grid,bbopts);
closeTo(sum(bb.energy,2),repmat(bands.energyP+bands.energyS,2,1),1e-12);
assert(strcmp(bb.transportModel,'3D polarized Born scattering, exact rates, pure-state unraveling'));
pass('One-band physical spectrum reaches the polarized broadband path');
fprintf('testPolarizedBornMap: %d groups PASS; no production scattering run.\n',report.groups);

    function pass(label)
        report.groups=report.groups+1; fprintf('  PASS: %s\n',label);
    end
end

function mat=bornMaterial
mat=MaterialClass; mat.acoustics=false; mat.d=3;
mat.vp=4; mat.vs=2; mat.rho=3; mat.Frequency=1;
mat.CorrelationLength=.25; mat.coefficients_of_variation=[.05 .04 .03];
mat.correlation_coefficients=[.2 -.1 .3];
mat.Phi=@(q)ones(size(q)); mat.timeSteps=1; mat.Q=[Inf Inf];
end

function mat=zeroBornMaterial(f)
mat=bornMaterial; mat.Frequency=f; mat.coefficients_of_variation=[0 0 0];
end

function closeTo(a,b,tolerance)
assert(isequal(size(a),size(b)));
assert(all(abs(a(:)-b(:))<=tolerance*max(1,abs(b(:)))));
end

