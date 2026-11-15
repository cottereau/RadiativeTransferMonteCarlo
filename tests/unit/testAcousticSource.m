function testAcousticSource
%TESTACOUSTICSOURCE Self-check of sourceAcoustic and its use in transport.
% Energies vs closed form, force-only = elastic P, monopole isotropy,
% cardioid hemisphere fraction, zero-scattering and random-medium runs,
% band composition, and the expected errors. Run with the repository on the path.
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root,'-begin'); AddRTMCLib(root,false);
fprintf('testAcousticSource:\n');
oldRng = rng; cleanup = onCleanup(@()rng(oldRng)); %#ok<NASGU>
rng(7,'twister');
c = 1500; rho = 1000; Q = 2e-3; F = [0 0 3];
wave = sourceTimeFunction('ricker',struct('f0',10,'delay',0.15));

%% 1. Radiated energy: closed form and frequency quadrature
src = sourceAcoustic(Q,F,c,rho,struct('lambda',0));
spec = sourceEnergySpectrum(src,wave);
I1 = wave.derivativeEnergy(1);
exact = (rho*Q^2/(4*pi*c)+norm(F)^2/(12*pi*rho*c^3))*I1;
assert(abs(spec.energy(1)/exact-1)<1e-12 && spec.energy(2)==0, 'energy closed form');
bands = sourceFrequencyBands(spec);
assert(abs(sum(bands.energyP)/exact-1)<1e-5 && all(bands.energyS==0), 'energy quadrature');
fprintf('  energy = %.6e J (closed form %.6e), quadrature error %.1e\n', ...
    spec.energy(1),exact,abs(sum(bands.energyP)/exact-1));

%% 2. Force only = elastic point-force P injection with c_P = c
fa = sourceEnergySpectrum(sourceAcoustic(0,F,c,rho),wave);
fe = sourceEnergySpectrum(sourcePointForce(F,c,c/2,rho),wave);
assert(abs(fa.energy(1)/fe.energy(1)-1)<1e-12, 'force-only acoustic vs elastic P');
w = linspace(1,200,50);
assert(max(abs(fa.P(w)./fe.P(w)-1))<1e-12, 'force-only spectral density');
mono = sourceEnergySpectrum(sourceAcoustic(Q,[],c,rho),wave);
assert(abs(mono.energy(1)/(rho*Q^2/(4*pi*c)*I1)-1)<1e-12, 'monopole power rho*Qdot^2/(4 pi c)');
fprintf('  force only = elastic P (ratio %.15f); monopole = rho Qdot^2/(4 pi c)\n',fa.energy(1)/fe.energy(1));

%% 3. Monopole sampling is isotropic
N = 2e5;
P = sourceAcoustic(Q,[],c,rho,struct('lambda',0)).sampleParticles(N);
m = mean(P.dir); z2 = mean(P.dir(:,3).^2);
assert(all(abs(m)<5/sqrt(3*N)) && abs(z2-1/3)<5*sqrt(4/45/N), 'monopole isotropy');
assert(all(P.p) && max(abs(sum(P.dir.*P.perp,2)))<1e-12, 'mode and perp');
fprintf('  monopole: mean dir %s, <n_z^2> = %.4f (1/3)\n',mat2str(m,2),z2);

%% 4. Cardioid: rho c Q = |F|, force along +z gives 7/8 of the energy upwards
Qc = norm(F)/(rho*c);
sc = sourceAcoustic(Qc,F,c,rho,struct('lambda',0));
P = sc.sampleParticles(N);
up = mean(P.dir(:,3)>0); sd = sqrt(7/8*(1/8)/N);
assert(abs(up-7/8)<5*sd, 'cardioid hemisphere fraction');
n = [0 0 1; 0 0 -1; 1 0 0];
assert(max(abs(sc.pattern(n)-[4 0 1]'*norm(F)^2/rho))<1e-9, 'cardioid pattern');
% Opposite sign of Q flips the cardioid.
P = sourceAcoustic(-Qc,F,c,rho,struct('lambda',0)).sampleParticles(N);
assert(abs(mean(P.dir(:,3)>0)-1/8)<5*sd, 'cardioid sign');
fprintf('  cardioid: upper fraction %.4f (7/8), flipped with -Q\n',up);

%% 5. Transport: zero scattering keeps the cardioid; scattering conserves energy
geometry = struct('dimension',3,'frame','spherical');
observation = struct('x',[0 1e4],'y',[-pi pi],'z',[-pi/2 0 pi/2], ...
    'directions',[0 pi],'time',[0 0.5 1]);
Nt = 2e4; sc.numberParticles = Nt;
solver = struct('packetSize',Nt,'scatteringAngleNodes',2000);
r = radiativeTransfer(geometry,sc,acousticMaterial(10,c,rho,[0 0]),observation,solver);
cellE = squeeze(r.energyDensity(1,:,end)).*r.cellMeasure(1,:);
assert(isequal(r.modeLabels,{'A'}) && abs(sum(cellE)-1)<1e-12, 'unit energy, one mode');
assert(abs(cellE(2)-7/8)<5*sqrt(7/64/Nt), 'cardioid after zero-scattering transport');
rs = radiativeTransfer(geometry,sc,acousticMaterial(10,c,rho,[.1 .1]),observation,solver);
assert(max(abs(rs.aliveEnergy-1))<1e-12, 'energy conservation with scattering');
cellS = squeeze(rs.energyDensity(1,:,end)).*rs.cellMeasure(1,:);
fprintf('  transport: upper fraction %.4f (no scattering), %.4f (scattering, t = 1 s)\n', ...
    cellE(2),cellS(2));
assert(cellS(2)<cellE(2), 'scattering redistributes the cardioid');

%% 6. Band composition with acoustic responses
nodes = [8 12];
resp = cell(2,2);
for k = 1:2
    resp{k,1} = radiativeTransfer(geometry,sc,acousticMaterial(nodes(k),c,rho,[.1 .1]), ...
        observation,solver);
end
lumped = struct('energyP',[0.4;0.6]*spec.energy(1),'energyS',[0;0],'eventTime',0);
out = composeSourceBands(lumped,resp);
assert(abs(out.aliveEnergy(end,1)/spec.energy(1)-1)<1e-12, 'composed energy');
fprintf('  composition: total %.6e J (radiated %.6e J)\n',out.aliveEnergy(end,1),spec.energy(1));

%% 6b. Broadband driver: lumped response nodes, two batches
specN = sourceEnergySpectrum(sc,wave);
driver = struct('responseFrequencies',nodes,'solverOptions',solver,'batches',2, ...
    'maxRuns',4,'maxTotalParticles',4*Nt);
bb = radiativeTransferBroadband(geometry,specN,@(f) acousticMaterial(f,c,rho,[.1 .1]), ...
    observation,driver);
radiated = sum(bb.bands.energyP);
assert(isequal(bb.modeLabels,{'A'}) && bb.runCount==4 && all(bb.responseBands.energyS==0), 'broadband acoustic runs');
assert(abs(sum(bb.responseBands.energyP)/radiated-1)<1e-12, 'lumping conserves energy');
assert(abs(bb.aliveEnergy(end,1)/radiated-1)<1e-12, 'broadband energy');
assert(~isempty(bb.mcStandardError.energyDensity) && strcmp(bb.transportModel,'acoustic scalar Born scattering'), ...
    'broadband standard error and model label');
upE = bb.energyDensity(1,2,end)*bb.cellMeasure(1,2)/radiated;
assert(upE>0.5 && upE<7/8, 'broadband cardioid relaxes towards isotropy');
expectError(@() radiativeTransferBroadband(geometry,specN,@(f) elasticMaterial(f,c,rho), ...
    observation,driver),'Source:MaterialMismatch');
fprintf('  broadband: %d runs, total %.6e J (radiated %.6e J), upper fraction %.4f\n', ...
    bb.runCount,bb.aliveEnergy(end,1),radiated,upE);

%% 7. Expected errors
expectError(@() sourceAcoustic(0,[0 0 0],c,rho),'Source:ZeroMechanism');
expectError(@() sourceAcoustic(Q,[],c,rho,struct('launchMode','S')),'Source:AbsentMode');
expectError(@() radiativeTransfer(geometry,sc,elasticMaterial(10,c,rho),observation,solver), ...
    'Source:UnsupportedGeometry');
expectError(@() radiativeTransfer(geometry,sc,acousticMaterial(10,2*c,rho,[0 0]), ...
    observation,solver),'Source:MaterialMismatch');
fprintf('  errors: zero source, S launch, elastic medium, speed mismatch\n');
fprintf('testAcousticSource: all checks passed\n');
end

function mat = acousticMaterial(fHz,c,rho,cv)
mat = MaterialClass; mat.acoustics = true; mat.d = 3;
mat.v = c; mat.rho = rho; mat.Frequency = fHz;
mat.CorrelationLength = 50; mat.SpectralLaw = 'exp';
mat.coefficients_of_variation = cv; mat.correlation_coefficients = 0;
mat.timeSteps = 1; mat.Q = Inf;
mat.CalcSigma;
end

function mat = elasticMaterial(fHz,c,rho)
mat = MaterialClass; mat.acoustics = false; mat.d = 3;
mat.vp = c; mat.vs = c/2; mat.rho = rho; mat.Frequency = fHz;
end

function expectError(f,id)
try
    f();
catch err
    assert(strcmp(err.identifier,id),'expected %s, got %s: %s',id,err.identifier,err.message);
    return
end
error('testAcousticSource:NoError','expected error %s',id);
end
