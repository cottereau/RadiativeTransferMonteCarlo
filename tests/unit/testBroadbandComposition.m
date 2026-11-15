function report = testBroadbandComposition
%TESTBROADBANDCOMPOSITION Tiny serial broadband checks; no production kernels.
oldPath=path; oldRng=rng; cleanup=onCleanup(@()restoreEnvironment(oldPath,oldRng)); %#ok<NASGU>
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root,'-begin'); AddRTMCLib(root,false);
report.groups=0;
geo=struct('dimension',3,'frame','spherical');
grid=struct('x',[0 1 3],'y',[-pi pi],'z',[-pi/2 pi/2], ...
    'directions',[0 pi],'time',[.2 .3 .4]);
src=sourcePointForce([0 0 1],4,2,3,struct('numberParticles',4,'lambda',0));
wave=sourceTimeFunction('ricker',struct('f0',2,'delay',.3));
spec=sourceEnergySpectrum(src,wave);
bands=makeBands(spec,2*pi*[1;2],[pi;pi]);
opts=struct('bands',bands,'solverOptions',struct('packetSize',4, ...
    'scatteringAngleNodes',16),'maxRuns',4,'maxTotalParticles',16, ...
    'keepBandResponses',true,'seed',1704);
out=radiativeTransferBroadband(geo,spec,@newMaterial,grid,opts);
assert(out.runCount==4 && out.particleCount==16);
assert(isequal(size(out.bandResponses),[2 2]));
assert(numel(out.materialMetadata)==2);
assert(out.materialMetadata(1).frequencyHz==1 && out.materialMetadata(2).frequencyHz==2);
assert(all(out.energy(1,:)==0));
assert(max(abs(sum(out.energy(2:3,:),2)-bands.retainedTotalEnergy))<1e-12);
assert(max(abs(sum(out.aliveEnergy(2:3,:),2)-bands.retainedTotalEnergy))<1e-12);
assert(max(abs(out.emittedEnergy-[0;1;1]*bands.retainedTotalEnergy))<1e-12);
assert(strcmp(out.transportModel,'legacy scalar-scattering approximation'));
pass('Fresh per-frequency materials, physical energy budget and event timing');

one=makeBands(spec,bands.omega(1),bands.weightOmega(1));
opts.bands=one; opts.maxRuns=2; opts.maxTotalParticles=8;
single=radiativeTransferBroadband(geo,spec,@newMaterial,grid,opts);
exact=composeSourceBands(one,single.bandResponses);
closeTo(single.energy,exact.energy); closeTo(single.energyDensity,exact.energyDensity);
assert(all(single.materialMetadata(1).Sigma(:)==0));
pass('Single-band reduction and unchanged zero-scattering material rates');

twice=src; twice.F=2*src.F;
spec2=sourceEnergySpectrum(twice,wave);
opts.bands=makeBands(spec2,one.omega,one.weightOmega);
scaled=radiativeTransferBroadband(geo,spec2,@newMaterial,grid,opts);
closeTo(scaled.energy,4*single.energy);
closeTo(scaled.energyDensity,4*single.energyDensity);
pass('Quadratic source-amplitude scaling');

synthetic=cell(2,2); synthetic(1,:)=single.bandResponses(1,:);
synthetic(2,:)=single.bandResponses(1,:);
half=struct('energyP',[one.energyP;one.energyP]/2, ...
    'energyS',[one.energyS;one.energyS]/2,'eventTime',one.eventTime);
same=composeSourceBands(half,synthetic);
closeTo(same.energy,single.energy);
closeTo(same.energyDensity,single.energyDensity);
pass('Identical-response composition and exact synthetic grid refinement');

opts.bands=one; opts.batches=2; opts.maxRuns=4; opts.maxTotalParticles=16;
batch=radiativeTransferBroadband(geo,spec,@newMaterial,grid,opts);
closeTo(batch.energy,single.energy);
assert(all(batch.mcStandardError.energy(:)==0));
assert(all(batch.mcStandardError.energyDensity(:)==0));
assert(all(isfinite(batch.materialMetadata(1).seeds(:))));
pass('Independent batch seeds and Monte Carlo standard-error plumbing');

% Response nodes: 4 fine bands (1, 2, 2.5, 3 Hz) lumped by hat functions
% onto 1.5 and 3.5 Hz (1 Hz clamps). Energy is exactly conserved.
fine=makeBands(spec,2*pi*[1;2;2.5;3],pi*ones(4,1));
opts.bands=fine; opts.batches=1; opts.responseFrequencies=[1.5 3.5];
lumped=radiativeTransferBroadband(geo,spec,@newMaterial,grid,opts);
closeTo(lumped.responseBands.frequencyHz,[1.5;3.5]);
e=fine.energyP+fine.energyS;
closeTo(lumped.responseBands.energyP+lumped.responseBands.energyS, ...
    [e(1)+.75*e(2)+.5*e(3)+.25*e(4); .25*e(2)+.5*e(3)+.75*e(4)]);
closeTo(sum(lumped.energy(2:3,:),2),fine.retainedTotalEnergy*[1;1]);
assert(numel(lumped.materialMetadata)==2);
opts=rmfield(opts,'responseFrequencies');
pass('Response-node interpolation lumps band energy exactly');

opts.bands=one; opts.batches=2;
opts.maxRuns=3;
mustFail(@()radiativeTransferBroadband(geo,spec,@newMaterial,grid,opts),'Source:BroadbandBudget');
opts.maxRuns=4; opts.batches=1; opts.maxTotalParticles=8;
opts.bands=bands;
mustFail(@()radiativeTransferBroadband(geo,spec,@newMaterial,grid,opts),'Source:BroadbandBudget');
opts.maxTotalParticles=16;
mustFail(@()radiativeTransferBroadband(geo,spec,@(f)staleMaterial(f),grid,opts),'Source:MaterialFactory');
opts.bands=one;
mustFail(@()radiativeTransferBroadband(geo,spec,@wrongMaterial,grid,opts),'Source:MaterialMismatch');
pass('Work limits, stale-material and background mismatch rejection');
fprintf('testBroadbandComposition: %d groups PASS; maximum 4 particles/run, 16 angular nodes.\n',report.groups);

    function pass(label)
        report.groups=report.groups+1; fprintf('  PASS: %s\n',label);
    end
end

function bands=makeBands(spec,omega,weight)
omega=omega(:); weight=weight(:);
p=weight.*spec.P(omega); s=weight.*spec.S(omega);
bands=struct('omega',omega,'frequencyHz',omega/(2*pi), ...
    'weightOmega',weight,'energyP',p,'energyS',s, ...
    'eventTime',spec.eventTime,'retainedTotalEnergy',sum(p)+sum(s));
end

function mat=newMaterial(f)
mat=MaterialClass; mat.acoustics=false; mat.vp=4; mat.vs=2;
mat.rho=3; mat.Frequency=f; mat.Q=[Inf Inf]; mat.timeSteps=1;
mat.sigma=repmat({@(theta)zeros(size(theta))},2,2);
end

function mat=staleMaterial(~)
persistent same
if isempty(same), same=newMaterial(1); end
mat=same;
end

function mat=wrongMaterial(f)
mat=newMaterial(f); mat.vp=5;
end

function closeTo(a,b)
assert(isequal(size(a),size(b)));
assert(all(abs(a(:)-b(:))<=1e-11*max(1,abs(b(:)))));
end

