function report = testSourceUnitEnergy
%TESTSOURCEUNITENERGY Tiny serial unit-energy/event tests using synthetic kernels.
% At most 34 particles, 3 observation times, and 16 angular nodes per channel.
% No Born/PSD construction, production simulation, parallelism or large suite.
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); oldPath = path; oldRng = rng;
cleanup = onCleanup(@() restoreEnvironment(oldPath,oldRng));
factoryPath; addpath(root,'-begin'); AddRTMCLib(root,false); rng(1703,'twister');
report.groups = 0;
geo = struct('dimension',3,'frame','spherical');
src = sourcePointForce([0 0 1],4,2,3,struct('numberParticles',17,'lambda',0));
grid = struct('x',[0 .1 .9 1.1 1.9 2.1 2.9 3.1 4.1], ...
    'y',[-pi pi],'z',[-pi/2 pi/2],'directions',[0 pi],'time',[0 .25 .75]);
opts = struct('eventTime',0,'packetSize',17,'scatteringAngleNodes',16);
for method = 0:1
    mat = elasticMaterial; mat.timeSteps = method;
    obs = radiativeTransfer(geo,src,mat,grid,opts);
    closeTo(obs.energy,repmat([1 16]/17,3,1));
    assert(isequal(obs.t,grid.time)); checkIntegral(obs);
    closeTo(obs.cellMeasure,4*pi/3*diff(grid.x.^3)');
    counts = obs.energyDensity.*obs.cellMeasure;
    closeTo(counts(1,1,1,1),1/17); closeTo(counts(1,1,1,2),16/17);
    closeTo(counts(3,1,2,1),1/17); closeTo(counts(2,1,2,2),16/17);
    closeTo(counts(7,1,3,1),1/17); closeTo(counts(4,1,3,2),16/17);
    assert(all(isinf(mat.meanFreeTime)) && mat.P2P==1 && mat.S2S==1);
    assert(isequal(size(mat.transportMeanFreeTime),[2 1]));
end
reference = obs;
pass('Initial snapshot, exact irregular times, ballistic P/S radii and shell normalization');

opts.eventTime = 2; delayed = grid; delayed.time = [1.9 2 2.25];
obs = radiativeTransfer(geo,src,elasticMaterial,delayed,opts);
closeTo(obs.energy,[0 0;1 16;1 16]/17);
closeTo(obs.emittedEnergy,[0;1;1]); checkIntegral(obs);
delayed.time = grid.time+2;
obs = radiativeTransfer(geo,src,elasticMaterial,delayed,opts);
closeTo(obs.energyDensity,reference.energyDensity);
single = grid; single.time = .25;
opts.eventTime = 0;
obs = radiativeTransfer(geo,src,elasticMaterial,single,opts);
assert(obs.Nt==1 && isequal(size(obs.energy),[1 2]) && obs.t==.25);
closeTo(obs.energy,[1 16]/17);
% Deliberately unusable kernels must not be touched before/at emission.
mat = elasticMaterial; mat.sigma = repmat({@forbiddenKernel},2,2);
single.time = -1;
obs = radiativeTransfer(geo,src,mat,single,opts);
assert(~obs.scatteringPrepared && all(obs.energy(:)==0));
single.time = 0;
obs = radiativeTransfer(geo,src,mat,single,opts);
assert(~obs.scatteringPrepared); closeTo(obs.energy,[1 16]/17);
pass('Pre-event zeros, time translation, first requested time and no unnecessary setup');

opts.packetSize = 1;
obs = radiativeTransfer(geo,src,elasticMaterial,grid,opts);
closeTo(obs.energy,reference.energy); closeTo(obs.launchModeFraction,[1 16]/17);
src2 = src; src2.numberParticles = 34; opts.packetSize = 3;
obs = radiativeTransfer(geo,src2,elasticMaterial,grid,opts);
closeTo(obs.energy,reference.energy);
ex = sourceMomentTensor(eye(3),4,2,3,struct('numberParticles',17,'lambda',0));
src.fraction = .5; ex.fraction = .5;
obs = radiativeTransfer(geo,{src,ex},elasticMaterial,grid,opts);
% src gets 9 particles: 9/17 P is randomized-rounded to 0 or 1.
assert(any(abs(obs.energy(1,1)-[8 9]/17)<1e-12)); closeTo(sum(obs.energy,2),ones(3,1));
closeTo(obs.energy,repmat(obs.energy(1,:),3,1));
for launch = {'P','S'}
    conditional = src; conditional.launchMode = launch{1}; conditional.numberParticles = 4;
    obs = radiativeTransfer(geo,conditional,elasticMaterial,grid,opts);
    target = [strcmp(launch{1},'P'),strcmp(launch{1},'S')];
    closeTo(obs.energy,repmat(target,3,1));
end
pass('Global source/mode allocation and normalization independent of packet size/count');

smallGrid = grid; smallGrid.x = [0 .1];
obs = radiativeTransfer(geo,src,elasticMaterial,smallGrid,opts);
closeTo(sum(obs.energy,2),[1;0;0]); closeTo(sum(obs.aliveEnergy,2),ones(3,1));
closeTo(obs.outsideObservationEnergy,[0;1;1]);
directionGrid = grid; directionGrid.directions = [0 pi/2 pi];
obs = radiativeTransfer(geo,src,elasticMaterial,directionGrid,opts);
checkIntegral(obs);
assert(all(reshape(obs.energyDensity(:,1,:,:),[],1)==0));
% The outgoing angle is zero for directions along x/y too, not just +z.
directionGrid.time = 0;
[~,~,bins,axes,vals] = initializeObservation(geo,false,directionGrid,2);
e = observeTime(geo,false,[1 0 0;0 2 0],true(2,1), ...
    [1 0 0;0 1 0],bins,axes,vals,true(2,1));
assert(sum(e(:,1,1,1))==0 && sum(e(:,2,1,1))==2);
cart = struct('dimension',3,'frame','cartesian');
box = struct('x',[-2 0 2],'y',[-3 0 3],'z',[-4 4],'directions',[0 pi],'time',0);
obs = radiativeTransfer(cart,ex,elasticMaterial,box,opts);
closeTo(obs.cellMeasure,48*ones(2)); checkIntegral(obs);
box.y = [-Inf Inf]; box.z = [-Inf Inf];
obs = radiativeTransfer(cart,ex,elasticMaterial,box,opts);
closeTo(obs.cellMeasure,[2;2]); assert(isequal(obs.integratedSpatialAxes,[2 3])); checkIntegral(obs);
cyl = struct('dimension',3,'frame','cylindrical');
box.x = [0 1 2]; box.y = [-pi pi]; box.z = [-1 0 1];
obs = radiativeTransfer(cyl,ex,elasticMaterial,box,opts);
closeTo(obs.cellMeasure,pi*[1 1;3 3]); checkIntegral(obs);
pass('Captured versus surviving energy, directional measure, Cartesian/cylindrical/marginal volumes');

acoustic = MaterialClass; acoustic.acoustics = true; acoustic.v = 3;
acoustic.Frequency = 2; acoustic.Q = 10; acoustic.timeSteps = 1;
acoustic.sigma = {@(theta) zeros(size(theta))};
generic = struct('type','point','position',[0 0 0],'lambda',0,'numberParticles',4);
opts.eventTime = 2; delayed = grid; delayed.time = grid.time+2;
obs = radiativeTransfer(geo,generic,acoustic,delayed,opts);
closeTo(obs.energy,exp(-2*pi*2*grid.time(:)/10)); checkIntegral(obs);
closeTo(obs.aliveEnergy,obs.energy); assert(isnan(acoustic.g));   % no scattering: g undefined (testMaterialClassCover)
geo2 = struct('dimension',2,'frame','cartesian');
grid2 = struct('x',[-2 0 2],'y',[-2 2],'directions',[0 pi],'time',[0 .1 .2]);
acoustic.Q = Inf; opts.eventTime = 0;
obs = radiativeTransfer(geo2,generic,acoustic,grid2,opts);
closeTo(obs.energy,ones(3,1)); closeTo(obs.cellMeasure,[8;8]); checkIntegral(obs);
% A tiny positive synthetic kernel verifies the explicit angle-node cap.
[rate,first,cdf] = MaterialClass.prepareSigmaOne(@(x) ones(size(x))/(4*pi),3,16);
closeTo(rate,1); closeTo(first,0); assert(numel(cdf.GridVectors{1})<=16);
closeTo(cdf([0 1]),[0 pi]);
mat = elasticMaterial; mat.sigma{2,1} = @(x) ones(size(x))/(4*pi);
mat.sigma{2,2} = mat.sigma{2,1};
material = MaterialClass.prepareSigma(mat,3,16);
assert(isinf(material.meanFreeTime(1)) && material.P2P==1);
closeTo(material.meanFreeTime(2),.5); closeTo(material.S2S,.5);
opts.eventTime = 0; tiny = grid; tiny.time = [0 .01 .02];
conditional = src; conditional.numberParticles = 4; conditional.launchMode = 'S';
for method = 0:1
    mat.timeSteps = method;
    obs = radiativeTransfer(geo,conditional,mat,tiny,opts);
    closeTo(sum(obs.energy,2),ones(3,1)); checkIntegral(obs);
end
pass('Age-based acoustic attenuation, zero-rate channels and 16-node synthetic scattering');

bad = grid; bad.time = [0 .2 .1];
mustFail(@() radiativeTransfer(geo,src,elasticMaterial,bad,opts),'RTE:ObservationTimes');
bad.time = [0 0];
mustFail(@() radiativeTransfer(geo,src,elasticMaterial,bad,opts),'RTE:ObservationTimes');
bad = grid; bad.y = [-pi 0 pi]; bad.z = [-pi/2 0 pi/2];
mustFail(@() radiativeTransfer(geo,src,elasticMaterial,bad,opts),'RTE:ObservationDimensions');
bounded = geo; bounded.bnd = struct('dir',3,'val',0,'type','reflective');
mustFail(@() radiativeTransfer(bounded,src,elasticMaterial,grid,opts),'RTE:UnsupportedBoundary');
mat = elasticMaterial; mat.Q = 10;
mustFail(@() radiativeTransfer(geo,src,mat,grid,opts),'RTE:UnsupportedAttenuation');
pass('Invalid time grids/dimensions and unsupported large-step boundary/attenuation paths');
fprintf('testSourceUnitEnergy: %d groups PASS; only tiny synthetic-kernel trajectories.\n',report.groups);

    function pass(name)
        report.groups = report.groups+1; fprintf('  PASS: %s\n',name);
    end
end

function mat = elasticMaterial
mat = MaterialClass; mat.acoustics = false; mat.vp = 4; mat.vs = 2;
mat.rho = 3; mat.Frequency = 1; mat.Q = [Inf Inf]; mat.timeSteps = 1;
mat.sigma = repmat({@(theta) zeros(size(theta))},2,2);
end

function out = forbiddenKernel(~)
out = []; %#ok<NASGU> Output is intentionally unused: this sentinel always errors.
error('RTE:UnexpectedKernelSetup','Kernel setup must not run before or at the event.');
end

function checkIntegral(obs)
energy = reshape(sum(sum(obs.energyDensity.*obs.cellMeasure,1),2),size(obs.energy));
closeTo(energy,obs.energy);
end

function closeTo(a,b)
assert(isequal(size(a),size(b)));
assert(all(abs(a(:)-b(:))<=1e-11*max(1,abs(b(:)))), 'RTE:TestMismatch','Unit-energy/time mismatch.');
end

