function report = testSourceSampling
%TESTSOURCESAMPLING Tiny serial source tests; no kernels or transport runs.
% Run MATLAB with -singleCompThread -nodisplay -nojvm. This test restores
% caller path/RNG, uses <=17 particles per call, and never opens a pool.
%
%   References:
%     - Aki, K. & Richards, P.G. (2002), Quantitative Seismology, 2nd ed., University
%       Science Books (no DOI; ISBN 978-0-935702-96-5)
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
oldPath = path; oldRng = rng;
cleanup = onCleanup(@() restoreEnvironment(oldPath,oldRng));
factoryPath;
addpath(root,'-begin'); AddRTMCLib(root,false);
rng(1702,'twister');
report.baseline = testSourceContract(true);
report.checks = 0;
opts = struct('position',[1 2 3],'lambda',0,'numberParticles',4);
force = sourcePointForce([1 2 3],4000,2000,2500,opts);
moments = {eye(3),[0 1 0;1 0 0;0 0 0],diag([1 1 -2]), ...
    [2 .3 -.2;.3 -1 .4;-.2 .4 3],eye(3)+1e-12*[0 1 0;1 0 0;0 0 0], ...
    diag([1 1 1+eps])};
[n,w] = sphereRule;
for i = 1:numel(moments)
    M = moments{i}; before = rng;
    src = sourceMomentTensor(M,4000,2000,2500,opts);
    assert(isequal(before,rng), 'Constructor must not consume randomness.');
    same = sourceMomentTensor(M,4000,2000,2500,opts);
    assert(isequal([src.fP src.fS],[same.fP same.fS]));
    A = trace(M)^2; B = sum(M(:).^2);
    D = M-trace(M)*eye(3)/3;
    if i == 6
        % Exact deviator for the nearly isotropic diagonal reference.
        delta = M(3,3)-M(1,1);
        D = diag([-delta/3,-delta/3,2*delta/3]);
    end
    CP = A+2*B; CS = 3*sum(D(:).^2);
    closeTo(sum(w.*src.patternP(n)),4*pi*CP/15);
    % Relative check matters for the 1e-24 shear pattern of the near explosion.
    if CS > 0
        assert(abs(sum(w.*src.patternS(n))/(4*pi*CS/15)-1) < 1e-11);
        assert(abs((src.fS/src.fP)/(CS/CP*2^5)-1) < 1e-11);
    else
        assert(src.fP == 1 && src.fS == 0);
    end
    if i == 2 || i == 3, closeTo(src.fS/src.fP,48); end
    for mode = {'P','S'}
        if i == 1 && strcmp(mode{1},'S'), continue; end
        src.launchMode = mode{1}; % Dispatcher must honor edited public options.
        P = initializeParticle(3,3,false,src);
        checkParticles(P,3,opts.position);
        assert(all(P.p == strcmp(mode{1},'P')));
        if strcmp(mode{1},'S')
            a = P.dir*D-sum((P.dir*D).*P.dir,2).*P.dir;
            a = a./sqrt(sum(a.^2,2));
            assert(max(abs(abs(sum(a.*P.perp,2))-1)) < 1e-11);
        end
    end
end
pass('Exact moment fractions, deterministic angular integrals, conditional polarization');

before = rng;
big = sourceMomentTensor(1e250*moments{2},4000,2000,2500,opts);
small = sourceMomentTensor(1e-250*moments{2},4000,2000,2500,opts);
closeTo(big.fS/big.fP,48); closeTo(small.fS/small.fP,48);
fault = sourceMomentTensor([0 90 0 1],4000,2000,2500,opts);
closeTo(fault.fS/fault.fP,48);
% Aki & Richards Box 4.4, strike 30, dip 60, rake 45 (x north, y east, z down).
ar = sourceMomentTensor([30 60 45 1],4000,2000,2500,opts);
reference = [-.68336 .57141 -.12941;.57141 .07102 -.48296;-.12941 -.48296 .61237];
assert(max(abs(ar.M(:)-reference(:)))<1e-4);
rot = [0 -1 0;1 0 0;0 0 1];
rotated = sourceMomentTensor(rot*moments{4}*rot',4000,2000,2500,opts);
reference = sourceMomentTensor(moments{4},4000,2000,2500,opts);
closeTo(rotated.fP,reference.fP);
assert(isequal(before,rng));
pass('Amplitude/rotation invariance and fault parameters without RNG consumption');

for mode = {'P','S'}
    force.launchMode = mode{1};
    P = initializeParticle(3,3,false,force);
    checkParticles(P,3,opts.position);
    assert(all(P.p == strcmp(mode{1},'P')));
    if strcmp(mode{1},'S')
        a = force.f_hat-(P.dir*force.f_hat').*P.dir;
        a = a./sqrt(sum(a.^2,2));
        assert(max(abs(abs(sum(a.*P.perp,2))-1)) < 1e-12);
    end
end
P = initializeParticle(0,3,false,force);
checkParticles(P,0,opts.position);
P = small.sampleParticles(0); checkParticles(P,0,opts.position);
force.launchMode = 'mixed';
P = initializeParticle(1,3,false,force); checkParticles(P,1,opts.position);
pass('Force conditional polarization, zero and one-particle populations');

% Former independent rounding would give [1 1 1 -1] for two particles.
sources = {force,force,force,force};
fractions = [.26 .26 .26 .22];
for i = 1:4, sources{i}.fraction = fractions(i); end
P = initializeParticlesMultiSource(sources,2,3,false);
checkParticles(P,2,opts.position);
assert(isequal(P.sourceIdx,uint32([1;2])));
P = initializeParticlesMultiSource(sources,0,3,false);
checkParticles(P,0,opts.position);
assert(isequal(size(P.sourceIdx),[0 1]));
sources{1} = sourceMomentTensor(eye(3),4000,2000,2500,opts);
sources{1}.fraction = 1;
sources{2}.fraction = 0; sources{3}.fraction = 0; sources{4}.fraction = 0;
P = initializeParticlesMultiSource(sources,2,3,false);
assert(all(P.p) && all(P.sourceIdx == 1));
pass('Largest remainder allocation, zero fractions and mixed source types');

mustFail(@() sourcePointForce([0 0 0],4000,2000), 'Source:ZeroMechanism');
mustFail(@() sourcePointForce([1 NaN 0],4000,2000), '');
mustFail(@() sourcePointForce([1 0 0],2000,2000), 'Source:InvalidMedium');
mustFail(@() sourceMomentTensor(zeros(3),4000,2000), 'Source:ZeroMechanism');
mustFail(@() sourceMomentTensor([1 1 0;0 1 0;0 0 1],4000,2000), ...
    'Source:NonSymmetricMoment');
mustFail(@() sourceMomentTensor(ones(2),4000,2000), 'Source:InvalidMoment');
bad = opts; bad.launchMode = 'S';
mustFail(@() sourceMomentTensor(eye(3),4000,2000,2500,bad), 'Source:AbsentMode');
bad.launchMode = 'other';
mustFail(@() sourcePointForce([1 0 0],4000,2000,2500,bad), 'Source:InvalidLaunchMode');
bad = opts; bad.position = [1 2];
mustFail(@() sourcePointForce([1 0 0],4000,2000,2500,bad), '');
bad = opts; bad.lambda = -1;
mustFail(@() sourcePointForce([1 0 0],4000,2000,2500,bad), '');
bad = opts; bad.numberParticles = 1.5;
mustFail(@() sourcePointForce([1 0 0],4000,2000,2500,bad), '');
bad = opts; bad.halfspace = [3 0 1];
mustFail(@() sourcePointForce([1 0 0],4000,2000,2500,bad), 'Source:UnsupportedHalfspace');
mustFail(@() initializeParticle(2,2,false,force), 'Source:UnsupportedGeometry');
mustFail(@() initializeParticle(2,3,true,force), 'Source:UnsupportedGeometry');
mustFail(@() force.sampleParticles(-1), '');
for value = [-1 NaN Inf]
    badSource = force; badSource.fraction = value;
    mustFail(@() initializeParticlesMultiSource({badSource},2,3,false), '');
end
badSource.fraction = 0;
mustFail(@() initializeParticlesMultiSource({badSource},2,3,false), 'Source:ZeroFractions');
pass('Invalid mechanisms, options, geometry, counts and fractions rejected');

% Fail before any histogram/scattering work. No successful transport call:
% legacy prepareSigmaOne allocates 1e6 angles per channel even for tiny N.
mat = MaterialClass;
mat.acoustics = false; mat.vp = 4001; mat.vs = 2000; mat.rho = 2500;
geometry = struct('dimension',3);
mustFail(@() radiativeTransfer(geometry,force,mat,struct), 'Source:MaterialMismatch');
mat.vp = 4000; mat.rho = 2501;
mustFail(@() radiativeTransfer(geometry,{force},mat,struct), 'Source:MaterialMismatch');
assert(isempty(mat.sigma), 'Material setup must not run for invalid sources.');
pass('Public solver rejects source/material mismatches before kernel preparation');
report.transportExecuted = false;
fprintf('testSourceSampling: %d check groups PASS; no kernels or transport runs.\n',report.checks);

    function pass(name)
        report.checks = report.checks+1;
        fprintf('  PASS: %s\n',name);
    end
end

function checkParticles(P,N,position)
assert(P.N == N && P.d == 3);
assert(isequal(size(P.x),[N 3]) && isequal(size(P.dir),[N 3]));
assert(isequal(size(P.perp),[N 3]) && isequal(size(P.p),[N 1]));
assert(all(isfinite([P.x(:);P.dir(:);P.perp(:)])));
assert(isequal(P.x,repmat(position,N,1)));
assert(isequal(P.dir0,P.dir) && all(P.alive) && all(P.t == 0));
if N == 0, return; end
assert(max(abs(sum(P.dir.^2,2)-1)) < 1e-12);
assert(max(abs(sum(P.perp.^2,2)-1)) < 1e-12);
assert(max(abs(sum(P.dir.*P.perp,2))) < 1e-12);
end

function closeTo(a,b)
assert(abs(a-b) < 1e-12*max(1,abs(b)));
end

function [n,w] = sphereRule
mu = [-sqrt(3/5);0;sqrt(3/5)]; wm = [5/9;8/9;5/9];
[phi,z] = meshgrid((0:7)*2*pi/8,mu);
n = [sqrt(1-z(:).^2).*cos(phi(:)),sqrt(1-z(:).^2).*sin(phi(:)),z(:)];
w = repmat(wm,8,1)*2*pi/8;
end

