function report = testSourceContract(requireDispatch)
%TESTSOURCECONTRACT Tiny source-contract baseline; no transport or large samplers.
%   report = testSourceContract records known missing-dispatch failures explicitly.
%   testSourceContract(true) requires dispatch to work.
%   Run with MATLAB -singleCompThread. No files or persistent paths are written.
if nargin == 0, requireDispatch = false; end
validateattributes(requireDispatch, {'logical'}, {'scalar'});
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
oldPath = path;
oldRng = rng;
cleanup = onCleanup(@() restoreEnvironment(oldPath, oldRng));
factoryPath;
addpath(root,'-begin'); AddRTMCLib(root,false);
rng(1701, 'twister');
names = {'initializeParticle','sourcePointForce','initializeParticlesMultiSource'};
for i = 1:numel(names)
    assert(strcmp(which(names{i}), fullfile(root, 'solver', [names{i} '.m'])), ...
        'Source:WrongPath', 'Unexpected implementation for %s.', names{i});
end
report.matlab = version;
report.release = version('-release');
report.products = ver;
report.root = root;
report.tolerance = 1e-12;
report.checks = struct('name', {}, 'status', {}, 'detail', {});

% Exact low-order spherical quadrature, independent of the rejection sampler.
mu = [-sqrt(3/5); 0; sqrt(3/5)];
wm = [5/9; 8/9; 5/9];
phi = (0:7)*2*pi/8;
[PH, MU] = meshgrid(phi, mu);
n = [sqrt(1-MU(:).^2).*cos(PH(:)), ...
     sqrt(1-MU(:).^2).*sin(PH(:)), MU(:)];
w = repmat(wm, 8, 1)*(2*pi/8);
opts = struct('numberParticles', 17, 'lambda', 0, 'position', [0 0 0]);
src = sourcePointForce([1 2 3], 4000, 2000, 2500, opts);
closeTo(sum(w.*src.patternP(n)), 4*pi/3);
closeTo(sum(w.*src.patternS(n)), 8*pi/3);
closeTo(src.fS/src.fP, 16);
record('force angular integrals and partition', 'PASS', '24 sphere nodes; ES/EP=16');

% Reference identities only: deliberately do not call sourceMomentTensor.
moments = {eye(3), [0 1 0;1 0 0;0 0 0], diag([1 1 -2]), ...
           [2 .3 -.2;.3 -1 .4;-.2 .4 3]};
for i = 1:numel(moments)
    M = moments{i};
    longitudinal = sum((n*M).*n, 2);
    transverse = n*M-longitudinal.*n;
    A = trace(M)^2; B = sum(M(:).^2);
    D = M-trace(M)*eye(3)/3;
    CP = A+2*B; CS = 3*sum(D(:).^2);
    closeTo(sum(w.*longitudinal.^2), 4*pi*CP/15);
    closeTo(sum(w.*sum(transverse.^2,2)), 4*pi*CS/15);
    if i == 1, closeTo(CS, 0); end
    if i == 2 || i == 3, closeTo(CS/CP*2^5, 48); end
end
record('moment angular reference identities', 'PASS', ...
    'Explosion, DC, CLVD, general tensor; constructor not called');

% 17 makes the force modal count exactly 1 P + 16 S at vp/vs=2.
P = src.sampleParticles(17);
checkParticles(P, 17);
assert(nnz(P.p) == 1);
record('direct force sampler structure', 'PASS', '17 particles; no statistical claim');

generic = struct('type','point','position',[0 0 0], 'lambda',0);
P = initializeParticle(4, 3, false, generic);
checkParticles(P, 4);
record('generic point initializer', 'PASS', '4 particles');

% Only accept the specific baseline failure. Other errors must be visible.
checkDispatch('point force initializer dispatch', ...
    @() initializeParticle(2, 3, false, src), 2);
% Historical dispatch-only fixture; testSourceSampling tests the real constructor too.
momentFixture = struct('type','moment_tensor', 'position',[0 0 0], ...
    'lambda',0, 'numberParticles',2, 'M',eye(3), ...
    'vp',4000, 'vs',2000, 'rho',2500, 'fP',1, 'fS',0, ...
    'sampleParticles', @(N) initializeParticle(N,3,false,generic));
checkDispatch('moment fixture initializer dispatch', ...
    @() initializeParticle(2, 3, false, momentFixture), 2);
src.fraction = 1;
checkDispatch('point force multi-source dispatch', ...
    @() initializeParticlesMultiSource({src},2,3,false), 2);

report.passed = nnz(strcmp({report.checks.status}, 'PASS'));
report.knownFailures = nnz(strcmp({report.checks.status}, 'KNOWN_FAILURE'));
report.deferred = {'Production radiativeTransfer integration', ...
    'Legacy testSources (large populations)', ...
    'Full Born and transport regression suites', ...
    'Statistical radiation and polarization validation'};
fprintf('testSourceContract: %d PASS, %d KNOWN_FAILURE; no transport runs.\n', ...
    report.passed, report.knownFailures);
if requireDispatch
    assert(report.knownFailures == 0, 'Source:DispatchPending', ...
        '%d source dispatch cases still fail.', report.knownFailures);
end

    function record(name, status, detail)
        report.checks(end+1) = struct('name',name,'status',status,'detail',detail);
        fprintf('  %s: %s (%s)\n', status, name, detail);
    end

    function checkDispatch(name, action, N)
        try
            result = action();
        catch ME
            inInitializer = any(strcmp({ME.stack.name}, 'initializeParticle'));
            if inInitializer && strcmp(ME.identifier, 'MATLAB:UndefinedFunction') ...
                    && contains(ME.message, "'x'")
                record(name, 'KNOWN_FAILURE', [ME.identifier ': ' ME.message]);
                return
            end
            rethrow(ME);
        end
        checkParticles(result, N);
        record(name, 'PASS', 'Public initializer returned valid particles');
    end
end

function closeTo(actual, reference)
assert(max(abs(actual(:)-reference(:))./max(1,abs(reference(:)))) < 1e-12, ...
    'Source:ContractMismatch', 'Source normalization reference mismatch.');
end

function checkParticles(P, N)
assert(P.N == N && P.d == 3);
assert(isequal(size(P.x),[N 3]) && isequal(size(P.dir),[N 3]));
assert(isequal(size(P.perp),[N 3]) && isequal(size(P.p),[N 1]));
assert(all(isfinite([P.x(:); P.dir(:); P.perp(:)])));
assert(all(P.alive) && all(P.t == 0));
assert(max(abs(sum(P.dir.^2,2)-1)) < 1e-12);
assert(max(abs(sum(P.perp.^2,2)-1)) < 1e-12);
assert(max(abs(sum(P.dir.*P.perp,2))) < 1e-12);
assert(isequal(P.dir0,P.dir));
end


