function report = testSourceTimeFunction
%TESTSOURCETIMEFUNCTION Small deterministic waveform/spectral tests. No transport.
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); oldPath = path; oldRng = rng;
cleanup = onCleanup(@() restoreEnvironment(oldPath,oldRng));
factoryPath; addpath(root,'-begin'); AddRTMCLib(root,false);
report.groups = 0;
force = sourcePointForce([0 0 2],4,2,3,struct('numberParticles',0,'lambda',0));
moment = sourceMomentTensor([0 2 0;2 0 0;0 0 0],4,2,3,struct('numberParticles',0,'lambda',0));
ricker = sourceTimeFunction('ricker',struct('f0',2,'delay',.3));
ormsby = sourceTimeFunction('ormsby',struct('corners',[1 2 3 4],'delay',.2));
tone = sourceTimeFunction('toneburst',struct('fc',2,'cycles',2,'delay',.1));
time = linspace(-1,1,9); values = (1-time.^2).^3;
sample = sourceTimeFunction('sampled',struct('time',time,'values',values));
waves = {ricker,ormsby,tone,sample};

% Independent time-domain quadrature, including finite Ormsby tails.
ranges = {[.3-6/(2*pi),.3+6/(2*pi)],[-7.8 8.2],[.1 1.1],[-1 1]};
for j = 1:4
    wave = waves{j}; range = ranges{j};
    panels = 32;
    if j==2, panels = 128; end
    [t,w] = sourceGaussRule(linspace(range(1),range(2),panels+1));
    for m = 1:2
        numerical = sum(w.*wave.derivative(t,m).^2);
        tolerance = 2e-7;
        if j==2, tolerance = 2e-4; end % finite acausal tails, not a roundoff check
        relative(numerical,wave.derivativeEnergy(m),tolerance);
    end
    omega = [-3.1 0 1.2 4.7];
    if j~=2
        direct = zeros(size(omega));
        for k = 1:numel(omega)
            direct(k) = sum(w.*wave.value(t).*exp(1i*omega(k)*t));
        end
        assert(max(abs(direct-wave.spectrum(omega))) < 2e-7);
    end
    assert(max(abs(wave.spectrum(-omega)-conj(wave.spectrum(omega)))) < 1e-12);
end
pass('Time/frequency normalization, positive Fourier sign and Hermitian symmetry');

assert(abs(ormsby.value(.2)-1)<1e-12);
omega = 2*pi*[0 .5 1 2 2.5 3 4 5];
trapezoid = [0 0 0 1 1 1 0 0]/4;
assert(max(abs(abs(ormsby.spectrum(omega))-trapezoid)) < 1e-12);
% Cross-check its inverse formula against the manuscript sinc-squared form.
theta = [-.23 0 .17];
g = @(a) a^2*safeSinc(pi*a*theta).^2;
reference = ((g(4)-g(3))-(g(2)-g(1)))/4;
assert(max(abs(ormsby.value(theta+.2)-reference)) < 1e-12);
toneNodes = 2*pi*[0 1 2 3];
assert(all(isfinite(tone.spectrum(toneNodes))));
assert(tone.spectrum(0)==0);
assert(all(tone.value([-.1 1.2])==0));
assert(max(abs(tone.eventTime-.6))<1e-12);
assert(max(abs(sample.eventTime))<1e-12);
shifted = sourceTimeFunction('sampled',struct('time',time+5,'values',values));
assert(max(abs(shifted.eventTime-sample.eventTime-5))<1e-12);
assert(max(abs(shifted.spectrum(omega)-sample.spectrum(omega).*exp(5i*omega)))<1e-12);
pass('Ormsby corners/peak, tone removable singularities and emission centroids');

fp = sourceEnergySpectrum(force,ricker); mt = sourceEnergySpectrum(moment,ricker);
relative(fp.energy(2)/fp.energy(1),16,1e-12);
relative(mt.energy(2)/mt.energy(1),48,1e-12);
I1 = ricker.derivativeEnergy(1); I2 = ricker.derivativeEnergy(2);
relative(fp.energy(1),4*I1/(12*pi*3*4^3),1e-12);
relative(mt.energy(1),4*I2/(15*pi*3*4^5),1e-12);
explosive = sourceMomentTensor(eye(3),4,2,3);
ex = sourceEnergySpectrum(explosive,ricker);
assert(ex.energy(2)==0 && all(ex.S(omega)==0));
force2 = force; force2.F = 2*force.F;
twice = sourceEnergySpectrum(force2,ricker);
relative(twice.totalEnergy,4*fp.totalEnergy,1e-12);
force2 = force; force2.rho = 6;
denser = sourceEnergySpectrum(force2,ricker);
relative(denser.totalEnergy,fp.totalEnergy/2,1e-12);
force2 = force; force2.vp = 8; force2.vs = 4;
faster = sourceEnergySpectrum(force2,ricker);
relative(faster.totalEnergy,fp.totalEnergy/8,1e-12);
moment2 = moment; moment2.vp = 8; moment2.vs = 4;
fasterM = sourceEnergySpectrum(moment2,ricker);
relative(fasterM.totalEnergy,mt.totalEnergy/32,1e-12);
force2 = force; force2.launchMode = 'S';
conditioned = sourceEnergySpectrum(force2,ricker);
assert(isequal(conditioned.energy,fp.energy));
for item = {fp,mt}
    s = item{1}; m = s.derivativeOrder;
    peak = 4*pi*sqrt((m+2)/2);
    valuesAtPeak = s.total(peak*[.999 1 1.001]);
    assert(valuesAtPeak(2)>valuesAtPeak(1) && valuesAtPeak(2)>valuesAtPeak(3));
end
pass('Absolute energies, P/S ratios, amplitude/density/velocity scaling and Ricker peaks');

report.bands = struct('kind',{},'order',{},'nodes',{},'omitted',{},'error',{});
for j = 1:4
    for source = {force,moment}
        s = sourceEnergySpectrum(source{1},waves{j});
        b = sourceFrequencyBands(s);
        assert(b.nodeCount<=256 && all(b.weightOmega>0) && all(b.omega>0));
        assert(all(b.energyP>=0) && all(b.energyS>=0));
        assert(b.omittedFraction<=1e-3);
        relative(sum(b.energyP),s.energy(1)*(1-b.omittedFraction),2e-6);
        relative(sum(b.energyS),s.energy(2)*(1-b.omittedFraction),2e-6);
        relative(sum((b.weightOmega/(2*pi)).*s.perHzP(b.frequencyHz)),sum(b.energyP),1e-12);
        assert(strcmp(b.responseConvergence,'not_checked'));
        report.bands(end+1) = struct('kind',waves{j}.kind,'order',s.derivativeOrder, ...
            'nodes',b.nodeCount,'omitted',b.omittedFraction,'error',b.quadratureErrorEstimate);
        fprintf('    %s order %d: %d nodes, tail %.3g, quadrature %.3g\n', ...
            waves{j}.kind,s.derivativeOrder,b.nodeCount,b.omittedFraction,b.quadratureErrorEstimate);
    end
end
pass('Positive bounded quadrature, tail accounting, compact support and Hz/rad equivalence');

refined = sourceFrequencyBands(fp,struct('quadratureTolerance',1e-9,'maxNodes',128));
assert(refined.quadratureErrorEstimate<=1e-9);
assert(abs(refined.retainedTotalEnergy/fp.totalEnergy-1)<1e-8);
assert(abs(sample.derivative(-1,1))<1e-12 && abs(sample.derivative(1,1))<1e-12);
assert(all(sample.value([-2 2])==0));
mustFail(@() sourceTimeFunction('ricker',struct('f0',2,'amplitude',3)),'Source:InvalidWaveform');
mustFail(@() sourceFrequencyBands(fp,struct('maxNodes',8)),'Source:BandBudget');
mustFail(@() sourceFrequencyBands(fp,struct('tailTolerance',0)),'');
mustFail(@() sourceTimeFunction('ormsby',struct('corners',[1 2 2 4])),'Source:InvalidWaveform');
mustFail(@() sourceTimeFunction('toneburst',struct('fc',2,'cycles',1.5)),'');
mustFail(@() sourceTimeFunction('sampled',struct('time',[0 1 2],'values',[1 2 0])),'Source:InvalidWaveform');
mustFail(@() fp.P(-1),'');
assert(isequal(oldRng,rng),'testSourceTimeFunction must not consume random numbers.');
pass('Invalid inputs and explicit work-budget exhaustion');
fprintf('testSourceTimeFunction: %d groups PASS; no particles, material kernels, or transport.\n',report.groups);

    function pass(name)
        report.groups = report.groups+1;
        fprintf('  PASS: %s\n',name);
    end
end

function relative(a,b,tolerance)
assert(all(abs(a-b)<=tolerance*abs(b)), 'Source:TestMismatch', ...
    'Relative mismatch %.3g exceeds %.3g.',max(abs(a-b)./abs(b)),tolerance);
end

function y = safeSinc(x)
y = ones(size(x)); nonzero = x~=0; y(nonzero) = sin(x(nonzero))./x(nonzero);
end

