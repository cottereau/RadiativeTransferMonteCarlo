function testBinAverageObservation
%TESTBINAVERAGEOBSERVATION Bin-averaged observation of a sharp ballistic front.
% Explosion (P only) in a homogeneous medium, 200 m shells, 20 ms outputs:
% the front reaches r = 800 m exactly at t = 0.2 s, so snapshots split it at
% the cell edge. The time integral of the energy in a crossed shell must be
% its residence time dr/vp = 0.05 s; binAverage gives it within MC error.
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root,'-begin'); AddRTMCLib(root,false);
mat = MaterialClass; mat.acoustics = false; mat.d = 3;
mat.vp = 4000; mat.vs = 2000; mat.rho = 2500; mat.Frequency = 12;
mat.CorrelationLength = 50; mat.SpectralLaw = 'exp';
mat.coefficients_of_variation = [0 0 0]; mat.correlation_coefficients = [0 0 0];
mat.timeSteps = 1; mat.Q = [Inf Inf]; mat.CalcSigma;
src = sourceMomentTensor(eye(3),mat.vp,mat.vs,mat.rho,struct('numberParticles',2e4,'lambda',0));
geometry = struct('dimension',3,'frame','spherical');
observation = struct('x',0:200:2000,'y',[-pi pi],'z',[-pi/2 pi/2],'directions',[0 pi],'time',0:0.02:0.5);
dt = 0.02; expected = 200/mat.vp;
for avg = [false true]
    rng(1,'twister');
    obs = radiativeTransfer(geometry,src,mat,observation, ...
        struct('polarized',true,'scatteringAngleNodes',2e3,'binAverage',avg));
    cellEnergy = squeeze(obs.energyDensity(:,1,:,1).*obs.cellMeasure(:,1));   % [cells times]
    fluence = sum(cellEnergy,2)*dt;
    shells = 2:9;                                  % crossed within 0.5 s, not the source cell
    err = max(abs(fluence(shells)/expected-1));
    fprintf('binAverage=%d: max |fluence/(dr/vp) - 1| over shells = %.3f\n',avg,err);
    assert(all(abs(sum(obs.aliveEnergy,2)-1)<1e-12),'energy not conserved');
    if avg
        assert(err<0.03,'bin-averaged fluence off by %.3f',err);
    else
        assert(err>0.1,'snapshot test case no longer hits a cell edge');
    end
end
end
