function out = testSourceBallistic(N)
%TESTSOURCEBALLISTIC  RTE vs exact ballistic P/S cell energies, zero scattering, for the five
%   source mechanisms (F, DC, EX, CLVD, GENERAL), Ricker and tabulated pulses.
%   out = testSourceBallistic()     % N = 2e4 particles per mode
%   out = testSourceBallistic(N)
%   Pass: the exact checks of compareRickerBallisticSource (relative 1e-11) and every angular
%   cell within 5 binomial standard errors of the radiation pattern, for P and S.
if nargin < 1, N = 2e4; end
labels = {'F','DC','EX','CLVD','GENERAL'};
time = [-.03 -.02 -.01 0 .011 .021 .032];  values = [0 .2 -.6 1 -.2 .1 0];
out = struct('caseID', {}, 'maxNormalizedError', {}, 'pass', {});
for sampled = [false true]
    for j = 1:numel(labels)
        o = struct('numberParticles', N, 'seed', 1801 + 100*sampled + j - 1);
        if sampled, o.sampledTime = time; o.sampledValues = values; end
        r = compareRickerBallisticSource(labels{j}, o);
        modes = {r.P, r.S};  modes = modes(~cellfun(@isempty, modes));
        z = max(cellfun(@(m) max(m.normalizedError), modes));
        ok = all(cellfun(@(m) m.pass, modes));
        tag = 'FAIL';  if ok, tag = 'PASS'; end
        fprintf('%-16s S/P = %.6g  max |error|/sigma = %.2f  %s\n', r.caseID, r.expectedRatioSP, z, tag);
        out(end+1) = struct('caseID', r.caseID, 'maxNormalizedError', z, 'pass', ok); %#ok<AGROW>
    end
end
end
