function T = testLambSingleScatteringDWN()
%TESTLAMBSINGLESCATTERINGDWN  Single scattering near a free surface, end to end: compare lambSingleScatteringReference (DWN) and lambSingleScatteringMC (MC).
%   Criteria (fixed before the run): per channel (P1, SV1, SH1 through the shell
%   below the band; IW through the band), channels > 5 % of their sum: |E_MC - E_DWN| <= 2 %
%   relative + 3 sigma (absolute energies, no fitted constant); arrival-time centroid within one
%   period (2 pi). Band body energy (DWN: band in the S window; MC: body particles crossing the
%   band) is reported only.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
studies = fileparts(which('lambSingleScatteringMC'));            % results of the two (long) runs, made once
f = fullfile(studies, 'lambSingleScatteringReference.mat');
if isfile(f), Rf = load(f).Rf; else, Rf = lambSingleScatteringReference(); end
f = fullfile(studies, 'lambSingleScatteringMC.mat');
if isfile(f), Rm = load(f).Rm; else, Rm = lambSingleScatteringMC(); end
C = Rf.case;  ch = {'P1', 'SV1', 'SH1', 'IW'};  win = {C.win.P, C.win.S, C.win.S, C.win.IW};
Ed = Rf.E(1:4);  Em = Rm.E(1:4);  sg = Rm.sigma(1:4);
td = zeros(1, 4);
for q = 1:4
    m = abs(Rf.t - win{q}(1)) <= win{q}(2);  e = Rf.env(:, q);
    td(q) = sum(Rf.t(m).*e(m))/sum(e(m));
end
tm = Rm.tcent(1:4);  big = 100*Ed/sum(Ed) > 5;
okE = abs(Em - Ed) <= 0.02*Ed + 3*sg;  okT = abs(tm - td) <= 2*pi;
ok = all(okE(big)) && all(okT(big));
fprintf('%-4s %12s %12s %8s %7s | %9s %9s %7s\n', 'ch', 'E DWN', 'E MC', 'rel', '3sig', 't DWN', 't MC', 'dt');
for q = 1:4
    fprintf('%-4s %12.4e %12.4e %+7.2f%% %6.2f%% | %9.2f %9.2f %+7.2f %s\n', ch{q}, Ed(q), Em(q), 100*(Em(q)/Ed(q) - 1), ...
        300*sg(q)/Ed(q), td(q), tm(q), tm(q) - td(q), tern(big(q), okE(q) && okT(q)));
end
fprintf('band body (report): DWN band energy in the S window %.4e, MC body particles in the band %.4e\n', Rf.E(5), Rm.E(5));
fprintf('testLambSingleScatteringDWN (end to end): %s\n', tern(true, ok));
T = struct('ch', {ch}, 'Edwn', Ed, 'Emc', Em, 'sigma', sg, 'tdwn', td, 'tmc', tm, 'pass', ok);
end

function s = tern(gated, ok)
if ~gated, s = '(< 5 %, report)'; elseif ok, s = 'PASS'; else, s = 'FAIL'; end
end
