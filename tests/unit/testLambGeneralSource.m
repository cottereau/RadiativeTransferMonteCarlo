function res = testLambGeneralSource()
%TESTLAMBGENERALSOURCE  Check of lamb.PointSource('general', s9, zs): force and moment together
%   (the Born equivalent source of a scatterer), complex amplitudes.
%   1. general with F only / M only reproduces 'force' / 'moment' exactly (energyPartition).
%   2. random complex s9: lamb.energyPartition (exact f-k, poles by residues) vs the tables
%      lamb.rte.channelQ (s' Q_c s), per channel; and the source-work balance of energyPartition
%      (radiated power = work of the source on the field, sourceFunctional), which exercises the
%      cross terms between F and M independently of the tables.
%   Pass: (1) relative 1e-10; (2) per channel 1 % relative or 0.02 points; balance 1e-3.
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(3);
s0 = lamb.Medium(1, sqrt(3), 1);
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);
ifs = {lamb.Interface(s0), lamb.Interface(s0, lamb.Medium(1, 1.5)), lamb.Interface(Al, W)};
names = {'free surface', 'solid-fluid', 'solid-solid'};
w = 1;  ok = true;  res = struct('iface', {}, 'zs', {}, 'maxRel', {}, 'maxAbs', {}, 'balance', {});
for i = 1:3
    I = ifs{i};  T = lamb.rte.radiationTables(I);
    for zs = [0.3 1.0]
        F = [0.3; -0.5; 0.8];  M = [1 .4 -.7; .4 -.3 .5; -.7 .5 .6];
        e1 = cmp(lamb.energyPartition(I, lamb.PointSource('general', [F; zeros(6, 1)], zs), w), ...
                 lamb.energyPartition(I, lamb.PointSource('force', F, zs), w));
        e2 = cmp(lamb.energyPartition(I, lamb.PointSource('general', lamb.rte.sourceVector([], M), zs), w), ...
                 lamb.energyPartition(I, lamb.PointSource('moment', M, zs), w));
        s9 = randn(9, 1) + 1i*randn(9, 1);
        EP = lamb.energyPartition(I, lamb.PointSource('general', s9, zs), w);
        [~, Wq] = lamb.rte.channelQ(T, zs*w/I.lower.beta, w, s9);
        a = [struct2array(EP.pct.body), sum(EP.pct.interface)];
        b = [struct2array(Wq.pct.body), sum(Wq.pct.iw)];
        d = abs(a - b);  rel = d./max(a, eps);
        pass = e1 < 1e-10 && e2 < 1e-10 && all(rel < 0.01 | d < 0.02) && EP.check.relErr < 1e-3;
        ok = ok && pass;
        fprintf('%-13s zs %.1f: F-only %.1e, M-only %.1e | channels %s (f-k) vs %s (tables), max rel %.2e, balance %.1e  %s\n', ...
            names{i}, zs, e1, e2, mat2str(a, 4), mat2str(b, 4), max(rel(a > 1)), EP.check.relErr, tern(pass));
        res(end+1) = struct('iface', names{i}, 'zs', zs, 'maxRel', max(rel(a > 1)), 'maxAbs', max(d), 'balance', EP.check.relErr); %#ok<AGROW>
    end
end
fprintf('general source: %s\n', tern(ok));
[res.pass] = deal(ok);
end

function e = cmp(A, B)
a = [struct2array(A.W.body), [A.W.interface.W]];  b = [struct2array(B.W.body), [B.W.interface.W]];
e = max(abs(a - b))/max(abs(b));
end

function s = tern(c)
if c, s = 'PASS'; else, s = 'FAIL'; end
end
