function R = lambEmitLocalFormsMC(opts)
%LAMBEMITLOCALFORMSMC  MC emission of the local slab forms.
%   For a form H at depth z* (lower medium) -- the single-wave form of an incident wave
%   (lambSingleScattererForms) and the diffuse sum over every incident state -- the real MC emission
%   (lambEmitLocal) followed by the real transport (propagateParticleLamb, scattering switched
%   off by a negligible density) must put into each far-field channel c the share
%   trace(Q_c H)/trace(Q_t H) (Q_c = lamb.rte.channelQ at z*).
%   Criterion (fixed before the run): diffuse sum, channels > 5 %: |MC - expected| < 2 % relative +
%   3 sigma (sigma from independent batches). Single-wave forms: reported only.
arguments
    opts.Ifaces (1,:) double = 1:3
    opts.Het char = 'dmu'
    opts.Inc cell = {'P1', 'SV1'}
    opts.Angles (1,:) double = [25 55]
    opts.Depths (1,:) double = [0.25 1]          % [lambda_S]
    opts.Nev (1,1) double = 2000                 % events per batch
    opts.Batches (1,1) double = 10
    opts.seed (1,1) double = 5
end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
s0 = lamb.Medium(1, sqrt(3), 1);
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);
ifs = {'free surface', lamb.Interface(s0);  'solid-fluid', lamb.Interface(s0, lamb.Medium(1, 1.5));
       'solid-solid', lamb.Interface(Al, W)};
w = 1;  lam = 2*pi;  R = [];  allPass = true;
for i = opts.Ifaces
    I = ifs{i, 2};  cells = lambMediumCells(I);
    het = struct('n', 1, 'V', 1, opts.Het, 0.3);  tiny = struct('n', 1e-12, 'V', 1, opts.Het, 0.3);
    hu = het;  hut = tiny;
    if isempty(I.upper), hu = struct();  hut = struct();
    elseif I.upper.isFluid && strcmp(opts.Het, 'dmu'), hu = struct('n', 1, 'V', 1, 'drho', 0.3);  hut = struct('n', 1e-12, 'V', 1, 'drho', 0.3);
    end
    M = lambScatteringModel(LambModel(I, w), het, hu, 'dslab', 0);       % forms
    M0 = lambScatteringModel(LambModel(I, w), tiny, hut, 'dslab', 0);    % emission + transport
    for inc = opts.Inc
        a = find(strcmp(cells(1).types, inc{1}));
        for th = opts.Angles
            k = w*sind(th)/cells(1).c(a);  p = k/w;
            for zl = opts.Depths
                z = zl*lam;
                F = lambLocalForms(M, 1, k, z);
                [~, Hs] = lambSingleScattererForms(M, cells, F, 1, a, p, z, M.het{1});
                Hd = zeros(9);
                for mm = 1:numel(cells)
                    for b = 1:numel(cells(mm).types)
                        if k >= w/cells(mm).c(b)*(1 - 1e-12), continue, end
                        [~, Hm, Nb] = lambSingleScattererForms(M, cells, F, mm, b, p, z, M.het{1});  Hd = Hd + Hm/Nb;
                    end
                end
                Qc = lamb.rte.channelQ(M0.T, M0.kb1*z, w);
                names = [fieldnames(Qc.body).', {'IW'}];
                Qs = [struct2cell(Qc.body).', {sum(cat(3, Qc.iw{:}), 3)}];
                for form = {'single', 'diffuse'}
                    if strcmp(form{1}, 'single'), H = Hs; else, H = Hd; end
                    ex = cellfun(@(Q) real(trace(Q*H)), Qs);  ex = 100*ex/sum(ex);
                    sh = zeros(opts.Batches, numel(names));  pend = 0;
                    for bt = 1:opts.Batches
                        [sh(bt, :), pd] = lambEmitChannelShares(M0, H, z, opts.Nev, names);  pend = max(pend, pd);
                    end
                    mc = mean(sh, 1);  sg = std(sh, 0, 1)/sqrt(opts.Batches);
                    big = ex > 5;
                    ok = all(abs(mc(big) - ex(big)) < 0.02*ex(big) + 3*sg(big));
                    if strcmp(form{1}, 'diffuse'), allPass = allPass && ok; end
                    fprintf('%-12s %s %-3s %2d deg z %.2f %-7s: MC %s  expected %s  (sigma <= %.2f, pending %.1e)  %s\n', ...
                        ifs{i, 1}, opts.Het, inc{1}, th, zl, form{1}, mat2str(mc, 3), mat2str(ex, 3), max(sg), pend, ...
                        tern(ok, strcmp(form{1}, 'diffuse')));
                    R = [R; struct('iface', ifs{i, 1}, 'inc', inc{1}, 'theta', th, 'z', zl, 'form', form{1}, ...
                        'names', {names}, 'mc', mc, 'sigma', sg, 'expected', ex, 'pass', ok, 'pending', pend)]; %#ok<AGROW>
                end
            end
        end
    end
end
fprintf('lambEmitLocalFormsMC (diffuse sum): %s\n', tern(allPass, true));
save(fullfile(here, 'G61_mc.mat'), 'R');
end

function s = tern(ok, gated)
if ~gated, s = '(report)'; elseif ok, s = 'PASS'; else, s = 'FAIL'; end
end
