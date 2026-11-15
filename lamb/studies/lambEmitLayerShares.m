function R = lambEmitLayerShares(opts)
%LAMBEMITLAYERSHARES  Labelled emission averaged over a layer of emitter depths.
%   Plain point sources (inclined force, DS) spread uniformly in depth over 0 < z < Z (Z = 1 and
%   3 lambda_S; nz depths, each event emits its own radiated power s'Q_t(z)s): lambEmitLocal +
%   transport (lambEmitChannelShares) vs the exact layer partition sum_z trace(Q_c(z) s s') (channelQ,
%   = lamb.energyPartition). Threshold (fixed before the run): Z = 3 lambda_S within 2 %
%   relative + 3 sigma on channels > 5 % -> document as an RT limitation.
arguments
    opts.Ifaces (1,:) double = 1:3
    opts.Layers (1,:) double = [1 3]             % [lambda_S]
    opts.nz (1,1) double = 120
    opts.PerDepth (1,1) double = 20              % events per depth per batch
    opts.Batches (1,1) double = 10
    opts.seed (1,1) double = 13
end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
s0 = lamb.Medium(1, sqrt(3), 1);
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);
ifs = {'free surface', lamb.Interface(s0);  'solid-fluid', lamb.Interface(s0, lamb.Medium(1, 1.5));
       'solid-solid', lamb.Interface(Al, W)};
srcs = {'force', [0.3; -0.5; 0.8];  'moment', [0 0 1; 0 0 0; 1 0 0]};
w = 1;  lam = 2*pi;  R = [];  allOk = true;
for i = opts.Ifaces
    I = ifs{i, 2};
    tiny = struct('n', 1e-12, 'V', 1, 'drho', 0.3);  hu = tiny;  if isempty(I.upper), hu = struct(); end
    M0 = lambScatteringModel(LambModel(I, w), tiny, hu, 'dslab', 0);
    for Z = opts.Layers
        zg = ((1:opts.nz) - 0.5)/opts.nz*Z*lam;
        Q = arrayfun(@(z) lamb.rte.channelQ(M0.T, M0.kb1*z, w), zg);
        names = [fieldnames(Q(1).body).', {'IW'}];
        for q = 1:size(srcs, 1)
            s = lamb.rte.sourceVector(lamb.PointSource(srcs{q, 1}, srcs{q, 2}, 1));  H = s*s';
            Wc = zeros(opts.nz, numel(names));
            for d = 1:opts.nz
                Wc(d, :) = [cellfun(@(f) real(s'*Q(d).body.(f)*s), names(1:end-1)), real(s'*sum(cat(3, Q(d).iw{:}), 3)*s)];
            end
            ex = 100*sum(Wc, 1)/sum(Wc(:));
            zs = repelem(zg, opts.PerDepth);  Ev = repelem(sum(Wc, 2).', opts.PerDepth);  Ev = Ev(:)/sum(Ev);
            Hs = repmat(H, 1, 1, numel(zs));
            sh = zeros(opts.Batches, numel(names));  pd = 0;
            for bt = 1:opts.Batches
                [sh(bt, :), p] = lambEmitChannelShares(M0, Hs, zs, [], names, Ev);  pd = max(pd, p);
            end
            mc = mean(sh, 1);  sg = std(sh, 0, 1)/sqrt(opts.Batches);  big = ex > 5;
            rel = abs(mc - ex)./ex;  ok = all(abs(mc(big) - ex(big)) < 0.02*ex(big) + 3*sg(big));
            if Z == 3, allOk = allOk && ok; end
            fprintf('%-12s %-6s layer 0-%g: MC %s  exact %s  sigma <= %.2f  max rel (ch > 5%%) %.1f %%  pending %.0e  %s\n', ...
                ifs{i, 1}, srcs{q, 1}, Z, mat2str(mc, 3), mat2str(ex, 3), max(sg), 100*max(rel(big)), pd, tern(ok));
            R = [R; struct('iface', ifs{i, 1}, 'src', srcs{q, 1}, 'Z', Z, 'names', {names}, 'mc', mc, 'sigma', sg, ...
                'exact', ex, 'maxRel', max(rel(big)), 'ok', ok, 'pending', pd)]; %#ok<AGROW>
        end
    end
end
fprintf('lambEmitLayerShares, layer 0-3 lambda_S threshold: %s\n', tern(allOk));
save(fullfile(here, 'G61_layer.mat'), 'R');
end

function s = tern(c)
if c, s = 'within'; else, s = 'OUTSIDE'; end
end
