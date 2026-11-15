function R = lambEmitShares(opts)
%LAMBEMITSHARES  Far-field channel shares of a PLAIN point source at a fixed
%   depth, emitted (1) by lambEmitLocal (the labelled emission used for scattering events, form
%   s s') and (2) by K1 (initializeParticlesLamb, validated in G2.x), both carried through the
%   interface without scattering (lambEmitChannelShares), vs the exact partition (lamb.energyPartition).
%   If (1) misses and (2) matches, the lambEmitLocalFormsMC discrepancy is a property of the labelled emission
%   at a fixed depth, not of the slab forms. Diagnostic, no pass criterion.
arguments
    opts.Ifaces (1,:) double = 1:3
    opts.Depths (1,:) double = [0.25 1]          % [lambda_S]
    opts.N (1,1) double = 2000                   % events (local) / particles x 10 (K1) per batch
    opts.Batches (1,1) double = 10
    opts.seed (1,1) double = 9
end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
rng(opts.seed);
s0 = lamb.Medium(1, sqrt(3), 1);
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);
ifs = {'free surface', lamb.Interface(s0);  'solid-fluid', lamb.Interface(s0, lamb.Medium(1, 1.5));
       'solid-solid', lamb.Interface(Al, W)};
srcs = {'force', [0.3; -0.5; 0.8];  'moment', [0 0 1; 0 0 0; 1 0 0]};      % inclined force, DS
w = 1;  lam = 2*pi;  R = [];
for i = opts.Ifaces
    I = ifs{i, 2};
    tiny = struct('n', 1e-12, 'V', 1, 'drho', 0.3);  hu = tiny;  if isempty(I.upper), hu = struct(); end
    M0 = lambScatteringModel(LambModel(I, w), tiny, hu, 'dslab', 0);
    for q = 1:size(srcs, 1)
        for zl = opts.Depths
            z = zl*lam;  src = lamb.PointSource(srcs{q, 1}, srcs{q, 2}, z);
            s = lamb.rte.sourceVector(src);
            EP = lamb.energyPartition(I, src, w);
            names = [fieldnames(EP.pct.body).', {'IW'}];
            ex = [struct2array(EP.pct.body), sum(EP.pct.interface)];
            for meth = {'local', 'K1'}
                sh = zeros(opts.Batches, numel(names));  pd = 0;  te = 0;
                for bt = 1:opts.Batches
                    if strcmp(meth{1}, 'local'), what = s*s'; n = opts.N; else, what = src; n = 10*opts.N; end
                    [sh(bt, :), p, t] = lambEmitChannelShares(M0, what, z, n, names);  pd = max(pd, p);  te = max(te, t);
                end
                mc = mean(sh, 1);  sg = std(sh, 0, 1)/sqrt(opts.Batches);
                dev = max(abs(mc - ex)./max(sg, 1e-3));
                fprintf('%-12s %-6s z %.2f %-5s: MC %s  exact %s  sigma <= %.2f  max |dev|/sigma %.1f  (pending %.0e, t %g)\n', ...
                    ifs{i, 1}, srcs{q, 1}, zl, meth{1}, mat2str(mc, 3), mat2str(ex, 3), max(sg), dev, pd, te);
                R = [R; struct('iface', ifs{i, 1}, 'src', srcs{q, 1}, 'z', zl, 'method', meth{1}, 'names', {names}, ...
                    'mc', mc, 'sigma', sg, 'exact', ex, 'devSigma', dev, 'pending', pd)]; %#ok<AGROW>
            end
        end
    end
end
save(fullfile(here, 'G61_emit.mat'), 'R');
end
