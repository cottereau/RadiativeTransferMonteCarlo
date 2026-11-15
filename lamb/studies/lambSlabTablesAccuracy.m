function R = lambSlabTablesAccuracy(opts)
%LAMBSLABTABLESACCURACY  The slab TABLES the transport uses vs the exact
%   forms. Deterministic, no MC.
%   Tables: lambLocalTables via lambScatteringModel (default slab 3 lambda_S, NkSeg 40, Nz 128).
%   Lookup: lambSlabRate / lambSlabFlip / lambSlabForm (the functions propagateParticleLamb uses),
%   checked to return the table values at the nodes.
%   Exact: lambLocalForms at the same (k, z): rate n trace(Qt H) cos(theta_b), flips n f cos(theta_b).
%   Criteria (fixed before the first run): (a) |rate_tab - rate_exact| <= 1 % of the peak |rate| over the
%   slab, for every cell (both media); (c) one incident wave (lower medium), scattered power per
%   channel integrated over 0 < z < 3 lambda_S, table rates + table form shapes vs exact forms,
%   <= 0.5 % relative on channels > 5 %. (b) per-channel shares of the table forms: reported.
arguments
    opts.Ifaces (1,:) double = 1:3
    opts.Hets cell = {'drho', 'dlam', 'dmu'}
    opts.Angles (1,:) double = 5:10:85
    opts.Nzt (1,1) double = 120                 % test depths (off the table nodes)
    opts.NkSeg (1,1) double = 80                % table resolution (lambLocalTables 'standard')
    opts.Nz (1,1) double = 256
    opts.Out char = ''                          % .mat file for R (empty: not saved)
end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
s0 = lamb.Medium(1, sqrt(3), 1);
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);
ifs = {'free surface', lamb.Interface(s0);  'solid-fluid', lamb.Interface(s0, lamb.Medium(1, 1.5));
       'solid-solid', lamb.Interface(Al, W)};
w = 1;  R = [];  okA = true;  okC = true;
for i = opts.Ifaces
    I = ifs{i, 2};  cells = lambMediumCells(I);  nm = numel(cells);
    for h = opts.Hets
        het = struct('n', 4e-3, 'V', 10, h{1}, 0.3);  hu = het;
        if isempty(I.upper), hu = struct();
        elseif I.upper.isFluid && strcmp(h{1}, 'dmu'), hu = struct();
        elseif ~I.upper.isFluid, prop = struct('drho', 'rho', 'dlam', 'lambda', 'dmu', 'mu');  hu.(h{1}) = 0.3*I.upper.(prop.(h{1}));   % 30 % of the upper medium
        end
        tb = tic;  M = lambScatteringModel(LambModel(I, w), het, hu, 'LocOpts', {'NkSeg', opts.NkSeg, 'Nz', opts.Nz});  ttab = toc(tb);
        d = M.dslab;  za = ((1:opts.Nzt) - 0.5)/opts.Nzt*d;
        Qt = cell(nm, opts.Nzt);  Qs1 = cell(1, opts.Nzt);             % power / channel forms per depth (cached)
        for q = 1:opts.Nzt
            for m = 1:nm, Qt{m, q} = lambPowerForm(M, (1 - 2*(m == 2))*za(q)); end
            Qc = lamb.rte.channelQ(M.T, M.kb1*za(q), w);  Qs1{q} = [struct2cell(Qc.body).', {sum(cat(3, Qc.iw{:}), 3)}];
        end
        % ---- the copied lookup returns the table values at the nodes
        L = M.loc(1);  az = abs(L.z);
        assert(abs(lambSlabRate(L, 1, 1, L.k(7), az(5)) - L.rin(7, 5, 1)) <= 1e-12*max(abs(L.rin(:))), 'table lookup');
        assert(norm(lambSlabForm(L, 2, 1, L.k(9), az(3)) - double(L.Hout(:, :, 9, 3, 1)), 'fro') == 0, 'table lookup');
        % ---- (a) rates and flips, every cell of both media
        rowsA = numel(R) + 1;  pks = [];
        for m = 1:nm
            if ~isfield(M.het{m}, 'n') || M.het{m}.n == 0, continue, end
            L = M.loc(m);  sgn = 1 - 2*(m == 2);  n0 = M.het{m}.n;
            for b = 1:numel(cells(m).types)
                for th = opts.Angles
                    k = w*sind(th)/cells(m).c(b);
                    re = zeros(2, opts.Nzt);  rt = re;  fe = re;  ft = re;
                    for q = 1:opts.Nzt
                        z = sgn*za(q);  F = lambLocalForms(M, m, k, z, Qt{m, q});
                        re(:, q) = n0*F.cos(b)*[real(trace(Qt{m, q}*F.Hin{b})); real(trace(Qt{m, q}*F.Hout{b}))];
                        fe(:, q) = n0*F.cos(b)*[F.fin(b); F.fout(b)];
                        rt(:, q) = [lambSlabRate(L, 1, b, k, za(q)); lambSlabRate(L, 2, b, k, za(q))];
                        ft(:, q) = [lambSlabFlip(L, 1, b, k, za(q)); lambSlabFlip(L, 2, b, k, za(q))];
                    end
                    pk = max(abs(re), [], 2);  pks(end+1) = max(pk); %#ok<AGROW>
                    eA = max(abs(rt - re), [], 2)./max(pk, realmin);  eF = max(abs(ft - fe), [], 2)./max(pk, realmin);
                    R = [R; struct('iface', ifs{i, 1}, 'het', h{1}, 'm', m, 'type', cells(m).types{b}, 'theta', th, ...
                        'part', 'a', 'errRate', eA.', 'errFlip', eF.', 'errLayer', NaN, 'shareErr', NaN, ...
                        'peak', max(pk), 'excl', excluded(cells, m, b, th))]; %#ok<AGROW>
                end
            end
        end
        live = rowsA:numel(R);  live = live(pks >= 1e-6*max(pks));      % cells that scatter
        eAll = cellfun(@max, {R(live).errRate});  fAll = cellfun(@max, {R(live).errFlip});  ex = [R(live).excl];
        worstA = max(eAll);  worstF = max(fAll);  worstA2 = max([eAll(~ex), 0]);
        okA = okA && worstA <= 0.01;
        % ---- (b), (c) one incident wave of the lower medium, layer 0 < z < 3 lambda_S
        L = M.loc(1);  n0 = M.het{1}.n;  worstB = 0;  rowsC = numel(R) + 1;  tots = [];
        for a = 1:numel(cells(1).types)
            for th = opts.Angles
                k = w*sind(th)/cells(1).c(a);  p = k/w;
                Yex = 0;  Ytab = 0;
                for q = 1:opts.Nzt
                    z = za(q);  F = lambLocalForms(M, 1, k, z, Qt{1, q});  Qs = Qs1{q};
                    tr = @(H) cellfun(@(Q) real(trace(Q*H)), Qs);  shr = @(H) safeShare(tr(H));
                    [~, Hmc, Na, c, Nq] = lambSingleScattererForms(M, cells, F, 1, a, p, z, M.het{1});
                    Yex = Yex + tr(Hmc);
                    Hi = lambSlabForm(L, 1, a, k, z);
                    y = Na*lambSlabRate(L, 1, a, k, z)/(n0*F.cos(a))*shr(Hi);
                    if sum(tr(F.Hin{a})) > 1e-3*sum(abs(tr(Hmc))), worstB = max(worstB, 100*max(abs(shr(Hi) - shr(F.Hin{a})))); end
                    for b = find(F.prop)
                        Ho = lambSlabForm(L, 2, b, k, z);
                        y = y + abs(c(b))^2*Nq(b)*lambSlabRate(L, 2, b, k, z)/(n0*F.cos(b))*shr(Ho);
                        if sum(tr(F.Hout{b})) > 1e-3*sum(abs(tr(Hmc))), worstB = max(worstB, 100*max(abs(shr(Ho) - shr(F.Hout{b})))); end
                    end
                    Ytab = Ytab + y;
                end
                tots(end+1) = sum(Yex); %#ok<AGROW>
                big = 100*Yex/max(sum(Yex), realmin) > 5;
                eC = max(abs(Ytab(big) - Yex(big))./abs(Yex(big)));
                R = [R; struct('iface', ifs{i, 1}, 'het', h{1}, 'm', 1, 'type', cells(1).types{a}, 'theta', th, ...
                    'part', 'c', 'errRate', NaN, 'errFlip', NaN, 'errLayer', eC, 'shareErr', worstB, ...
                    'peak', NaN, 'excl', excluded(cells, 1, a, th))]; %#ok<AGROW>
            end
        end
        live = rowsC:numel(R);  live = live(tots >= 1e-6*max(tots));      % incidences that scatter
        eAll = [R(live).errLayer];  ex = [R(live).excl];
        worstC = max(eAll);  worstC2 = max([eAll(~ex), 0]);
        okC = okC && worstC <= 0.005;
        fprintf('%-12s %-4s (tables %4.0f s): (a) rate <= %.2f %% of peak [%.2f %% w/o grazing/critical], flips <= %.2f %% | (b) shares <= %.2f pts | (c) layer <= %.2f %% [%.2f %%]\n', ...
            ifs{i, 1}, h{1}, ttab, 100*worstA, 100*worstA2, 100*worstF, worstB, 100*worstC, 100*worstC2);
    end
end
fprintf('lambSlabTablesAccuracy (NkSeg %d, Nz %d): (a) %s  (c) %s   [bracketed: informational, theta <= 75 and > 5 deg from critical]\n', ...
        opts.NkSeg, opts.Nz, tern(okA), tern(okC));
[R.pass] = deal(okA && okC);
if ~isempty(opts.Out), save(opts.Out, 'R'); end
end

function x = excluded(cells, m, b, th)
% grazing (> 75 deg) or within 5 deg of a critical angle of type b (informational only)
thc = rad2deg(real(cells(m).thc{b}));  x = th > 75 || any(abs(th - thc) < 5);
end

function s = safeShare(t)
if abs(sum(t)) <= 1e-300, s = zeros(size(t)); else, s = t/sum(t); end
end

function s = tern(c)
if c, s = 'PASS'; else, s = 'FAIL'; end
end
