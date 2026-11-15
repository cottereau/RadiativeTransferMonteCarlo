function R = lambSingleScattererCoherence(opts)
%LAMBSINGLESCATTERERCOHERENCE  Deterministic check (no MC) behind testLambSingleScatteringDWN: single scattering by a point
%   scatterer at depth z* for ONE coherent incident plane wave, exact vs the local slab forms.
%
%   Exact (DWBA, D1): the scatterer sees the half-space state; its Born equivalent source is
%   s = equivalentSource(scatteringState(I, a, p, w, z*, 'state'), het, w) and the power it sends
%   into far-field channel c is X_c = s' Q_c s (Q_c = lamb.rte.channelQ at z*). Independent of
%   lambLocalForms.
%   MC (local slab transport, rule B'): per unit amplitude of the incident wave a, the particle
%   passes z* toward the interface with vertical flux N_a and form Hin{a}; after the interface,
%   every outgoing wave b of the same medium passes z* with flux |c_ab|^2 N_b and form Hout{b};
%   an incident wave from the other medium contributes N_a Htun{a} instead of Hin.
%   H_MC = N_a Hin{a} (or Htun) + sum_b |c_ab|^2 N_b Hout{b};  Y_c = trace(Q_c H_MC).
%   Diffuse field: the same sums over every incident state of both media, each divided by its N
%   (flux-normalised incoherent sum); there the forms are built to be exact.
%   Outputs per (interface, contrast, incident, angle, z*): total and per-channel differences in
%   % of the exact total, and the flip rates relative to the removal. Also the average over one
%   S wavelength in depth (z* +- lambda_S/2), where oscillating coherent terms average out.
arguments
    opts.Depths (1,:) double = [0.05 0.1 0.25 0.5 1 2 2.9] % [lambda_S of the lower solid]; slab ends at 3
    opts.Angles (1,:) double = 5:10:85                     % incidence angle [deg]
    opts.Navg (1,1) double = 8                             % depths in the lambda_S average
end
here = fileparts(mfilename('fullpath'));  addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
s0 = lamb.Medium(1, sqrt(3), 1);
Al = lamb.Medium(1, 6.42/3.04, 1);  W = lamb.Medium(19.3/2.7, 5.22/3.04, 2.89/3.04);
ifs = {'free surface', lamb.Interface(s0);  'solid-fluid', lamb.Interface(s0, lamb.Medium(1, 1.5));
       'solid-solid', lamb.Interface(Al, W)};
hets = {'drho', struct('n', 1, 'V', 1, 'drho', 0.3);  'dlam', struct('n', 1, 'V', 1, 'dlam', 0.3);
        'dmu', struct('n', 1, 'V', 1, 'dmu', 0.3)};
w = 1;  lam = 2*pi;  R = [];
for i = 1:size(ifs, 1)
    I = ifs{i, 2};  cells = lambMediumCells(I);  cm = cells(1);
    for h = 1:size(hets, 1)
        het = hets{h, 2};  hu = het;  if ~isempty(I.upper) && I.upper.isFluid && isfield(hu, 'dmu'), hu = rmfield(hu, 'dmu'); end
        if isempty(I.upper), hu = struct(); end
        M = lambScatteringModel(LambModel(I, w), het, hu, 'dslab', 0);
        for a = 1:numel(cm.types)
            for th = opts.Angles
                k = w*sind(th)/cm.c(a);
                for zl = opts.Depths
                    z = zl*lam;
                    r = one(M, cells, a, k, z, true);
                    zz = z + lam*((1:opts.Navg) - 0.5 - opts.Navg/2)/opts.Navg;  zz = zz(zz > 0);
                    ra = arrayfun(@(q) one(M, cells, a, k, q, false), zz);
                    X = mean(cat(1, ra.X), 1);  Y = mean(cat(1, ra.Y), 1);
                    R = [R; struct('iface', ifs{i, 1}, 'het', hets{h, 1}, 'inc', cm.types{a}, 'theta', th, 'z', zl, ...
                        'X', r.X, 'Y', r.Y, 'dTot', r.dTot, 'dCh', r.dCh, 'flip', r.flip, 'dDiff', r.dDiff, ...
                        'dTotAvg', 100*(sum(Y) - sum(X))/max(sum(X), realmin), 'dChAvg', 100*max(abs(Y - X))/max(sum(X), realmin), 'Xtot', sum(r.X))]; %#ok<AGROW>
                end
            end
            sel = R(strcmp({R.iface}, ifs{i, 1}) & strcmp({R.het}, hets{h, 1}) & strcmp({R.inc}, cm.types{a}));
            fprintf('%-12s %-4s inc %-3s: single wave per-channel max %5.1f %% (total %+5.1f %%) | lambda-avg %5.1f %% | diffuse %.1e %% | flips <= %.0f %%\n', ...
                ifs{i, 1}, hets{h, 1}, cm.types{a}, max([sel.dCh]), max(abs([sel.dTot])), max([sel.dChAvg]), ...
                max([sel.dDiff]), max([sel.flip]));
        end
    end
end
save(fullfile(here, 'G61_coherence.mat'), 'R');
end

function r = one(M, cells, a, k, z, diffuse)
% exact vs MC forms for the incident wave a (lower medium) at (k, z); also the diffuse sum
w = M.omega;  I = M.iface;  p = k/w;  het = M.het{1};
F = lambLocalForms(M, 1, k, z);
[Qs, Qt] = chQ(M, z);
tr = @(H) cellfun(@(Q) real(trace(Q*H)), Qs).';
[Hex, Hmc, Na] = lambSingleScattererForms(M, cells, F, 1, a, p, z, het);
X = tr(Hex);  Y = tr(Hmc);
r.X = X;  r.Y = Y;  ref = max(sum(X), 1e-9*real(trace(Qt*Hmc)) + realmin);   % exact zero (e.g. SH, dlam only)
r.dTot = 100*(sum(Y) - sum(X))/ref;  r.dCh = 100*max(abs(Y - X))/ref;
r.flip = 100*max([F.fin(a), F.fout(a)])/max(real(trace(Qt*F.Hin{a})), eps);
r.Na = Na;  r.dDiff = NaN;
if ~diffuse, return, end
% diffuse: every propagating incident state of both media, flux-normalised
Dex = zeros(9);  Dmc = zeros(9);
for mm = 1:numel(cells)
    for b = 1:numel(cells(mm).types)
        if k >= w/cells(mm).c(b)*(1 - 1e-12), continue, end
        [He, Hm, Nb] = lambSingleScattererForms(M, cells, F, mm, b, p, z, het);
        Dex = Dex + He/Nb;  Dmc = Dmc + Hm/Nb;
    end
end
r.dDiff = 100*max(abs(tr(Dmc) - tr(Dex)))/sum(tr(Dex));
end

function [Qs, Qt] = chQ(M, z)
% channel forms at z, cached (they depend on the interface and z only)
persistent C
if isempty(C), C = containers.Map(); end
key = sprintf('%s_%.12g_%.12g', M.iface.kind, M.iface.lower.alpha, z);
if ~isKey(C, key)
    Qc = lamb.rte.channelQ(M.T, M.kb1*z, M.omega);
    Qs = [struct2cell(Qc.body); Qc.iw(:)];  Qt = zeros(9);  for q = 1:numel(Qs), Qt = Qt + Qs{q}; end
    C(key) = {Qs, Qt};
end
v = C(key);  Qs = v{1};  Qt = v{2};
end
