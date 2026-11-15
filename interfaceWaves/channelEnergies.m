function E = channelEnergies(P, model, Etot)
%CHANNELENERGIES  Energy per channel of a particle set, for either engine.
%   E = channelEnergies(P, model, Etot)
%   model  LambModel (Lamb engine) or a MaterialClass / cell of MaterialClass (Zoeppritz engine)
%   Etot   normalisation (default: Lamb, the alive energy sum(P.E); MaterialClass, P.N)
%   E.body  struct, one field per body channel: P1 SV1 SH1 in medium 1 (z > 0, incidence side),
%           P2 SV2 SH2 in a solid medium 2, Pf in a fluid medium 2; SV/SH split by the
%           polarisation projected on the plane of incidence (normal z)
%   E.iw, E.leaky  interface-wave and leaky-wave energies (empty for the Zoeppritz engine)
if isa(model, 'LambModel')
    if nargin < 3 || isempty(Etot), Etot = sum(P.E(P.alive)); end
    side = P.side;  isP = P.mode == 1;  isS = P.mode == 2;  w = P.E;
    ch = model.chan;  names = {ch.name};  chSide = [ch.side];
    nIW = numel(model.iw);  nLK = numel(model.leaky);
else
    if ~iscell(model), model = {model}; end
    if nargin < 3 || isempty(Etot), Etot = P.N; end
    side = ones(size(P.p));  if isfield(P, 'matIdx'), side = P.matIdx; end
    isP = P.p;  isS = ~P.p;  w = ones(size(P.p));
    names = {};  chSide = [];
    for k = 1:numel(model)
        if model{k}.vs == 0, names{end+1} = 'Pf'; chSide(end+1) = k; %#ok<AGROW>
        else, names = [names, sprintf('P%d', k), sprintf('SV%d', k), sprintf('SH%d', k)]; chSide = [chSide, k k k]; %#ok<AGROW>
        end
    end
    nIW = 0;  nLK = 0;
end
E.body = struct();
for k = unique(chSide)
    m = P.alive & side == k;
    mp = m & isP;  ms = m & isS;
    aSV2 = zeros(nnz(ms), 1);  aSH2 = aSV2;
    if any(ms)
        [eSV, eSH] = svshBasisRows(P.dir(ms,:), [0 0 1]);
        aSV2 = dot(P.perp(ms,:), eSV, 2).^2;  aSH2 = dot(P.perp(ms,:), eSH, 2).^2;
    end
    for n = names(chSide == k)
        switch n{1}(1:min(2, end))
            case {'P1', 'P2', 'Pf'}, e = sum(w(mp));
            case 'SV',               e = sum(w(ms).*aSV2);
            otherwise,               e = sum(w(ms).*aSH2);
        end
        E.body.(n{1}) = e/Etot;
    end
end
E.iw = zeros(1, nIW);  E.leaky = zeros(1, nLK);
for j = 1:nIW, E.iw(j) = sum(P.E(P.alive & P.mode == 10 + j))/Etot; end
for l = 1:nLK, E.leaky(l) = sum(P.E(P.alive & P.mode == 20 + l))/Etot; end
end
