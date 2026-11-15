function plotEnergyHistoryLamb(ax, out, theory, titleStr)
%PLOTENERGYHISTORYLAMB  Ancient-style energy-vs-time tile, generalised to any channel count,
%   with the running body sum and grand total drawn alongside every individual channel.
%
%   plotEnergyHistoryLamb(ax, out, theory, titleStr)
%
%   out     an energyTimeSeries result: out.t, out.E (struct of 1-by-nTime vectors, one
%           per M.chan entry), out.iw, out.leaky (rows-by-nTime)
%   theory  struct with the SAME field names as out.E, plus .iw / .leaky (vectors matching
%           out.iw/out.leaky row count) -- the settled value each channel is expected to
%           reach, drawn as a dotted horizontal line in the same colour (NaN/missing: skip)
%
%   Besides the individual channels, two extra reference curves are always drawn:
%     - SIGMA body (dash-dot, grey):  P + SV + SH [+ P2 + SV2 + SH2 / Pf, as present]
%     - SIGMA total (dashed, black):  SIGMA body + every interface-wave + leaky channel
%   so a budget that does not close to 1 is visible directly on the curve, not just in the
%   console PASS/FAIL table -- this is the generalisation of
%   plotEnergyHistory past its hardcoded 7-column
%   (P1,SV1,SH1,P2,SV2,SH2,total) layout, which has no room for an interface-wave
%   channel.
%
%   See also ENERGYTIMESERIES, CHANNELENERGIES.
names = fieldnames(out.E);
nIW = size(out.iw, 1);  nLK = size(out.leaky, 1);
cols = lines(max(numel(names) + nIW, 1));

hold(ax, 'on');
h = gobjects(0); legNames = {};
bodySum = zeros(size(out.t));
ci = 0;
for n = names.'
    ci = ci + 1;
    plot(ax, out.t, out.E.(n{1}), '-', 'Color', cols(ci,:), 'LineWidth', 1.4);
    h(end+1) = plot(ax, NaN, NaN, '-', 'Color', cols(ci,:), 'LineWidth', 1.4); %#ok<AGROW>
    legNames{end+1} = strrep(n{1}, '_', '\_'); %#ok<AGROW>
    if isfield(theory, n{1}) && isfinite(theory.(n{1}))
        yline(ax, theory.(n{1}), ':', 'Color', cols(ci,:), 'LineWidth', 1.0);
    end
    bodySum = bodySum + out.E.(n{1});
end

ifSum = zeros(size(out.t));
for j = 1:nIW
    ci = ci + 1;
    plot(ax, out.t, out.iw(j,:), '-', 'Color', cols(ci,:), 'LineWidth', 1.4);
    h(end+1) = plot(ax, NaN, NaN, '-', 'Color', cols(ci,:), 'LineWidth', 1.4); %#ok<AGROW>
    legNames{end+1} = sprintf('iw%d', j); %#ok<AGROW>
    if isfield(theory, 'iw') && numel(theory.iw) >= j && isfinite(theory.iw(j))
        yline(ax, theory.iw(j), ':', 'Color', cols(ci,:), 'LineWidth', 1.0);
    end
    ifSum = ifSum + out.iw(j,:);
end
for l = 1:nLK
    ifSum = ifSum + out.leaky(l,:);
end
grandTotal = bodySum + ifSum;

plot(ax, out.t, bodySum, '-.', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.6);
h(end+1) = plot(ax, NaN, NaN, '-.', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.6);
legNames{end+1} = '\Sigma body (P+SV+SH[+..])';
if isfield(theory, 'bodySum') && isfinite(theory.bodySum)
    yline(ax, theory.bodySum, '-.', 'Color', [0.35 0.35 0.35], 'LineWidth', 1.0);
end

plot(ax, out.t, grandTotal, 'k--', 'LineWidth', 1.1);
h(end+1) = plot(ax, NaN, NaN, 'k--', 'LineWidth', 1.1);
legNames{end+1} = '\Sigma total (+interface)';
yline(ax, 1, 'k:', 'LineWidth', 0.8);

xlabel(ax, 't / t_{ref}');
ylabel(ax, 'energy fraction');
title(ax, titleStr);
ylim(ax, [-0.05 1.1]);
grid(ax, 'on'); box(ax, 'on');
legend(ax, h, legNames, 'Location', 'best', 'FontSize', 7);
hold(ax, 'off');
end
