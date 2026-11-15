function plotChannelsVsDepth(figTitle, depth_grid, theoryCurves, labels, testDepths, mcValues, xlabelStr)
%PLOTCHANNELSVSDEPTH  Theory (line) vs Monte Carlo (markers), per channel, vs SOURCE DEPTH.
%
%   Identical to plotChannels except the swept variable is
%   a source depth, not an incidence angle -- used by the Part B (Lamb point-source)
%   comparisons in this folder, where plotChannels's "incidence angle (deg)" x-label would be
%   wrong.
%
%   depth_grid / testDepths are taken AS GIVEN by the caller -- pass z_s/lambda_IW (the
%   interface wave's own wavelength: Rayleigh, Scholte or Stoneley, NOT the shear
%   wavelength) rather than raw metres, since that is the length scale the interface-wave
%   share of the emission actually depends on.
%
%   xlabelStr  optional x-axis label (default 'z_s / \lambda_{IW}')
%
%   See also PLOTCHANNELS (Examples/InterfaceCoefficients).
if nargin < 7 || isempty(xlabelStr), xlabelStr = 'z_s / \lambda_{IW}'; end
figure('Name', figTitle);
hold on
co = get(gca,'ColorOrder');
for c = 1:numel(labels)
    col = co(mod(c-1,size(co,1))+1,:);
    plot(depth_grid, theoryCurves{c}, '-o', 'Color', col, 'LineWidth', 1.4, ...
        'MarkerFaceColor', col, 'DisplayName', sprintf('%s (theory)', labels{c}));
    plot(testDepths{c}, mcValues{c}, 's', 'Color', col, 'MarkerFaceColor', 'w', ...
        'MarkerSize', 7, 'DisplayName', sprintf('%s (MC)', labels{c}));
end
hold off
grid on
xlabel(xlabelStr);
ylabel('energy fraction');
ylim([-0.05 1.05]);
legend('Location','best');
title(figTitle, 'Interpreter', 'none');
end
