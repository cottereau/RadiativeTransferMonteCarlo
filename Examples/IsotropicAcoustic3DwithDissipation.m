close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

titlecase = '3D acoustic isotropic scattering with Q-based absorption';
disp(['Testing ' titlecase ' ...']);

% Input data
geometry = struct('dimension', 3);

source = struct('numberParticles', 1e6, ...
                'position', [0 0 0], ...
                'lambda', 2e-4);

material = MaterialClass.preset(1);
material.Frequency = 10; % Hz

% intrinsic attenuation
material.Q = 100;

observation = struct('x', 0:0.1:10, ...
                     'y', [-pi pi], ...
                     'z', [-pi/2 pi/2], ...
                     'directions', [0 pi], ...
                     'time', 0:0.05:20);

inds = [20 50 80];

% running our code, Monte Carlo-based
obs = radiativeTransfer(geometry, source, material, observation);

Eus = squeeze(obs.energyDensity);

% computing Paasschens solution
[EP, Ediff] = Comparison.analyticalPaasschens(material, observation, geometry);

% visual comparison
figure; hold on; grid on; box on;

h1 = semilogy(obs.t, Eus(inds,:), '-k', 'LineWidth', 1.1);
h2 = semilogy(obs.t, EP(inds,:), '-r', 'LineWidth', 1.1);
h3 = semilogy(obs.t, Ediff(inds,:), ':', 'Color',[0 0.6 0.85], 'LineWidth', 1.5);

set(gca, 'YScale', 'log');
ylim([1e-8 1]);

legend([h1(1), h2(1), h3(1)], ...
    {'Monte Carlo (our code)', ...
     'Analytical Paasschens with dissipation', ...
     'Diffusion approximation with dissipation'}, ...
     'FontSize', 12, 'Location', 'best');

xlabel('Lapse time [s]');
ylabel('Integrated energy density');
title(titlecase);

%% Radial profiles at a few instants, snapshots and movie
makeMovie = true;                          % animated GIF in tempdirGif/
tSnap = [1 3 6 12];
its   = arrayfun(@(ts) find(obs.t >= ts, 1), tSnap);
cols  = {'k', 'r', [0 0.6 0.85], [0.93 0.6 0]};
figure('Position', [100 100 560 420]);
subplot(1,1,1); hold on; grid on; box on;
for j = 1:numel(its)
    plot(obs.x, Eus(:,its(j)), '-', 'Color', cols{j}, 'LineWidth', 1.4, ...
        'DisplayName', sprintf('Monte Carlo, t = %g s', obs.t(its(j))));
    plot(obs.x, EP(:,its(j)), '--', 'Color', cols{j}, 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Paasschens, t = %g s', obs.t(its(j))));
end
set(gca, 'YScale', 'log'); ylim(max(Eus(:,its), [], 'all')*[1e-4 2]);
xlabel('Distance [m]'); ylabel('Energy density'); legend('Location', 'northeast');
title([titlecase ': radial profiles']);

gifFile = '';
if makeMovie, gifFile = gifPath('IsotropicAcoustic3DwithDissipation'); end
plotMeridianSlices(observation.x, [-pi/2 pi/2], obs.t, reshape(Eus, size(Eus,1), 1, []), ...
    titles={'Monte Carlo'}, snapshotTimes=tSnap, gifFile=gifFile, ...
    lengthScale=1, lengthUnit='m', axisLabels={'x','z'});
if makeMovie, fprintf('Movie written to %s\n', gifFile); end
