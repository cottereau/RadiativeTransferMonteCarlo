close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

titlecase = '2D acoustic case with anisotropic scattering';
disp(['Testing ' titlecase ' ...']);

% input data
geometry = struct( 'dimension', 2 );

source = struct( 'numberParticles', 1e6, ...
                 'position', [0 0], ...
                 'lambda', 2e-4);

material = MaterialClass.preset(1);
% forward scattering regime (the user can change this)
material.sigma = {@(th) 1/4/pi*(1+4*cos(th).^4)};

observation = struct( 'x', 0:0.03:9, ...
                      'y', [-pi pi], ...
                      'directions', [0 pi], ...
                      'time', 0:0.02:20 );

inds = [60 150 240]; % index of the desired observation points

% running our code, Monte Carlo-based
obs = radiativeTransfer( geometry, source, material, observation );

Eus = squeeze(obs.energyDensity);

% running Yoshimoto's Monte Carlo-based approach
EY = Comparison.randomWalkYoshimoto( geometry, source, material, observation );

% visual comparison
figure; hold on; grid on; box on;
h1 = semilogy( obs.t, Eus(inds,:), '-k' );
h2 = semilogy( observation.time, EY(inds,:), '-r' );
set(gca, 'YScale', 'log'); ylim([1e-5 1]);
legend( [h1(1), h2(1)], ...
    {'Monte Carlo (our code)', 'Monte Carlo (Yoshimoto 2000)'},'FontSize',12);
xlabel('Lapse Time [s]');
ylabel('Integrated energy density at different source-station distances')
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
    plot(obs.x, EY(:,its(j)), '--', 'Color', cols{j}, 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Yoshimoto, t = %g s', obs.t(its(j))));
end
set(gca, 'YScale', 'log'); ylim(max(Eus(:,its), [], 'all')*[1e-4 2]);
xlabel('Distance [m]'); ylabel('Energy density'); legend('Location', 'northeast');
title([titlecase ': radial profiles']);

gifFile = '';
if makeMovie, gifFile = gifPath('AnisotropicAcoustic2D'); end
plotMeridianSlices(observation.x, [-pi/2 pi/2], obs.t, reshape(Eus, size(Eus,1), 1, []), ...
    titles={'Monte Carlo'}, snapshotTimes=tSnap, gifFile=gifFile, ...
    lengthScale=1, lengthUnit='m', axisLabels={'x','y'});
if makeMovie, fprintf('Movie written to %s\n', gifFile); end
