close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

titlecase = '3D acoustic case with anisotropic scattering';
disp(['Testing ' titlecase ' ...']);

% input data
geometry = struct( 'dimension', 3 );

source = struct( 'numberParticles', 1e6, ...
                 'position', [0 0 0], ...
                 'lambda', 2e-4 );

% Random medium properties
freq = 10; % in Hz
material = MaterialClass( geometry, ...
                          freq, ...
                          true, ...          % true for acoustics
                          1, ...             % average wave velocity
                          [0.1 0.2], ...     % coefficients of variation of kappa and rho.
                          -0.5, ...          % correlation coefficient of kappa/rho
                          'exp', ...         % autocorrelation function
                          0.1);              % correlation length

observation = struct( 'x', 0:0.1:10, ...
                      'y', [-pi pi], ...
                      'z', [-pi/2 pi/2], ...
                      'directions', [0 pi], ...
                      'time', 0:0.02:20, ...  % observation times
                      'Ndir', 10 );           % number of bins for directions

inds = [20 50 80]; % index of the desired observation points

% running our code, Monte Carlo-based
obs = radiativeTransfer( geometry, source, material, observation );

Eus = squeeze(obs.energyDensity);

% running Yoshimoto's Monte Carlo-based approach
EY = Comparison.randomWalkYoshimoto( geometry, source, material, observation );

% comparison
figure; hold on; grid on; box on;
h1 = semilogy( obs.t, Eus(inds,:), '-k' );
h2 = semilogy( obs.t, EY(inds,:), '-r' );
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
if makeMovie, gifFile = gifPath('AnisotropicAcoustic3D'); end
plotMeridianSlices(observation.x, [-pi/2 pi/2], obs.t, reshape(Eus, size(Eus,1), 1, []), ...
    titles={'Monte Carlo'}, snapshotTimes=tSnap, gifFile=gifFile, ...
    lengthScale=1, lengthUnit='m', axisLabels={'x','z'});
if makeMovie, fprintf('Movie written to %s\n', gifFile); end
