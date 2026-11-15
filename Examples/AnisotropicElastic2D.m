close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

titlecase = '2D elastic case with anisotropic scattering';
disp(['Testing ' titlecase ' ...']);

geometry = struct( 'dimension', 2 );

source = struct('numberParticles', 5e6, ...
                'position', [0 0], ...
                'polarization', 'P', ...
                'lambda', 0.002);

% Random medium properties
freq = 2; % in Hz
material = MaterialClass(geometry, ...
    freq, ...            % frequency
    false, ...           % true for acoustics  
    [6 6/sqrt(3)], ...   % velocities of pressure and shear waves
    [0.1 0.1 0.05], ...  % coefficients of variation of lambda, mu (Lamé coefficients) and rho (density)
    [0. 0. 0.], ...         % correlation coefficients between (lambda,mu), (lambda,rho), and (mu,rho)
    'exp', ...           % autocorrelation function
    10);                 % correlation length

material = MaterialClass.prepareSigma( material, geometry.dimension );

% No intrinsic attenuation
material.Q = [Inf Inf];

observation = struct('x',0:1:10, ...
                     'y',[-pi pi], ...
                     'directions',[0 pi], ...
                     'time',0:0.01:1.5);

inds = [6 7 8]; % index of the desired observation points

% running our code, Monte Carlo-based
obs = radiativeTransfer( geometry, source, material, observation );

Ep = squeeze(obs.energyDensity(:,:,:,1));
Es = squeeze(obs.energyDensity(:,:,:,2));

% running Yoshimoto's Monte Carlo-based approach
EY = Comparison.randomWalkYoshimoto( geometry, source, material, observation, false );

% comparison of P energy densities
figure; hold on; grid on; box on;
h1 = semilogy( obs.t, Ep(inds,:), '-k');
h2 = semilogy( obs.t, EY(inds,:,1), '-r' );
set(gca, 'YScale', 'log');
legend( [h1(1), h2(1)], {'Monte Carlo (our code)', 'Monte Carlo (Yoshimoto 2000)'},'FontSize',12);
xlabel('Lapse Time [s]')
ylabel('P-wave energy densities at different source-station distances')
title(titlecase);

% comparison of S energy densities
figure; hold on; grid on; box on;
h1 = semilogy( obs.t, Es(inds,:), '-k');
h2 = semilogy( obs.t, EY(inds,:,2), '-r' );
set(gca, 'YScale', 'log');
legend([h1(1), h2(1)],{'Monte Carlo (our code)', 'Monte Carlo (Yoshimoto 2000)'},'FontSize',12);
xlabel('Lapse Time [s]')
ylabel('S-wave energy densities at different source-station distances')
title(titlecase);

%% Radial profiles at a few instants, snapshots and movie
makeMovie = true;                          % animated GIF in tempdirGif/
tSnap = [0.3 0.6 0.9 1.4];
its   = arrayfun(@(ts) find(obs.t >= ts, 1), tSnap);
cols  = {'k', 'r', [0 0.6 0.85], [0.93 0.6 0]};
figure('Position', [100 100 1120 420]);
subplot(1,2,1); hold on; grid on; box on;
for j = 1:numel(its)
    plot(obs.x, Ep(:,its(j)), '-', 'Color', cols{j}, 'LineWidth', 1.4, ...
        'DisplayName', sprintf('Monte Carlo, t = %g s', obs.t(its(j))));
    plot(obs.x, EY(:,its(j),1), '--', 'Color', cols{j}, 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Yoshimoto, t = %g s', obs.t(its(j))));
end
set(gca, 'YScale', 'log'); ylim(max(Ep(:,its), [], 'all')*[1e-4 2]);
xlabel('Distance [km]'); ylabel('P-wave energy density'); legend('Location', 'northeast');
title('P waves: radial profiles');
subplot(1,2,2); hold on; grid on; box on;
for j = 1:numel(its)
    plot(obs.x, Es(:,its(j)), '-', 'Color', cols{j}, 'LineWidth', 1.4, ...
        'DisplayName', sprintf('Monte Carlo, t = %g s', obs.t(its(j))));
    plot(obs.x, EY(:,its(j),2), '--', 'Color', cols{j}, 'LineWidth', 1.2, ...
        'DisplayName', sprintf('Yoshimoto, t = %g s', obs.t(its(j))));
end
set(gca, 'YScale', 'log'); ylim(max(Es(:,its), [], 'all')*[1e-4 2]);
xlabel('Distance [km]'); ylabel('S-wave energy density'); legend('Location', 'northeast');
title('S waves: radial profiles');

gifFile = '';
if makeMovie, gifFile = gifPath('AnisotropicElastic2D'); end
plotMeridianSlices(observation.x, [-pi/2 pi/2], obs.t, ...
    cat(4, reshape(Ep, size(Ep,1), 1, []), reshape(Es, size(Es,1), 1, [])), ...
    titles={'P waves', 'S waves'}, snapshotTimes=tSnap, gifFile=gifFile, ...
    lengthScale=1, lengthUnit='km', axisLabels={'x','y'});
if makeMovie, fprintf('Movie written to %s\n', gifFile); end
