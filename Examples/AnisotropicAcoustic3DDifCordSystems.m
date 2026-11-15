close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

titlecase = 'Comparison between different coordinate systems for 3D acoustic case with anisotropic scattering';
disp(['Testing ' titlecase ' ...']);

%%%%%%%%%%%%%%%%%%%  Cylindrical %%%%%%%%%%%%%%%%%%%%%%
clear geometry material

geometry = struct( 'type', 'fullspace', ...
                   'dimension', 3 , ...
                   'frame', 'cylindrical' );

source = struct( 'numberParticles', 1e6, ...
                 'type', 'point', ...        % 'point' (default) or 'plane'
                 'position', [0 0 0], ...    % always in cartesian frame
                 'direction', 'uniform',...  % with point source: 'uniform' (default) or 'outgoing'; with plane source: 1='x', 2='y', 3='z'
                 'lambda', 1e-4 );

observation = struct('x', 0:0.1:10, ...
                     'y', [-pi pi], ...
                     'z', [-1 1], ...
                     'directions', [0 pi], ...
                     'time', 0:0.05:20 );

cv = 10; ell = 0.5; % coefficient of variation, correlation length
freq = 1;
velo = 1;
material = MaterialClass( geometry, ...
                          freq, ...
                          true, ...          % true for acoustics
                          velo, ...          % average wave velocity
                          [cv cv]/100, ...   % coefficients of variation of kappa and rho.
                          0, ...             % correlation coefficient of kappa/rho
                          'Gauss', ...       % autocorrelation function
                          ell);              % correlation length
material.timeSteps = 0;

tic; obs_cyl = radiativeTransfer( geometry, source, material, observation ); toc;

%%%%%%%%%%%%%%%%%%%  Spherical %%%%%%%%%%%%%%%%%%%%%%

geometry.frame = 'spherical';

observation = struct('x', 0:0.1:10, ...
                     'y', [-pi pi], ...
                     'z', [-pi/2 pi/2], ...
                     'directions', [0 pi], ...
                     'time', observation.time );

tic; obs_sph = radiativeTransfer( geometry, source, material, observation ); toc;

%%%%%%%%%%%%%%%%%%%  Cartesian %%%%%%%%%%%%%%%%%%%%%%

geometry.frame = 'cartesian';

source.numberParticles = 4e6;

observation = struct('x', 0:0.1:10, ...
                     'y', [-1 1], ...
                     'z', [-1 1], ...
                     'directions', [0 pi], ...
                     'time', observation.time );

tic; obs_cart = radiativeTransfer( geometry, source, material, observation ); toc;

%%%%%%%%%%%%%%%%% Analytical %%%%%%%%%%%%%%%%%%%%%

EY = Comparison.randomWalkYoshimoto( geometry, source, material, observation );

%%%%%%%%%%%%%%%%% Plots %%%%%%%%%%%%%%%%%%%%%%%%%%
figure; hold on;
colororder([0 0 0; 0.85 0 0; 0 0.6 0.85; 0.93 0.6 0; 0.45 0.2 0.6; 0.4 0.4 0.4]);

j = 50;

E_sph = squeeze(obs_sph.energyDensity(j,:,:));

E_cyl = squeeze(obs_cyl.energyDensity(j,:,:));

E_car = squeeze(obs_cart.energyDensity(j,:,:));

plot(obs_sph.t, E_sph);
plot(obs_sph.t, E_cyl);
plot(obs_sph.t, E_car);
plot(obs_sph.t, EY(j,:),'LineWidth',2);
set(gca,'YScale','log');
legend('spherical','cylindrical','cartesian','Yoshimoto','location','best');
xlabel('Time'); ylabel('Energy density'); grid on; box on;

%% Radial profiles at a few instants, one line style per coordinate system
tSnap = [1 3 6 12];
its   = arrayfun(@(ts) find(obs_sph.t >= ts, 1), tSnap);
cols  = {'k', 'r', [0 0.6 0.85], [0.93 0.6 0]};
Eall  = {squeeze(obs_sph.energyDensity), squeeze(obs_cyl.energyDensity), ...
         squeeze(obs_cart.energyDensity), EY};
names = {'spherical', 'cylindrical', 'cartesian', 'Yoshimoto'};
sty   = {'-', '--', ':', '-.'};
figure('Position', [100 100 800 480]); hold on; grid on; box on;
for j = 1:numel(its)
    for m = 1:numel(Eall)
        plot(obs_sph.x, Eall{m}(:,its(j)), sty{m}, 'Color', cols{j}, 'LineWidth', 1.3, ...
            'DisplayName', sprintf('%s, t = %g', names{m}, obs_sph.t(its(j))));
    end
end
set(gca, 'YScale', 'log'); ylim(max(Eall{1}(:,its), [], 'all')*[1e-3 2]);
xlabel('Distance'); ylabel('Energy density'); legend('Location', 'eastoutside');
title('Radial profiles at a few instants');
