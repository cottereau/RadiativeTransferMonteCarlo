% References:
%   - Nakahara, H. & Yoshimoto, K. (2011), Radiative transfer of elastic waves in
%     two-dimensional isotropic scattering media: semi-analytical approach for isotropic
%     source radiation, Earth Planets Space 63, 459-468. doi:10.5047/eps.2011.03.006
%   - Sato, H. (1994), Multiple isotropic scattering model including P-S conversions for the
%     seismogram envelope formation, Geophys. J. Int. 117, 487-494.
%     doi:10.1111/j.1365-246X.1994.tb03946.x

close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

titlecase = '3D elastic case with isotropic scattering';
disp(['Testing ' titlecase ' ...']);

geometry = struct( 'dimension', 3 );

source = struct( 'numberParticles', 1e6, ...
                 'position', [0 0 0], ...
                 'polarization', 'P', ...
                 'lambda', 0.002 );

material = MaterialClass.preset(3);

% No intrinsic attenuation
material.Q = [Inf Inf];

observation = struct('x', 0:0.1:20, ... % size of bins in space
                     'y', [-pi pi], ...
                     'z', [-pi/2 pi/2], ...
                     'directions', [0 pi], ...
                     'time', 0:0.01:10 );

d = geometry.dimension;
vp = material.vp; vs = material.vs;
K = vp/vs;
Sigmapp = 0.2*vp; Sigmaps = 0.2*vp; Sigmap = Sigmapp + Sigmaps;
Sigmasp = Sigmaps/((d-1)*K^d); Sigmass = Sigmap -Sigmasp;

material.sigma = {@(th) 1/(2*pi^(d/2)   /gamma(d/2))*ones(size(th))*Sigmapp, @(th) 1/(2*pi^(d/2)/gamma(d/2))*ones(size(th))*Sigmaps; ...
    @(th) 1/(2*pi^(d/2)/gamma(d/2))*ones(size(th))*Sigmasp, @(th) 1/(2*pi^(d/2)/gamma(d/2))*ones(size(th))*Sigmass};

Wsp = 0; % S to P wave energy ratio at the source

inds = [20 50 80]; % index of the desired observation points

% running our code, Monte Carlo-based
obs = radiativeTransfer( geometry, source, material, observation );

Ep = squeeze(obs.energyDensity(:,:,:,1));
Es = squeeze(obs.energyDensity(:,:,:,2));
Etotus = Ep + Es;

% running Yoshimoto's Monte Carlo-based approach
EY = Comparison.randomWalkYoshimoto( geometry, source, material, observation );
EtotY = sum(EY,3);

% computing semi-analytical solution (Nakahara 2011, Sato 1994)
Eanalytical = Comparison.analyticalEnergyIsotropicElastic(geometry, material, observation, obs.x(inds), Wsp);

% comparison of P energy densities
figure; hold on; grid on; box on;
h1 = semilogy( obs.t, Ep(inds,:), '-k' );
h2 = semilogy( obs.t, EY(inds,:,1), '-r' );
set(gca, 'YScale', 'log');
legend( [h1(1), h2(1)], {'Monte Carlo (our code)', 'Monte Carlo (Yoshimoto 2000)'},'FontSize',12);
xlabel('Lapse Time [s]');
ylabel('P-wave energy densities at different source-station distances')
title(titlecase);

% comparison of S energy densities
figure; hold on; grid on; box on;
h1 = semilogy( obs.t, Es(inds,:), '-k' );
h2 = semilogy( obs.t, EY(inds,:,2), '-r' );
set(gca, 'YScale', 'log');
legend( [h1(1), h2(1)], {'Monte Carlo (our code)', 'Monte Carlo (Yoshimoto 2000)'},'FontSize',12);
xlabel('Lapse Time [s]');
ylabel('S-wave energy densities at different source-station distances')
title(titlecase);

% comparison of total energy densities
figure; hold on; grid on; box on;
h1 = semilogy( obs.t, Etotus(inds,:), '-k' );
h2 = semilogy( obs.t, EtotY(inds,:), '-r' );
h3 = semilogy( obs.t, Eanalytical, '-', 'Color',[0 0.6 0.85], 'LineWidth', 1.5 );
set(gca, 'YScale', 'log');
legend( [h1(1), h2(1), h3(1)], {'Monte Carlo (our code)', ...
    'Monte Carlo (Yoshimoto 2000)','Analytical (Sato, 1994)'},'FontSize',12);
xlabel('Lapse Time [s]');
ylabel('Energy densities at different source-station distances')
currentYLim = ylim(gca);
ylim(gca, [1e-5 currentYLim(2)]);
title(titlecase);

%% Radial profiles at a few instants, snapshots and movie
makeMovie = true;                          % animated GIF in tempdirGif/
tSnap = [1 2.5 5 8];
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
if makeMovie, gifFile = gifPath('IsotropicElastic3D'); end
plotMeridianSlices(observation.x, [-pi/2 pi/2], obs.t, ...
    cat(4, reshape(Ep, size(Ep,1), 1, []), reshape(Es, size(Es,1), 1, [])), ...
    titles={'P waves', 'S waves'}, snapshotTimes=tSnap, gifFile=gifFile, ...
    lengthScale=1, lengthUnit='km', axisLabels={'x','z'});
if makeMovie, fprintf('Movie written to %s\n', gifFile); end
