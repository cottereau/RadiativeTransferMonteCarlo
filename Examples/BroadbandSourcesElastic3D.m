% BroadbandSourcesElastic3D  Two physical sources in a 3-D elastic random medium.
%
%  A P source (explosion, isotropic moment tensor, Ricker) and an S source
%  (double couple, ES/EP = 1.5 (vp/vs)^5, external sampled waveform) fire at
%  the origin of a Gaussian random medium (10 % fluctuations of lambda, mu
%  and rho). Each source spectrum is split into frequency bands; the
%  frequency-dependent Born scattering is solved at a few response
%  frequencies and the bands are composed in physical joules
%  (radiativeTransferBroadband). The two sources are incoherent, so their
%  energies add.
%
%  Check: the all-space P and S energies follow, band by band, the exact
%  two-state conversion ODE dE/dt = Sigma E (modalRelaxation), which tends to
%  the equipartition ratio ES/EP = 2 (vp/vs)^3.
%
%  Plots: energy partition, time traces at a few distances, radial profiles
%  at a few instants, and P/S snapshots on the x-z plane with the two
%  sources placed 16 km apart (azimuthal average; incoherent sources in an
%  unbounded homogeneous medium add after translation, so no new run is
%  needed). With makeMovie = true an animated GIF goes to tempdirGif/.

close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

makeMovie = true;                          % animated GIF of the x-z plane
titlecase = '3D elastic, explosion (Ricker) + double couple (external waveform), Gaussian medium';
disp(['Testing ' titlecase ' ...']);

vp = 4000; vs = 2000; rho = 2500;          % background medium (SI)
geometry = struct('dimension', 3, 'frame', 'spherical');

% Gaussian random medium: cv of lambda, mu, rho = 10 %, uncorrelated, a = 50 m
newMaterial = @(f) gaussianMaterial(f, vp, vs, rho);

% Source 1, P: explosion with a Ricker wavelet (f0 = 10 Hz)
N = 5e5;                                   % particles per band and mode
srcP  = sourceMomentTensor(1e9*eye(3), vp, vs, rho, struct('numberParticles', N));
waveP = sourceTimeFunction('ricker', struct('f0', 10, 'delay', 0.5));

% Source 2, S: double couple with an external (sampled) source time function.
% Replace tExt/sExt by recorded data, e.g. readmatrix('mySource.csv'); the
% samples must start and end at zero.
tExt = 2 + linspace(0, 0.6, 241);         % absolute times [s]
sExt = sin(2*pi*7*(tExt-2)) .* sin(pi*(tExt-2)/0.6).^2;
sExt([1 end]) = 0;
srcS  = sourceMomentTensor(1e9*[0 1 0; 1 0 0; 0 0 0], vp, vs, rho, ...
                           struct('numberParticles', N));
waveS = sourceTimeFunction('sampled', struct('time', tExt, 'values', sExt));

observation = struct('x', 0:500:30000, ...      % radius bins [m]
                     'y', [-pi pi], ...
                     'z', linspace(-pi/2, pi/2, 13), ...  % 15 deg elevation bins
                     'directions', [0 pi], ...
                     'time', 0:0.05:10);

% Unit responses at a few frequencies, interpolated onto the source bands
fResp = [3 5 7 9 11 14 17 21 26 32];
opts = struct('responseFrequencies', fResp, 'bandOptions', struct('maxNodes', 4096), ...
              'maxRuns', 2*numel(fResp), 'maxTotalParticles', 2*numel(fResp)*N);

spec = {sourceEnergySpectrum(srcP, waveP), sourceEnergySpectrum(srcS, waveS)};
for k = 1:2
    out{k}   = radiativeTransferBroadband(geometry, spec{k}, newMaterial, observation, opts); %#ok<SAGROW>
    model{k} = modalRelaxation(out{k}.responseBands, out{k}.materialMetadata, out{k}.t); %#ok<SAGROW>
    fprintf('Source %d: EP = %.4g J, ES = %.4g J, event time %.3f s\n', ...
        k, spec{k}.energy(1), spec{k}.energy(2), spec{k}.eventTime);
end

t     = out{1}.t(:);
Eall  = out{1}.aliveEnergy + out{2}.aliveEnergy;      % all-space P/S energy [J]
Eode  = model{1}.energy + model{2}.energy;
Etot  = sum(spec{1}.energy) + sum(spec{2}.energy);
late  = t > spec{2}.eventTime + 0.5;
err   = max(abs(Eall(late,:) - Eode(late,:)), [], 'all') / Etot;
fprintf('Max deviation from the conversion ODE: %.2f %% of the total energy\n', 100*err);
assert(err < 0.03, 'Monte Carlo P/S energies deviate from the conversion ODE.');

%%%%%%%%%%%%%%%%% Plots %%%%%%%%%%%%%%%%%%%%%%%%%%
cS = [0 0.6 0.85];
tw = linspace(-0.2, 3, 2000);
figure;
subplot(2,1,1); hold on; grid on; box on;
plot(tw, waveP.value(tw)/max(abs(waveP.value(tw))), 'k-', 'LineWidth', 1.4);
plot(tw, waveS.value(tw)/max(abs(waveS.value(tw))), 'r-', 'LineWidth', 1.4);
xlabel('Time [s]'); ylabel('Normalized s(t)');
legend('P source: Ricker 10 Hz', 'S source: external samples'); title('Source time functions');
subplot(2,1,2); hold on; grid on; box on;
f = linspace(0.1, 40, 400); w = 2*pi*f;
plot(f, spec{1}.perHzP(f), 'k-', 'LineWidth', 1.4);
plot(f, spec{2}.perHzP(f), 'r--', 'LineWidth', 1.2);
plot(f, spec{2}.perHzS(f), 'r-', 'LineWidth', 1.4);
xline(fResp, ':', 'Color', [0.5 0.5 0.5]);
xlabel('Frequency [Hz]'); ylabel('Energy spectrum [J/Hz]');
legend('Explosion, P', 'Double couple, P', 'Double couple, S', 'Response frequencies');
title('Radiated energy spectra');

figure; hold on; grid on; box on;
plot(t, Eall(:,1), 'k-', 'LineWidth', 1.6);
plot(t, Eall(:,2), 'r-', 'LineWidth', 1.6);
plot(t, Eode(:,1), '--', 'Color', cS, 'LineWidth', 1.4);
plot(t, Eode(:,2), '--', 'Color', [0.93 0.6 0], 'LineWidth', 1.4);
xlabel('Lapse time [s]'); ylabel('All-space energy [J]');
legend('P, Monte Carlo', 'S, Monte Carlo', 'P, conversion ODE', 'S, conversion ODE', 'Location', 'east');
title(titlecase);

figure; hold on; grid on; box on;
plot(t, Eall(:,2)./Eall(:,1), 'k-', 'LineWidth', 1.6);
plot(t, Eode(:,2)./Eode(:,1), '--', 'Color', cS, 'LineWidth', 1.4);
yline(2*(vp/vs)^3, 'r:', 'LineWidth', 1.4);
set(gca, 'YScale', 'log'); xlabel('Lapse time [s]'); ylabel('E_S / E_P');
legend('Monte Carlo', 'Conversion ODE', 'Equipartition 2(v_P/v_S)^3', 'Location', 'southeast');
title('Energy partition');

% energy density per mode, both sources (r x elevation x t)
V     = out{1}.cellMeasure;                                % r x elevation [m^3]
EP    = out{1}.energyDensity(:,:,:,1) + out{2}.energyDensity(:,:,:,1);
ES    = out{1}.energyDensity(:,:,:,2) + out{2}.energyDensity(:,:,:,2);
shell = @(E) squeeze(sum(E.*V, 2) ./ sum(V, 2));           % shell average, r x t
Er    = {shell(EP), shell(ES)};
r     = (observation.x(1:end-1) + observation.x(2:end))/2;
mode  = {'P', 'S'};
cols  = {'k', 'r', cS, [0.93 0.6 0]};

% time traces at a few distances
ind = [6 16 30];
figure('Position', [100 100 1000 400]);
for m = 1:2
    subplot(1,2,m); hold on; grid on; box on;
    for j = 1:numel(ind)
        plot(t, Er{m}(ind(j),:), 'Color', cols{j}, 'LineWidth', 1.4);
    end
    set(gca, 'YScale', 'log'); ylim(max(Er{m}(ind,:), [], 'all')*[1e-4 2]);
    xline([spec{1}.eventTime spec{2}.eventTime], ':', {'explosion', 'double couple'});
    xlabel('Lapse time [s]'); ylabel('Energy density [J/m^3]');
    legend(arrayfun(@(x) sprintf('r = %.1f km', x/1e3), r(ind), 'UniformOutput', false));
    title(['Envelopes, ' mode{m} ' energy (both sources)']);
end

% radial profiles at a few instants
tSnap = [1.5 3 5 8];
figure('Position', [100 100 1000 400]);
for m = 1:2
    subplot(1,2,m); hold on; grid on; box on;
    for j = 1:numel(tSnap)
        [~, it] = min(abs(t - tSnap(j)));
        plot(r/1e3, Er{m}(:,it), 'Color', cols{j}, 'LineWidth', 1.4, ...
            'DisplayName', sprintf('t = %.1f s', t(it)));
    end
    set(gca, 'YScale', 'log'); ylim(max(Er{m}(:,t >= tSnap(1)), [], 'all')*[1e-5 2]);
    xlabel('Distance [km]'); ylabel('Energy density [J/m^3]'); legend;
    title(['Radial profiles, ' mode{m} ' energy (both sources)']);
end

% both sources on the x-z plane, explosion at x = -8 km, double couple at +8 km
gifFile = '';
if makeMovie, gifFile = gifPath('BroadbandSourcesElastic3D'); end
plotMeridianSlices(observation.x, observation.z, t, ...
    cat(5, out{1}.energyDensity, out{2}.energyDensity), ...
    titles={'P energy', 'S energy'}, positions=[-8e3 0; 8e3 0], ...
    snapshotTimes=tSnap, gifFile=gifFile);
if makeMovie, fprintf('Movie written to %s\n', gifFile); end

function mat = gaussianMaterial(f, vp, vs, rho)
mat = MaterialClass(struct('dimension',3), f, false, [vp vs], ...
                    [0.1 0.1 0.1], [0 0 0], 'gaussian', 50);
mat.rho = rho;
mat.Q = [Inf Inf];
end
