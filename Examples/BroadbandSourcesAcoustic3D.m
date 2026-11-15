% BroadbandSourcesAcoustic3D  Two physical sources in a 3-D acoustic random medium.
%
%  A monopole (volume injection, Ricker) and a vertical dipole (point force,
%  external sampled waveform) fire at the origin of an exponentially
%  correlated random medium (10 % fluctuations of kappa and rho). Each
%  source spectrum is split into frequency bands; the frequency-dependent
%  Born scattering is solved at a few response frequencies and the bands are
%  composed in physical joules (radiativeTransferBroadband). The two sources
%  are incoherent, so their energies add.
%
%  Observation: energy density in the polar caps (|elevation| > 45 deg) and
%  in the equatorial band. The monopole stays isotropic (ratio 1). The dipole
%  radiates as cos^2(theta), cap/band ratio 4.41 for the direct wave; the
%  scattering, anisotropic for this medium, takes the ratio back towards 1
%  on the scale of the transport mean free time.
%
%  Plots: cap/band ratio, time traces at a few distances, radial profiles at
%  a few instants (caps vs band), and snapshots on the x-z plane with the two
%  sources placed 10 km apart (incoherent sources in an unbounded homogeneous
%  medium add after translation, so no new run is needed). With
%  makeMovie = true an animated GIF goes to tempdirGif/.

close all
clearvars
clc
legendToggle                               % click a legend entry to hide/show it

makeMovie = true;                          % animated GIF of the x-z plane
titlecase = '3D acoustic, monopole (Ricker) + dipole (external waveform), exponential medium';
disp(['Testing ' titlecase ' ...']);

c = 1500; rho = 1000;                      % background medium (SI)
geometry = struct('dimension', 3, 'frame', 'spherical');

% Exponential random medium: cv of kappa and rho = 10 %, uncorrelated, a = 50 m
newMaterial = @(f) exponentialMaterial(f, c, rho);

% Source 1: monopole Q = 1 m^3/s with a Ricker wavelet (f0 = 10 Hz)
N = 5e5;                                   % particles per band
srcM  = sourceAcoustic(1, [], c, rho, struct('numberParticles', N));
waveM = sourceTimeFunction('ricker', struct('f0', 10, 'delay', 0.1));

% Source 2: vertical dipole (force rho*c*Q along z) with an external
% (sampled) source time function. Replace tExt/sExt by recorded data, e.g.
% readmatrix('mySource.csv'); the samples must start and end at zero.
tExt = 2 + linspace(0, 0.6, 241);         % absolute times [s]
sExt = sin(2*pi*7*(tExt-2)) .* sin(pi*(tExt-2)/0.6).^2;
sExt([1 end]) = 0;
srcD  = sourceAcoustic(0, [0 0 rho*c], c, rho, struct('numberParticles', N));
waveD = sourceTimeFunction('sampled', struct('time', tExt, 'values', sExt));

observation = struct('x', 0:250:15000, ...             % radius bins [m]
                     'y', [-pi pi], ...                 % azimuth
                     'z', linspace(-pi/2, pi/2, 13), ...  % 15 deg elevation bins
                     'directions', [0 pi], ...
                     'time', 0:0.05:10);

% Unit responses at a few frequencies, interpolated onto the source bands
fResp = [3 5 7 9 11 14 17 21 26 32];
opts = struct('responseFrequencies', fResp, 'bandOptions', struct('maxNodes', 4096), ...
              'maxRuns', numel(fResp), 'maxTotalParticles', numel(fResp)*N);

spec = {sourceEnergySpectrum(srcM, waveM), sourceEnergySpectrum(srcD, waveD)};
for k = 1:2
    out{k} = radiativeTransferBroadband(geometry, spec{k}, newMaterial, observation, opts); %#ok<SAGROW>
    fprintf('Source %d: E = %.4g J, event time %.3f s\n', k, spec{k}.energy(1), spec{k}.eventTime);
end
for j = 1:numel(fResp)
    m = out{1}.materialMetadata(j);
    fprintf('  f = %4.1f Hz: mean free time %.3g s\n', fResp(j), m.meanFreeTime);
end

t    = out{1}.t(:);
Etot = spec{1}.energy(1) + spec{2}.energy(1);
Eall = out{1}.aliveEnergy + out{2}.aliveEnergy;
Eemi = out{1}.emittedEnergy + out{2}.emittedEnergy;
assert(max(abs(Eall - Eemi)) < 1e-9*Etot, 'Energy is not conserved.');

% cap (|elevation| > 45 deg) / band energy-density ratio per source
elc   = (observation.z(1:end-1) + observation.z(2:end))/2;
isCap = abs(elc) > pi/4;
V     = out{1}.cellMeasure;                                % r x elevation [m^3]
avg   = @(E, sel) squeeze(sum(E(:,sel,:).*V(:,sel), 2) ./ sum(V(:,sel), 2));          % r x t
vmean = @(E, sel) squeeze(sum(E(:,sel,:).*V(:,sel), [1 2])) / sum(V(:,sel), 'all');  % t x 1
ratio = zeros(numel(t), 2);
for k = 1:2
    E = out{k}.energyDensity;                              % r x elevation x t
    ratio(:,k) = vmean(E, isCap) ./ max(vmean(E, ~isCap), realmin);
end
on = @(k) t > spec{k}.eventTime + 0.2;
fprintf('Monopole cap/band ratio: %.3f +- %.3f\n', mean(ratio(on(1),1)), std(ratio(on(1),1)));
assert(abs(mean(ratio(on(1),1)) - 1) < 0.05, 'The monopole is not isotropic.');
fprintf('Dipole cap/band ratio: %.2f just after emission, %.2f at %.0f s\n', ...
    ratio(find(on(2),1),2), ratio(end,2), t(end));

%%%%%%%%%%%%%%%%% Plots %%%%%%%%%%%%%%%%%%%%%%%%%%
cS = [0 0.6 0.85];
tw = linspace(-0.2, 3, 2000);
figure;
subplot(2,1,1); hold on; grid on; box on;
plot(tw, waveM.value(tw)/max(abs(waveM.value(tw))), 'k-', 'LineWidth', 1.4);
plot(tw, waveD.value(tw)/max(abs(waveD.value(tw))), 'r-', 'LineWidth', 1.4);
xlabel('Time [s]'); ylabel('Normalized s(t)');
legend('Monopole: Ricker 10 Hz', 'Dipole: external samples'); title('Source time functions');
subplot(2,1,2); hold on; grid on; box on;
f = linspace(0.1, 40, 400);
plot(f, spec{1}.perHzP(f), 'k-', 'LineWidth', 1.4);
plot(f, spec{2}.perHzP(f), 'r-', 'LineWidth', 1.4);
xline(fResp, ':', 'Color', [0.5 0.5 0.5]);
xlabel('Frequency [Hz]'); ylabel('Energy spectrum [J/Hz]');
legend('Monopole', 'Dipole', 'Response frequencies'); title('Radiated energy spectra');

figure; hold on; grid on; box on;
plot(t, ratio(:,1), 'k-', 'LineWidth', 1.6);
plot(t, ratio(:,2), 'r-', 'LineWidth', 1.6);
yline(4.41, ':', 'Color', cS, 'LineWidth', 1.4);
yline(1, '--', 'Color', [0.93 0.6 0], 'LineWidth', 1.4);
xlabel('Lapse time [s]'); ylabel('Energy density, polar caps / equatorial band');
legend('Monopole', 'Dipole', 'Dipole direct wave (cos^2)', 'Isotropic', 'Location', 'northeast');
title(titlecase);

r    = (observation.x(1:end-1) + observation.x(2:end))/2;
src  = {'Monopole', 'Dipole'};
cols = {'k', 'r', cS, [0.93 0.6 0]};

% time traces at a few distances: polar caps (solid) and equatorial band (dashed)
ind = [8 24 48];
figure('Position', [100 100 1000 400]);
for k = 1:2
    subplot(1,2,k); hold on; grid on; box on;
    Ecap = avg(out{k}.energyDensity, isCap); Eband = avg(out{k}.energyDensity, ~isCap);
    for j = 1:numel(ind)
        plot(t, Ecap(ind(j),:), '-', 'Color', cols{j}, 'LineWidth', 1.4, ...
            'DisplayName', sprintf('r = %.1f km, caps', r(ind(j))/1e3));
        plot(t, Eband(ind(j),:), '--', 'Color', cols{j}, 'LineWidth', 1.2, ...
            'DisplayName', sprintf('r = %.1f km, band', r(ind(j))/1e3));
    end
    set(gca, 'YScale', 'log'); ylim(max(Ecap(ind,:), [], 'all')*[1e-4 2]);
    xlabel('Lapse time [s]'); ylabel('Energy density [J/m^3]'); legend('Location', 'northeast');
    title(['Envelopes, ' src{k}]);
end

% radial profiles at a few instants: caps (solid) and band (dashed)
tSnap = [1 3 5 9];
figure('Position', [100 100 1000 400]);
for k = 1:2
    subplot(1,2,k); hold on; grid on; box on;
    Ecap = avg(out{k}.energyDensity, isCap); Eband = avg(out{k}.energyDensity, ~isCap);
    for j = 1:numel(tSnap)
        [~, it] = min(abs(t - tSnap(j)));
        plot(r/1e3, Ecap(:,it), '-', 'Color', cols{j}, 'LineWidth', 1.4, ...
            'DisplayName', sprintf('t = %.1f s, caps', t(it)));
        plot(r/1e3, Eband(:,it), '--', 'Color', cols{j}, 'LineWidth', 1.2, ...
            'DisplayName', sprintf('t = %.1f s, band', t(it)));
    end
    set(gca, 'YScale', 'log'); ylim(max(Ecap(:,t >= tSnap(1)), [], 'all')*[1e-5 2]);
    xlabel('Distance [km]'); ylabel('Energy density [J/m^3]'); legend('Location', 'northeast');
    title(['Radial profiles, ' src{k}]);
end

% both sources on the x-z plane, monopole at x = -5 km, dipole at +5 km
gifFile = '';
if makeMovie, gifFile = gifPath('BroadbandSourcesAcoustic3D'); end
plotMeridianSlices(observation.x, observation.z, t, ...
    cat(5, out{1}.energyDensity, out{2}.energyDensity), ...
    titles={'Monopole (left) + dipole (right)'}, positions=[-5e3 0; 5e3 0], ...
    snapshotTimes=tSnap, gifFile=gifFile);
if makeMovie, fprintf('Movie written to %s\n', gifFile); end

function mat = exponentialMaterial(f, c, rho)
mat = MaterialClass(struct('dimension',3), f, true, c, [0.1 0.1], 0, 'exp', 50);
mat.rho = rho;
mat.Q = Inf;
end
