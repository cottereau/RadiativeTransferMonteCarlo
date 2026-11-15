%% Water layer over a monodisperse sphere medium, P source at the water surface
%
%  Geometry (z positive downwards):
%
%        z = 0     ---- free surface (water / air) --------------  * source
%                  water, no volume scattering
%        z = H     ==== water / composite interface ============
%                  acoustic composite: monodisperse spheres,
%                  Percus-Yevick correlation, volume scattering
%        z -> inf  (half-space, no bottom boundary)
%
%  Both media are fluids (vs = 0) and carry P only. The water/composite
%  interface is a fluid-fluid one (Snell's law and the impedance contrast
%  Z = rho*c, total reflection beyond the critical angle); there is no
%  shear anywhere.
%
%  The free surface at z = 0 is a fluid-vacuum boundary.
%  propagateParticleMultiMaterial reflects it specularly and never calls
%  Zoeppritz there -- a fluid against vacuum makes the Zoeppritz boundary
%  matrix singular (two zero-shear media at once), and there is nothing else
%  a fluid free surface can do anyway.
%
%  The composite scattering comes from the MONODISPERSE correlation:
%  SpectralLaw = 'monodispersesphere' solves the Percus-Yevick
%  Ornstein-Zernike closure for hard spheres and builds the PSDF from the
%  resulting S(k) (Torquato & Stell 1985, doi:10.1063/1.448475). That is a real packing
%  correlation, not independent scatterers: S(k) suppresses forward
%  scattering at the packing fraction used here. The fluctuations are those
%  of the compressibility kappa and of the density rho.
%
%  See also WATEROVERSPHEREMEDIUM (elastic composite),
%  PROPAGATEPARTICLEMULTIMATERIAL, MATERIALCLASS/MONODISPERSESPHERE.

clear; clc; rng(7);
legendToggle                               % click a legend entry to hide/show it

%% 1. Parameters
f0    = 500e3;          % Hz
H     = 0.040;          % m, water layer thickness
Dsph  = 8e-3;           % m, sphere diameter
phi   = 0.35;           % volume fraction of spheres
zsrc  = 0.002;          % m, source depth below the free surface
N     = 1e6/4;          % particles
Tend  = 200e-6;         % s
nOut  = 150;            % output times

%% 2. Water (fluid, no volume scattering)
water = MaterialClass;
water.d = 3;  
water.acoustics = false;
water.vp = 1480;  
water.vs = 0;  
water.rho = 1000;
water.Frequency = f0;
water.timeSteps = 0;
zeroSigma = @(theta) zeros(size(theta));
water.sigma = {zeroSigma zeroSigma; zeroSigma zeroSigma};  % the layer itself does not scatter
water.meanFreeTime = [Inf; Inf];
water.P2P = 1;  water.S2S = 1;
zeroInv = @(u) zeros(size(u));
water.invcdf = {zeroInv zeroInv; zeroInv zeroInv};

%% 3. Composite: acoustic, monodisperse spheres, Percus-Yevick correlation
% Effective sound speed for transport; the fluctuation statistics of the
% two-phase medium drive the scattering.
comp = MaterialClass;
comp.d = 3;
comp.acoustics = true;
comp.v   = 1000;            % sound speed, used by the acoustic scattering
comp.vp  = comp.v;          % multi-material propagation speed
comp.vs  = 0;               % fluid
comp.rho = 1000;
comp.Frequency = f0;
comp.coefficients_of_variation = [0.42 0.50];   % CV of kappa, rho
comp.correlation_coefficients  = 1;             % one indicator drives both
comp.SpectralLaw  = 'monodispersesphere';
comp.SpectralParam = struct('rhoS', phi, 'Diam', Dsph);
comp.getPSDF;                                          % Percus-Yevick -> PSDF
comp = MaterialClass.prepareSigma(comp, 3);

matArray = {water, comp};

fprintf('\n=== Water over monodisperse sphere medium ===\n');
fprintf('f0 = %.0f kHz\n', f0/1e3);
fprintf('water : vp = %.0f m/s, layer H = %.1f mm, lambda_P = %.2f mm\n', ...
    water.vp, 1e3*H, 1e3*water.vp/f0);
fprintf('spheres: D = %.1f mm, phi = %.2f, k_P*D = %.2f (resonant regime)\n', ...
    1e3*Dsph, phi, 2*pi*f0/comp.vp*Dsph);
fprintf('composite: c = %.0f m/s, Lc = %.2f mm\n', comp.v, 1e3*comp.CorrelationLength);
fprintf('  mean free path %.1f mm, transport mean free path %.1f mm\n', ...
    1e3*comp.v*comp.meanFreeTime, 1e3*comp.v*comp.transportMeanFreeTime);

%% 4. Geometry
geometry = struct('dimension',3,'frame','cartesian');
geometry.bnd(1) = struct('dir',3,'val',0,'type','reflective','mat',[]);  % water / air
geometry.bnd(2) = struct('dir',3,'val',H,'type','','mat',[1 2]);         % water / composite

%% 5. Source: isotropic P point source near the top of the water
% The upgoing half reflects off the free surface almost immediately, which
% is what a source just under a water surface really does.
P.N = N;
P.x = [zeros(N,2), zsrc*ones(N,1)];
c = 2*rand(N,1)-1;  ph = 2*pi*rand(N,1);  s = sqrt(1-c.^2);
P.dir  = [s.*cos(ph), s.*sin(ph), c];
P.perp = [-sin(ph), cos(ph), zeros(N,1)];
P.p    = true(N,1);                    % P source
P.alive = true(N,1);
P.t = zeros(N,1);
P.matIdx = ones(N,1);                  % starts in the water

%% 6. Propagate, recording energy by region
tVec = linspace(0, Tend, nOut);

zEdges = linspace(0, 0.30, 121);  zc = 0.5*(zEdges(1:end-1)+zEdges(2:end));

% Receiver array on the surface: 128 sensors, 64 each side of the source, in
% the y = 0 plane. Everything they see after the direct arrival and the
% specular interface echo came back up out of the heterogeneous medium.
dxs    = 1e-3;                                   % sensor pitch, m
xs     = dxs*[-(63.5:-1:0.5), (0.5:1:63.5)];     % 128 positions, none at x = 0
sEdges = [xs - dxs/2, xs(end)+dxs/2];
ysl    = 5e-3;                                   % half-thickness in y of a sensor cell
zsens  = 5e-3;                                   % sensor cells span 0 <= z <= zsens

xEdges = linspace(-0.15, 0.15, 121);
zgEdges = linspace(0, 0.30, 121);
xg = 0.5*(xEdges(1:end-1)+xEdges(2:end));
zg = 0.5*(zgEdges(1:end-1)+zgEdges(2:end));
slab = 0.01;

fprintf('\npropagating %g particles over %d output times...\n', N, nOut);
tic
observation = struct('time', tVec, 'observer', @(Q,t) waterObserver(Q, zEdges, ...
    sEdges, ysl, zsens, xEdges, zgEdges, slab));
obs = radiativeTransfer(geometry, struct('type','particles','particles',P), matArray, ...
    observation, struct('keepParticles', true));
toc
O = obs.observed;                                    % per-particle sums / N
nz = numel(zc);  ns = numel(xs);  ng = numel(xg)*numel(zg);
Ebud   = O(:, 1:2);                                  % water | composite
Ez     = O(:, 2+(1:nz));                             % depth profile, both media
Esens  = O(:, 2+nz+(1:ns));                          % receiver array
frames = reshape(O(:, 2+nz+ns+(1:ng)), nOut, numel(xg), numel(zg));
P = obs.particles;
for it = max(1,round(nOut/10)):max(1,round(nOut/10)):nOut
    fprintf('  %3.0f%%  water %.3f | composite %.3f\n', 100*it/nOut, Ebud(it,1), Ebud(it,2));
end

%% 7. Checks
fprintf('\n--- checks ---\n');
fprintf('alive: %d/%d\n', nnz(P.alive), N);
fprintf('S particles (must be 0): %d\n', nnz(~P.p));
fprintf('particles above the free surface (must be 0): %d\n', nnz(P.x(:,3) < -1e-9));
fprintf('energy budget closes: %.10f\n', sum(Ebud(end,:)));
fprintf('final split: water %.3f | composite %.3f\n', Ebud(end,:));
assert(nnz(~P.p) == 0 && abs(sum(Ebud(end,:)) - 1) < 1e-12, 'Acoustic energy budget broken.');

%% 8. Energy budget vs time
figure('Name','Energy budget','Color','w','Position',[80 80 780 480]);
plot(1e6*tVec, Ebud(:,1), '-', 'Color',[0 0.6 0.85], 'LineWidth',1.6); hold on
plot(1e6*tVec, Ebud(:,2), 'r-', 'LineWidth',1.6);
plot(1e6*tVec, sum(Ebud,2), 'k--', 'LineWidth',1.1);
xline(1e6*(H-zsrc)/water.vp, 'k:', 'first arrival at interface', 'LineWidth',1.2);
xlabel('t (\mus)'); ylabel('energy fraction'); grid on; box on
legend('water','composite','total','Location','best');
title('Where the source energy goes');

%% 9. Depth profile of the energy
figure('Name','Depth profiles','Color','w','Position',[80 80 600 380]);
snap = unique(max(1, round([0.25 0.5 0.75 1]*nOut)));
lbl = arrayfun(@(k) sprintf('%.0f \\mus', 1e6*tVec(k)), snap, 'uni', 0);
plot(1e3*zc, Ez(snap,:).', 'LineWidth',1.2);
xline(1e3*H, 'k--', 'water / composite', 'LineWidth',1.2);
xlabel('depth (mm)'); ylabel('energy fraction per bin'); grid on
legend(lbl,'Location','best');

%% 10. Surf: energy vs depth and time (white line = water / composite interface)
figure('Name','Energy vs depth and time','Color','w','Position',[80 80 700 500]);
surf(1e3*zc, 1e6*tVec, Ez, 'EdgeColor','none');
view(2); axis tight
xlabel('depth (mm)'); ylabel('t (\mus)');
colormap(gca,turbo); colorbar
hold on
zTop = max(Ez,[],'all') + eps;
plot3(1e3*H*[1 1], 1e6*[tVec(1) tVec(end)], [zTop zTop], 'w-', 'LineWidth',2);
hold off
title('white line = water / composite interface');

%% 11. Receiver array: backscattering from the heterogeneous medium
% 128 sensors on the surface, 64 either side of the source. The direct
% arrival and the specular bounce off the interface come first; everything
% after is energy the composite scattered back up.
tDirect = zsrc/water.vp;                        % source to surface
tSpec   = (2*H - zsrc)/water.vp;                % surface after one interface bounce

figure('Name','Backscatter B-scan','Color','w','Position',[80 80 1220 520]);

subplot(1,2,1);
Eplot = Esens;  Eplot(Eplot<=0) = NaN;          % log scale: blanks the empty cells
imagesc(1e3*xs, 1e6*tVec, log10(Eplot));
set(gca,'YDir','normal'); axis tight
xlabel('sensor position x (mm)'); ylabel('t (\mus)');
title('log_{10} energy per sensor');
colormap(gca,turbo); cb = colorbar; cb.Label.String = 'log_{10}(E/E_0)';
hold on
yline(1e6*tSpec, 'w--', 'specular bounce off the interface', 'LineWidth',1.4);
hold off

subplot(1,2,2);
semilogy(1e6*tVec, sum(Esens,2), 'k-', 'LineWidth',1.5); hold on
semilogy(1e6*tVec, sum(Esens(:,abs(xs)<=0.02),2), 'r-', 'LineWidth',1.2);
semilogy(1e6*tVec, sum(Esens(:,abs(xs)> 0.04),2), '-', 'Color',[0 0.6 0.85], 'LineWidth',1.2);
xline(1e6*tSpec, 'k--', 'LineWidth',1.2);
xlabel('t (\mus)'); ylabel('energy on the array'); grid on
legend('all 128 sensors','|x| <= 20 mm (near offset)','|x| > 40 mm (far offset)', ...
       'Location','best');
title('backscattered energy vs time');

fprintf('\n--- receiver array ---\n');
fprintf('128 sensors, pitch %.1f mm, span %.0f to %.0f mm, cells 0 <= z <= %.0f mm, |y| < %.0f mm\n', ...
    1e3*dxs, 1e3*xs(1), 1e3*xs(end), 1e3*zsens, 1e3*ysl);
fprintf('direct arrival at %.2f us, specular interface bounce at %.2f us\n', ...
    1e6*tDirect, 1e6*tSpec);
lateWin = tVec > 2*tSpec;
fprintf('energy on the array after 2x the specular time: %.4e of the source\n', ...
    mean(sum(Esens(lateWin,:),2)));
fprintf('  (that late coda is the backscatter the sphere medium produced)\n');

%% 12. Animation of the x-z slice
makeMovie = true;                          % animated GIF in tempdirGif/
gifFile   = gifPath('WaterOverAcousticMonodisperseMedia');
figure('Name','Energy, x-z slice','Color','w','Position',[80 80 600 520]);
cl = [1e-8 1e-3];
for it = 1:nOut
    imagesc(1e3*xg, 1e3*zg, squeeze(frames(it,:,:)).');
    set(gca,'YDir','reverse'); axis equal tight; clim(cl);
    colormap(gca,turbo); colorbar
    set(gca,"ColorScale",'log')
    hold on
    yline(0,     'w-',  'LineWidth',1.5);
    yline(1e3*H, 'w--', 'LineWidth',1.5);
    hold off
    xlabel('x (mm)'); ylabel('depth (mm)');
    title(sprintf('t = %.1f \\mus   (frame %d/%d)   solid = free surface, dashed = water/composite', ...
        1e6*tVec(it), it, nOut));
    drawnow
    if makeMovie, appendGifFrame(gifFile, gcf, it == 1); end
end

%%
% save("WaterLayerOverAmonodisperse.mat")
% load("WaterLayerOverAmonodisperse.mat")

% -------------------------------------------------------------------------
function o = waterObserver(P, zEdges, sEdges, ysl, zsens, xEdges, zgEdges, slab)
% Energy by region, depth profile, surface receiver array and the
% x-z slice histograms (counts; radiativeTransfer divides by the number of
% particles).
nz = numel(zEdges)-1;  ns = numel(sEdges)-1;
inW = P.matIdx==1 & P.alive;
inC = P.matIdx==2 & P.alive;
bud = [nnz(inW), nnz(inC)];
ib  = discretize(P.x(:,3), zEdges);
ok  = P.alive & ~isnan(ib);
ez  = accumarray(ib(ok), 1, [nz 1]).';
inCell = P.alive & abs(P.x(:,2)) < ysl & P.x(:,3) >= 0 & P.x(:,3) <= zsens;
is  = discretize(P.x(:,1), sEdges);
hit = inCell & ~isnan(is);
es  = accumarray(is(hit), 1, [ns 1]).';
sl  = abs(P.x(:,2)) < slab & P.alive;
h   = histcounts2(P.x(sl,1), P.x(sl,3), xEdges, zgEdges);
o = [bud, ez, es, h(:).'];
end
