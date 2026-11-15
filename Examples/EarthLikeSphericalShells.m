%% Earth-like concentric spherical shells: inner core (solid) / outer core
%  (fluid) / mantle (solid), solved by radiativeTransfer with spherical
%  (dir==5) multi-material interfaces.
%
%  Not a PREM-style continuously-varying velocity model -- three
%  piecewise-homogeneous shells, each with its own MaterialClass, welded
%  at r=0.10 (inner/outer core, solid-fluid) and r=0.25 (outer core/mantle,
%  fluid-solid). Outer boundary r=0.40 is a reflective (free) surface.
%  Every shell scatters isotropically (user-defined DSCS, mean free path
%  0.04 in every channel). The shells are spheres (geometry.bnd dir = 5);
%  geometry.frame only sets the observation coordinates, here spherical so
%  that observation.x bins the radius.
%
%  See also RADIATIVETRANSFER, MATERIALINTERFACESOLIDFLUID,
%  MATERIALINTERFACETWOSOLID.
ccc
legendToggle                               % click a legend entry to hide/show it

rng(42);
matInner  = makeInterfaceMaterial(5000,3000,3200, 0.04);   % r < 0.10          (inner core, solid)
matOuter  = makeInterfaceMaterial(3200,0,   3000, 0.04);   % 0.10 < r < 0.25   (outer core, fluid)
matMantle = makeInterfaceMaterial(4200,2400,2600, 0.04);   % 0.25 < r < 0.40   (mantle, solid)
matArray = {matInner, matOuter, matMantle};

geometry.dimension = 3; 
geometry.frame = 'spherical';                % observation in (r, azimuth, elevation)
geometry.bnd(1) = struct('dir',5,'val',0.40,'type','reflective','mat',[]); % outer free surface
geometry.bnd(2) = struct('dir',5,'val',0.10,'type','','mat',[1 2]);        % inner core / outer core
geometry.bnd(3) = struct('dir',5,'val',0.25,'type','','mat',[2 3]);        % outer core / mantle

N = 1e6;
source = struct('type','point','numberParticles',N,'lambda',1e-4, ...
    'polarization','P');                % isotropic P point source at the centre

T = 0.025;

% Output times: the radial P and S energy is binned by radiativeTransfer
% (observation.x = radius edges), the x-z slice by an observer; the final
% state comes back in obs.particles.
nOut      = 120;                  % output times (animation frames)
nr        = 120;                  % radial bins for the energy history
ngrid     = 140;                  % x-z bins for the slice animation
slab      = 0.02*0.40;            % half-thickness in y of the animated slice

tVec   = linspace(0, T, nOut);
rEdges = linspace(0, 0.40, nr+1);   
rc = 0.5*(rEdges(1:end-1)+rEdges(2:end));
gEdges = linspace(-0.40, 0.40, ngrid+1); 
gc = 0.5*(gEdges(1:end-1)+gEdges(2:end));

tic
observation = struct('time', tVec, 'x', rEdges, ...
    'observer', @(Q,t) sliceObserver(Q, gEdges, slab));
obs = radiativeTransfer(geometry, source, matArray, observation, struct('keepParticles', true));
toc
Ecell = obs.energyDensity.*obs.cellMeasure;          % energy per radial shell
EP = squeeze(Ecell(:,1,:,1)).';                      % time x radius
ES = squeeze(Ecell(:,1,:,2)).';
frames = reshape(obs.observed, nOut, ngrid, ngrid, 2);
P  = obs.particles;

r = vecnorm(P.x,2,2);

fprintf('\n--- validation ---\n');
fprintf('alive: %d/%d\n', nnz(P.alive), N);
fprintf('matIdx in {1,2,3} only: %d\n', all(ismember(P.matIdx,[1 2 3])));
fprintf('fraction per shell: inner=%.4f  outer(fluid)=%.4f  mantle=%.4f\n', ...
    mean(P.matIdx==1),mean(P.matIdx==2),mean(P.matIdx==3));
fprintf('any NaN in x: %d, in dir: %d\n', any(isnan(P.x(:))), any(isnan(P.dir(:))));
fprintf('max |norm(dir)-1|: %.2e\n', max(abs(vecnorm(P.dir,2,2)-1)));
fprintf('r range: [%.4f, %.4f]  (domain [0,0.40])\n', min(r), max(r));
nBad = nnz(P.matIdx==1 & r>0.10) + nnz(P.matIdx==2 & r<0.10) + ...
       nnz(P.matIdx==2 & r>0.25) + nnz(P.matIdx==3 & r<0.25);
fprintf('cross-contamination count (should be 0): %d\n', nBad);
fprintf('outer-core (fluid) particles with S polarization (should be 0): %d\n', ...
    nnz(P.matIdx==2 & ~P.p));

figure;
edges = 0:0.005:0.40;
histogram(r,edges,'FaceColor',[0.3 0.5 0.8]);
hold on
xline(0.10,'r--','LineWidth',1.5);
xline(0.25,'r--','LineWidth',1.5);
xline(0.40,'k-','LineWidth',1.5);
xlabel('r'); ylabel('particle count');
title(sprintf('Earth-like spherical shells, radial distribution at t=%.3g', T));
legend('particles','inner/outer core','outer core/mantle','free surface','Location','best');
box on

%% P and S energy vs radius and time
% The whole history in one static figure. The fluid outer core is the point
% of interest: the S panel has to stay dark between r = 0.10 and r = 0.25,
% because that shell is fluid (vs == 0) and carries no shear wave, while the
% P panel shows energy crossing it freely.
figure('Name','P/S energy vs radius and time','Color','w','Position',[80 80 1200 470]);
modeName = {'P energy','S energy'};
modeData = {EP, ES};
for k = 1:2
    subplot(1,2,k);
    surf(rc, tVec, modeData{k}, 'EdgeColor','none');
    view(2); axis tight
    xlabel('r'); ylabel('t'); title(modeName{k});
    colormap(gca, turbo); colorbar
    hold on
    zTop = max(modeData{k}(:)) + eps;
    plot3([0.10 0.10],[tVec(1) tVec(end)],[zTop zTop],'w--','LineWidth',1.2);
    plot3([0.25 0.25],[tVec(1) tVec(end)],[zTop zTop],'w--','LineWidth',1.2);
    plot3([0.40 0.40],[tVec(1) tVec(end)],[zTop zTop],'w-','LineWidth',1.2);
    hold off
end
sgtitle('dashed = shell interfaces, solid = free surface');

fprintf('\nS energy inside the fluid shell (0.10 < r < 0.25): max = %.3e\n', ...
    max(max(ES(:, rc>0.10 & rc<0.25))));
fprintf('P energy inside the same shell:                    max = %.3e\n', ...
    max(max(EP(:, rc>0.10 & rc<0.25))));

%% Animation of the x-z slice
% Replayed on screen with drawnow. The frames are kept in `frames`, so the
% loop can be re-run at any speed, or a single instant inspected, without
% propagating again.
makeMovie = true;                          % animated GIF in tempdirGif/
gifFile   = gifPath('EarthLikeSphericalShells');
figAnim = figure('Name','P/S energy, x-z slice','Color','w','Position',[80 80 1100 520]);
cl = [0 max(frames(:))];
if cl(2) <= 0, cl(2) = 1; end
th = linspace(0,2*pi,200);
cl = [0 1e-3]
for it = 1:nOut
    for k = 1:2
        subplot(1,2,k);
        imagesc(gc, gc, squeeze(frames(it,:,:,k)).');
        set(gca,'YDir','normal'); axis equal tight; clim(cl);
        colormap(gca, turbo); colorbar
        xlabel('x'); ylabel('z'); title(modeName{k});
        hold on
        plot(0.10*cos(th),0.10*sin(th),'w--','LineWidth',1.0);
        plot(0.25*cos(th),0.25*sin(th),'w--','LineWidth',1.0);
        plot(0.40*cos(th),0.40*sin(th),'w-','LineWidth',1.2);
        hold off
    end
    sgtitle(sprintf('t = %.4g   (frame %d/%d)', tVec(it), it, nOut));
    drawnow
    if makeMovie, appendGifFrame(gifFile, figAnim, it == 1); end
end


% -------------------------------------------------------------------------
function o = sliceObserver(P, gEdges, slab)
% x-z slice histograms of P and S (counts; radiativeTransfer divides the
% total by the number of particles).
isP = P.p & P.alive;
isS = ~P.p & P.alive;
inSlab = abs(P.x(:,2)) < slab;
hP = histcounts2(P.x(isP&inSlab,1), P.x(isP&inSlab,3), gEdges, gEdges);
hS = histcounts2(P.x(isS&inSlab,1), P.x(isS&inSlab,3), gEdges, gEdges);
o = [hP(:).', hS(:).'];
end
