function allPass = pointSourceCase(name, caseTag, kind, media, depthFactors, strand, opts)
%POINTSOURCECASE  Vertical point force near a planar interface (Lamb emission K1): channel
%   energies vs source depth, Monte Carlo (radiativeTransfer, Lamb engine) against the exact
%   channel powers (lamb.rte.channelQ).
%   allPass = pointSourceCase(name, caseTag, kind, media, depthFactors, strand, opts)
%   kind          'free' | 'solid-fluid' | 'solid-solid' (see interfaceOf for media)
%   depthFactors  source depths in shear wavelengths of medium 1
%   strand        false: the interface wave is emitted and transported (Lamb interface);
%                 true: it is removed at emission (Zoeppritz-only transport) and its energy
%                 is checked separately, so the body channels show the deficit
%   opts          .N (2e5), .f0 (500 Hz), figure/GIF options
opts = applyDefaults(opts, struct('N', 2e5, 'f0', 500, 'ShowSurfDepthTime', false, ...
    'ShowSurfSpaceSnapshot', false, 'SaveFigs', true, 'FigResolution', 150, 'SaveGif', true, ...
    'GifResolution', 72, 'GifFrames', 40, 'GifBins', [80 80], 'GifN', 6e5, 'OutDir', ''));
fprintf('\n=== %s ===\n', name);
N = opts.N;  tol = 5/sqrt(N);  omega = 2*pi*opts.f0;
[I, names, iwName] = interfaceOf(kind, media);
M = LambModel(I, omega);
geometry = struct('dimension', 3);
depths = depthFactors*media.vs1/opts.f0;
lambdaIW = M.iw(1).c*2*pi/omega;          % interface-wave wavelength: the depth scale of its share
tEnd = 10/M.iw(1).c;
nz = numel(depths);
th = zeros(numel(names) + 1, nz);  mc = th;
iwLabel = iwName;  if strand, iwLabel = ['stranded ' iwName]; end
histFig = figure('Name', sprintf('%s: energy histories', name), 'Color', 'w', 'Position', [100 60 1250 820]);
tl = tiledlayout(histFig, ceil(nz/2), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
title(tl, sprintf('vertical force, Lamb source %s -- energy vs time', caseTag));
allPass = true;
for k = 1:nz
    zs = depths(k);
    fprintf('    z_s = %.3f m (%.3f lambda_S, %.3f lambda_IW)\n', zs, depthFactors(k), zs/lambdaIW);
    src = lamb.PointSource('force', [0;0;1], zs);
    [~, W] = lamb.rte.channelQ(M.T, M.kb1*zs, omega, lamb.rte.sourceVector(src));
    th(:, k) = [cellfun(@(n) W.body.(n), names), sum(W.iw)].'/W.total;

    P = initializeParticlesLamb(M, src, N);  Etot = sum(P.E);
    stranded = 0;
    if strand, [P, Es] = stripInterfaceModes(P, M);  stranded = (sum(Es.iw) + sum(Es.leaky))/Etot; end
    out = energyTimeSeries(M, geometry, P, tEnd, 40, [], Etot);      % normalised by the emitted total
    e = cellfun(@(n) out.E.(n)(end), names);
    iw = sum(out.iw(:, end)) + sum(out.leaky(:, end)) + stranded;
    mc(:, k) = [e(:); iw];
    for j = 1:numel(names)
        allPass = checkChannel(sprintf('%s %s', caseTag, names{j}), th(j, k), e(j), tol) && allPass;
    end
    allPass = checkChannel(sprintf('%s %s', caseTag, iwLabel), th(end, k), iw, tol) && allPass;
    allPass = checkChannel(sprintf('%s Sigma body', caseTag), sum(th(1:end-1, k)), sum(e), tol) && allPass;
    allPass = checkChannel(sprintf('%s Sigma total', caseTag), 1, sum(e) + iw, tol) && allPass;

    if strand, out.iw = repmat(stranded, 1, numel(out.t)); end   % constant: never transported
    theory = cell2struct(num2cell(th(1:end-1, k)), names(:), 1);
    theory.iw = th(end, k);  theory.bodySum = sum(th(1:end-1, k));
    outT = out;  outT.t = out.t/tEnd;
    plotEnergyHistoryLamb(nexttile(tl), outT, theory, sprintf('z_s = %.2f m', zs));

    mid = ceil(nz/2);
    if k == mid && opts.SaveGif
        Pg = initializeParticlesLamb(M, src, opts.GifN);  EtotG = sum(Pg.E);
        if strand, Pg = stripInterfaceModes(Pg, M); end
        [frames, tF, xE, zE] = spaceFrames(M, geometry, Pg, tEnd, opts.GifFrames, opts.GifBins, EtotG);
        gif = fullfile(opts.OutDir, sprintf('%s_zs%.2fm', name, zs));
        ttl = sprintf('%s: z_s = %.2f m, x-z energy density', name, zs);
        writeSpaceGif([gif '.gif'], frames, tF, xE, zE, lambdaIW, ttl, opts.GifResolution);
        writeSpaceGif([gif '_2x2.gif'], frames, tF, xE, zE, lambdaIW, ttl, opts.GifResolution, [], struct('panels', 4));
    end
    if k == mid && opts.ShowSurfDepthTime
        zE = linspace(-5, 30, 36);
        outD = energyTimeSeries(M, geometry, P, tEnd, 40, zE, Etot);
        plotDensitySurfDepthTime(sprintf('%s: z_s = %.2f m, depth-time density', esc(name), zs), outD, zE, lambdaIW);
    end
    if k == mid && opts.ShowSurfSpaceSnapshot
        zE = linspace(-5, 30, 36);  xE = linspace(-20, 20, 21);
        plotDensitySurfSpaceSnapshot(sprintf('%s: z_s = %.2f m, space snapshot (settled)', esc(name), zs), ...
            energyDensity(out.P, M, zE, xE, Etot), xE, zE, lambdaIW);
    end
end
labels = [names, {iwLabel, '\Sigma body', '\Sigma total'}];
thv = [num2cell(th, 2).', {sum(th(1:end-1, :), 1), ones(1, nz)}];
mcv = [num2cell(mc, 2).', {sum(mc(1:end-1, :), 1), sum(mc, 1)}];
x = depths/lambdaIW;
plotChannelsVsDepth(sprintf('%s: vertical force', esc(name)), x, thv, labels, repmat({x}, 1, numel(labels)), mcv, 'z_s / \lambda_{IW}');
if allPass, fprintf('%s: ALL PASS\n', name); else, fprintf('%s: SOME FAILED\n', name); end
saveCaseFigures(opts, name);
end

function s = esc(s)
s = strrep(s, '_', '\_');
end
