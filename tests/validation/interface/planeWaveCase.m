function allPass = planeWaveCase(name, caseTag, kind, media, engine, thetas, opts)
%PLANEWAVECASE  Plane wave on a planar interface: channel energies vs incidence angle, Monte
%   Carlo (radiativeTransfer) against the plane-wave energy coefficients.
%   allPass = planeWaveCase(name, caseTag, kind, media, engine, thetas, opts)
%   kind    'free' | 'solid-fluid' | 'solid-solid' (see interfaceOf for media)
%   engine  'zoeppritz' (MaterialClass, propagateParticleMultiMaterial) or 'lamb' (LambModel)
%   thetas  struct with the angles per incident mode, e.g. struct('P', [15 30], 'SV', [10 20])
%   opts    .N (2e5), .f0 (500 Hz), figure/GIF options (see testInterfacePlaneWave*)
%   Channels: P1 SV1 SH1 in medium 1, P2 SV2 SH2 or Pf in medium 2, plus the interface wave
%   (Lamb engine), whose share must be zero for a plane body wave on a flat interface.
opts = applyDefaults(opts, struct('N', 2e5, 'f0', 500, 'ShowSurfDepthTime', false, ...
    'ShowSurfSpaceSnapshot', false, 'SaveFigs', true, 'FigResolution', 150, 'SaveGif', true, ...
    'GifResolution', 72, 'GifFrames', 40, 'GifBins', [80 80], 'GifN', 6e5, 'OutDir', ''));
fprintf('\n=== %s ===\n', name);
N = opts.N;  tol = 5/sqrt(N);  omega = 2*pi*opts.f0;
[I, names, iwName] = interfaceOf(kind, media);
if strcmp(engine, 'lamb')
    model = LambModel(I, omega);
else
    model = {makeInterfaceMaterial(media.vp1, media.vs1, media.rho1)};
    if ~strcmp(kind, 'free')
        vs2 = 0;  if isfield(media, 'vs2'), vs2 = media.vs2; end
        model{2} = makeInterfaceMaterial(media.vp2, vs2, media.rho2);
    end
end
allPass = true;
for modeIn = fieldnames(thetas).'
    allPass = sweep(modeIn{1}, thetas.(modeIn{1})) && allPass;
end
if allPass, fprintf('%s: ALL PASS\n', name); else, fprintf('%s: SOME FAILED\n', name); end
saveCaseFigures(opts, name);

    function ok = sweep(modeIn, th)
        fprintf('\n  == %s incidence ==\n', modeIn);
        ok = true;
        c = [media.vp1 media.vs1];  cInc = c(1 + ~strcmp(modeIn, 'P'));
        grid = linspace(0, 90, 361);
        rt = lamb.energy.rtCoefficients(I, [modeIn '1'], sind(grid)/cInc, 1);
        theo = @(n) field0(rt, n);
        mc = zeros(numel(names) + 1, numel(th));
        histFig = figure('Name', sprintf('%s: %s incidence, energy histories', name, modeIn), ...
            'Color', 'w', 'Position', [100 60 1250 820]);
        tl = tiledlayout(histFig, ceil(numel(th)/2), 2, 'TileSpacing', 'compact', 'Padding', 'compact');
        title(tl, sprintf('%s incidence, plane wave, %s engine %s -- energy vs time', modeIn, engine, caseTag));
        mid = ceil(numel(th)/2);
        for k = 1:numel(th)
            fprintf('    theta = %g deg\n', th(k));
            [P, geometry, tEnd] = planeWaveParticles(model, modeIn, th(k), N);
            out = energyTimeSeries(model, geometry, P, tEnd, 60);
            thv = cellfun(@(n) interp1(grid, theo(n), th(k)), names);
            e = cellfun(@(n) out.E.(n)(end), names);
            iw = sum(out.iw(:, end)) + sum(out.leaky(:, end));
            for j = 1:numel(names)
                ok = checkChannel(sprintf('%s %-3s %s', caseTag, modeIn, names{j}), thv(j), e(j), tol) && ok;
            end
            if strcmp(engine, 'lamb')
                ok = checkChannel(sprintf('%s %-3s %s', caseTag, modeIn, iwName), 0, iw, tol) && ok;
            end
            ok = checkChannel(sprintf('%s %-3s Sigma body', caseTag, modeIn), sum(thv), sum(e), tol) && ok;
            ok = checkChannel(sprintf('%s %-3s Sigma total', caseTag, modeIn), 1, sum(e) + iw, tol) && ok;
            mc(:, k) = [e(:); iw];

            theory = cell2struct(num2cell(thv(:)), names(:), 1);
            theory.iw = zeros(size(out.iw, 1), 1);  theory.bodySum = sum(thv);
            outT = out;  outT.t = out.t/tEnd;
            plotEnergyHistoryLamb(nexttile(tl), outT, theory, sprintf('%s, \\theta = %g^\\circ', modeIn, th(k)));

            if k == mid && opts.SaveGif
                [Pg, gg, tg] = planeWaveParticles(model, modeIn, th(k), opts.GifN);
                [frames, tF, xE, zE] = spaceFrames(model, gg, Pg, tg, opts.GifFrames, opts.GifBins);
                gif = fullfile(opts.OutDir, sprintf('%s_%s_%gdeg', name, modeIn, th(k)));
                ttl = sprintf('%s: %s %g deg, x-z energy density', name, modeIn, th(k));
                writeSpaceGif([gif '.gif'], frames, tF, xE, zE, 1, ttl, opts.GifResolution);
                writeSpaceGif([gif '_2x2.gif'], frames, tF, xE, zE, 1, ttl, opts.GifResolution, [], struct('panels', 4));
            end
            if k == mid && opts.ShowSurfDepthTime
                zE = linspace(-40, 160, 51);
                outD = energyTimeSeries(model, geometry, P, tEnd, 40, zE);
                plotDensitySurfDepthTime(sprintf('%s: %s %g^\\circ, depth-time density', esc(name), modeIn, th(k)), outD, zE);
            end
            if k == mid && opts.ShowSurfSpaceSnapshot
                zE = linspace(-40, 160, 51);  xE = linspace(-30, 30, 31);
                plotDensitySurfSpaceSnapshot(sprintf('%s: %s %g^\\circ, space snapshot (settled)', esc(name), modeIn, th(k)), ...
                    energyDensity(out.P, model, zE, xE, out.Etot), xE, zE);
            end
        end
        curves = cellfun(@(n) theo(n), names, 'UniformOutput', false);
        body = sum(cat(2, curves{:}), 2);
        labels = [names, {'\Sigma body', '\Sigma total'}];
        mcv = [num2cell(mc(1:end-1, :), 2).', {sum(mc(1:end-1, :), 1)}, {sum(mc, 1)}];
        if strcmp(engine, 'lamb')
            curves{end+1} = zeros(size(grid(:)));  labels = [names, {iwName, '\Sigma body', '\Sigma total'}];
            mcv = [num2cell(mc, 2).', {sum(mc(1:end-1, :), 1)}, {sum(mc, 1)}];
        end
        plotChannels(sprintf('%s: %s incidence', esc(name), modeIn), grid, [curves, {body, body}], labels, ...
            repmat({th}, 1, numel(labels)), mcv);
    end
end

function v = field0(rt, n)
if isfield(rt, n), v = rt.(n)(:); else, v = zeros(size(rt.p(:))); end
end

function s = esc(s)
s = strrep(s, '_', '\_');
end
