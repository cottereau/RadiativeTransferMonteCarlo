function sem_lamb_plots(matFile, opts)
%SEM_LAMB_PLOTS  Redraw the GIF and the surface record section of one sem_lamb_ricker_2d run
%   from its saved .mat, without rerunning the simulation.
%
%   sem_lamb_plots('/Volumes/Data/RTELamb/SEM/SEM_Lamb_1lambda.mat')
%   sem_lamb_plots(matFile, opts)
%
%   Writes next to the .mat (or in opts.OutDir):
%     <tag>.gif           |u| on the x-z plane, one frame per snapshot, surface (white line)
%                         and source (star) marked
%     <tag>_section.png   surface u_z(x, t), with the P, S and Rayleigh moveouts on top
%
%   opts: GifResolution (as saved with the run, 72 by default), OutDir (folder of the .mat),
%         GifClip (0.999: quantile of |u| that saturates the colour scale), SectionClip (0.995),
%         PngResolution (150), FrameDelay (0.08 s).
%
%   See also SEM_LAMB_RICKER_2D.
if nargin < 2, opts = struct; end
S = load(matFile);
[folder, tag] = fileparts(matFile);
def = struct('GifResolution', 72, 'OutDir', folder, 'GifClip', 0.999, 'SectionClip', 0.995, ...
    'PngResolution', 150, 'FrameDelay', 0.08);
if isfield(S, 'opts') && isfield(S.opts, 'GifResolution'), def.GifResolution = S.opts.GifResolution; end
for f = fieldnames(def).'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = def.(f{1}); end
end
if ~isfolder(opts.OutDir), mkdir(opts.OutDir); end

writeDisplacementGif(fullfile(opts.OutDir, [tag '.gif']), S.x, S.z, S.t, hypot(S.Ux, S.Uz), S.zs, ...
    sprintf('%s: |u|, vertical force, z_s = %.1f m', tag, S.zs), opts);
if ~isfield(S, 'ifName'), S.ifName = 'Rayleigh'; end
plotRecordSection(fullfile(opts.OutDir, [tag '_section.png']), S.x, S.t, S.surfUz, S.zs, ...
    S.vp, S.vs, S.cR, S.t0, tag, opts, S.ifName);
end

% ===========================================================================================
function writeDisplacementGif(file, x, z, t, A, zs, figTitle, opts)
res = opts.GifResolution;
cmax = quantileOf(A, opts.GifClip);
if ~(cmax > 0), cmax = 1; end
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 900 520]);
cleanup = onCleanup(@() close(fig));
ax = axes(fig);
for k = 1:numel(t)
    imagesc(ax, x, z, A(:,:,k));  axis(ax, 'image');  caxis(ax, [0 cmax]);  colorbar(ax);
    hold(ax, 'on');
    plot(ax, x([1 end]), [0 0], 'w-', 'LineWidth', 2);
    plot(ax, 0, zs, 'wp', 'MarkerSize', 10, 'MarkerFaceColor', 'w');
    hold(ax, 'off');
    xlabel(ax, 'x (m)');  ylabel(ax, 'depth z (m)');
    title(ax, sprintf('%s\nt = %.4g s', figTitle, t(k)), 'Interpreter', 'none');
    img = print(fig, '-RGBImage', sprintf('-r%d', res));
    [ind, map] = rgb2ind(img, 256, 'nodither');
    if k == 1
        imwrite(ind, map, file, 'gif', 'LoopCount', inf, 'DelayTime', opts.FrameDelay);
    else
        imwrite(ind, map, file, 'gif', 'WriteMode', 'append', 'DelayTime', opts.FrameDelay);
    end
end
fprintf('    gif written: %s\n', file);
end

function plotRecordSection(file, x, t, uz, zs, vp, vs, cR, t0, tag, opts, ifName)
fig = figure('Color', 'w', 'Visible', 'off', 'Position', [100 100 900 650]);
cleanup = onCleanup(@() close(fig));
ax = axes(fig);
c = quantileOf(abs(uz), opts.SectionClip);
imagesc(ax, x, t*1e3, uz.');  caxis(ax, [-c c]);  colormap(ax, redblue());  colorbar(ax);
hold(ax, 'on');
xs = linspace(min(x), max(x), 400);
r = hypot(xs, zs);
plot(ax, xs, (t0 + r/vp)*1e3, 'k--', 'LineWidth', 1.2);
plot(ax, xs, (t0 + r/vs)*1e3, 'k-.', 'LineWidth', 1.2);
plot(ax, xs, (t0 + abs(xs)/cR)*1e3, 'k:', 'LineWidth', 1.8);
hold(ax, 'off');
legend(ax, {'P', 'S', sprintf('%s (x/c)', ifName)}, 'Location', 'southeast');
xlabel(ax, 'x (m)');  ylabel(ax, 't (ms)');  set(ax, 'YDir', 'reverse');
title(ax, sprintf('%s: u_z(x, t) at z = 0, z_s = %.1f m', tag, zs), 'Interpreter', 'none');
print(fig, '-dpng', sprintf('-r%d', opts.PngResolution), file);
fprintf('    record section: %s\n', file);
end

function q = quantileOf(A, p)
% p-quantile without the Statistics Toolbox
v = sort(double(A(:)));
q = v(max(1, ceil(p*numel(v))));
end

function m = redblue()
n = 128;  r = [linspace(0, 1, n) ones(1, n)].';  b = flipud(r);  g = [linspace(0, 1, n) linspace(1, 0, n)].';
m = [r g b];
end
