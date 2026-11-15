function plotMeridianSlices(rEdges, elEdges, t, E, opts)
% plotMeridianSlices  Energy density of radial observations drawn on a plane.
%
%   plotMeridianSlices(rEdges, elEdges, t, E, Name=Value)
%
%   E is nr x nel x nt x np x ns: energy density per radius bin, angle bin
%   (3-D: elevation from the horizontal plane; use one bin [-pi/2 pi/2] for
%   radius-only observations), output time, panel (e.g. P/S) and source.
%   The field of each source is assumed symmetric about the vertical axis:
%   pixel (x,z) of source s shows the bin containing r = |(x,z) - pos(s,:)|
%   and angle = atan2(z - pos(s,2), |x - pos(s,1)|). Incoherent sources
%   in a statistically homogeneous unbounded medium add, so the panels show
%   the sum over sources, each translated to its own position.
%   Colors are log10(E), each panel spanning 'decades' below its 99.9th
%   percentile.
%
%   Name-value options:
%     titles         1 x np cell of panel titles
%     positions      ns x 2 source positions [x z] (default: all at 0)
%     snapshotTimes  times of the static snapshot figure (default: 4 times)
%     gifFile        animated GIF of all output times ('' = no movie)
%     decades        color range in decades (default 4)
%     npix           pixels along z (default 301)
%     lengthScale    divide coordinates by this (default 1e3)
%     lengthUnit     axis unit label (default 'km')
%     axisLabels     {'x','z'} (default); {'x','y'} for 2-D examples

arguments
    rEdges (1,:) double
    elEdges (1,:) double
    t (:,1) double
    E double
    opts.titles cell = {}
    opts.positions double = []
    opts.snapshotTimes double = []
    opts.gifFile char = ''
    opts.decades (1,1) double = 4
    opts.npix (1,1) double = 301
    opts.lengthScale (1,1) double = 1e3
    opts.lengthUnit char = 'km'
    opts.axisLabels cell = {'x', 'z'}
end

np = size(E, 4); ns = size(E, 5);
if isempty(opts.titles), opts.titles = compose('Panel %d', 1:np); end
if isempty(opts.positions), opts.positions = zeros(ns, 2); end
if isempty(opts.snapshotTimes), opts.snapshotTimes = t(round(linspace(numel(t)/5, numel(t), 4))); end

% pixel grid covering every source's observed disk
R  = rEdges(end);
xl = [min(opts.positions(:,1)) max(opts.positions(:,1))] + [-R R];
zl = [min(opts.positions(:,2)) max(opts.positions(:,2))] + [-R R];
dz = diff(zl)/(opts.npix - 1);
x  = xl(1):dz:xl(2);  z = zl(1):dz:zl(2);
[X, Z] = meshgrid(x, z);

% per source: pixels inside its observed disk and their (r, angle) cell
inside = cell(1, ns); cellIndex = cell(1, ns); covered = false(size(X));
for s = 1:ns
    dX = X - opts.positions(s,1); dZ = Z - opts.positions(s,2);
    ir = discretize(hypot(dX, dZ), rEdges);
    ie = discretize(atan2(dZ, abs(dX)), elEdges);
    inside{s} = ~isnan(ir) & ~isnan(ie);
    cellIndex{s} = sub2ind([size(E,1) size(E,2)], ir(inside{s}), ie(inside{s}));
    covered = covered | inside{s};
end

cTop = zeros(1, np);
for p = 1:np
    Ep = sum(E(:,:,:,p,:), 5);
    cTop(p) = log10(prctile(Ep(Ep > 0), 99.9));
end
frame = @(it, p) slice(E, it, p, inside, cellIndex, covered);
lab = @(c) [c ' [' opts.lengthUnit ']'];
cbLabel = 'log_{10} energy density';
xs = x/opts.lengthScale; zs = z/opts.lengthScale;

% static snapshots: panels in rows, times in columns
ns_t = numel(opts.snapshotTimes);
aspect = diff(xl)/diff(zl);
figure('Position', [100 100 (230*aspect+40)*ns_t+120 250*np]);
tl = tiledlayout(np, ns_t, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:np
    for k = 1:ns_t
        [~, it] = min(abs(t - opts.snapshotTimes(k)));
        ax = nexttile(tl);
        drawSlice(ax, xs, zs, frame(it, p), cTop(p) + [-opts.decades 0], lab, opts.axisLabels);
        title(ax, sprintf('%s, t = %.1f s', opts.titles{p}, t(it)));
        if k == ns_t, ylabel(colorbar(ax), cbLabel); end
    end
end

if isempty(opts.gifFile), return; end

% movie: all panels side by side, one frame per output time
fig = figure('Position', [100 100 (380*aspect+80)*np 400], 'Color', 'w');
tl = tiledlayout(fig, 1, np, 'TileSpacing', 'compact', 'Padding', 'compact');
for p = 1:np
    ax(p) = nexttile(tl);
    h(p) = drawSlice(ax(p), xs, zs, frame(1, p), cTop(p) + [-opts.decades 0], lab, opts.axisLabels); %#ok<AGROW>
    ylabel(colorbar(ax(p)), cbLabel);
end
for it = 1:numel(t)
    for p = 1:np
        img = frame(it, p);
        set(h(p), 'CData', img, 'AlphaData', ~isnan(img));
        title(ax(p), sprintf('%s, t = %.2f s', opts.titles{p}, t(it)));
    end
    appendGifFrame(opts.gifFile, fig, it == 1);
end
close(fig);
end

function img = slice(E, it, p, inside, cellIndex, covered)
% log10 of the summed energy density of all sources at output time it
img = zeros(size(covered));
for s = 1:numel(inside)
    Es = E(:,:,it,p,s);
    img(inside{s}) = img(inside{s}) + Es(cellIndex{s});
end
img = log10(max(img, realmin));
img(~covered) = NaN;
end

function h = drawSlice(ax, xs, zs, img, cl, lab, names)
h = imagesc(ax, xs, zs, img, 'AlphaData', ~isnan(img));
axis(ax, 'xy', 'equal', 'tight');
colormap(ax, turbo); clim(ax, cl);
xlabel(ax, lab(names{1})); ylabel(ax, lab(names{2}));
end
