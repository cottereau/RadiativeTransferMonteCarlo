function T = theory2d_lamb_line_force(depthLambda, opts)
%THEORY2D_LAMB_LINE_FORCE  2D theory partition (lamb.energyPartition2D) of a vertical LINE
%   force below a free surface, at f0 and averaged over the Ricker energy spectrum -- the
%   theory curve the SEM 2D runs (sem_lamb_ricker_2d) are compared with.
%
%   T = theory2d_lamb_line_force([1 3 5 10])
%
%   Granite (rho 2700, vp 5500, vs 3200), f0 = 500 Hz, lambda_S = vs/f0, z_s = depthLambda*lambda_S.
%   Band average: the energy radiated in channel c is
%   int |S(w)|^2 W_c(w) dw, S the Ricker spectrum (|S| ~ w^2 exp(-(w/wp)^2), lamb.PointSource.ricker),
%   W_c the power per unit length of a unit line force at w; eta_c = that / the same for the total.
%   Frequency nodes: opts.fRange (default [0.05 3] f0), opts.nf (default 60), trapezoid.
%
%   opts.Interface = 'free' (default, granite), 'solid-solid' (Al / Au, as
%   sem_stoneley_ricker_2d; lambda_S = vs1/f0; adds the transmitted channels P2, S2) or
%   'solid-fluid' (soft rock / water; transmitted P in the water reported as P2).
%
%   T(i): .depthLambda .zs .f0.(P,S,[P2,S2],R) (monochromatic at f0) .band.(same)
if nargin < 2, opts = struct; end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..', 'lamb'));
def = struct('f0', 500, 'fRange', [0.05 3], 'nf', 60, 'Interface', 'free');
for f = fieldnames(def).'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = def.(f{1}); end
end
switch opts.Interface
    case 'free'
        iface = lamb.Interface(lamb.Medium(2700, 5500, 3200));  vs = 3200;
        chans = {'P1', 'SV1'};
    case 'solid-solid'
        iface = lamb.Interface(lamb.Medium(2700, 6420, 3040), lamb.Medium(19300, 5220, 2890));  vs = 3040;
        chans = {'P1', 'SV1', 'P2', 'SV2'};
    case 'solid-fluid'
        iface = lamb.Interface(lamb.Medium(2400, 2200, 1100), lamb.Medium(1000, 1500));  vs = 1100;
        chans = {'P1', 'SV1', 'Pf'};                      % Pf: transmitted into the water (as P2)
end
lab = {'P', 'S', 'P2', 'S2'};
lambdaS = vs/opts.f0;
f = linspace(opts.fRange(1), opts.fRange(2), opts.nf)*opts.f0;
S2 = f.^4.*exp(-2*(f/opts.f0).^2);                         % |Ricker spectrum|^2, up to a constant
for i = 1:numel(depthLambda)
    zs = depthLambda(i)*lambdaS;
    src = lamb.PointSource('force', [0 0 1], zs);
    Wc = zeros(numel(chans) + 1, numel(f));
    for j = 1:numel(f)
        EP = lamb.energyPartition2D(iface, src, 2*pi*f(j));
        Wc(:, j) = [cellfun(@(c) EP.W.body.(c), chans).'; EP.W.ifTotal];
    end
    band = trapz(f, S2.*Wc, 2);  band = band/sum(band);
    EP0 = lamb.energyPartition2D(iface, src, 2*pi*opts.f0);
    w0 = [cellfun(@(c) EP0.W.body.(c), chans).'; EP0.W.ifTotal]/EP0.W.total;
    b = struct();  m = struct();
    for c = 1:numel(chans), b.(lab{c}) = band(c);  m.(lab{c}) = w0(c); end
    b.R = band(end);  m.R = w0(end);
    T(i) = struct('depthLambda', depthLambda(i), 'zs', zs, 'f0', m, 'band', b);   %#ok<AGROW>
    fprintf('z_s = %4.1f lambda_S: band %s\n', depthLambda(i), ...
        strjoin(cellfun(@(g) sprintf('%s %.4f', g, b.(g)), fieldnames(b).', 'UniformOutput', false), '  '));
end
end
