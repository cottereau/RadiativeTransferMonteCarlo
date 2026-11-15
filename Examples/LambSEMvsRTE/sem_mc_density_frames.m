function D = sem_mc_density_frames(depthLambda, opts)
%SEM_MC_DENSITY_FRAMES  Energy density frames of a SEM 2D run and of one or more 2D Monte Carlo
%   RTE variants on the same grid and times (shared by sem_vs_mc_gif and
%   plot_energy_time_distance).
%
%   D = sem_mc_density_frames(depthLambda, opts)
%
%   Units: energy per unit area as a fraction of the radiated energy [1/m^2].
%   SEM  kinetic + strain density (sem_gll_energy_density) gathered on the MC bins, / bin area
%        / E_tot (sem_gll.mat, plateau value);  MC  particle counts / N / bin area.
%   opts: Interface ('free' | 'solid-solid' | 'solid-fluid' | 'none' = full space), Emission (one name or a cell
%         array, passed to rte2d_lamb_line_force; default 'auto' on the free surface, 'hybrid'
%         otherwise), FrameStep (4: every 4th SEM snapshot), SemDir, DataDir.
%         ExportDir (write cpp2d_in_<name>_<d>lambda_<emission>.h5 for cpp_rtmclib lamb2d_run),
%         CppFiles ({label, lamb2d_run output; ...}: added as variants after the MATLAB ones).
%   D: .S (the SEM .mat) .tF .xE .zE .area .semF{i} .mcF{m,i} .em .MC .name .tag .opts
if nargin < 2, opts = struct; end
def = struct('SemDir', '/Volumes/Data/RTELamb/SEM', 'DataDir', '/Volumes/Data/RTELamb/SEMvsRTE', ...
    'FrameStep', 4, 'Emission', 'auto', 'Interface', 'free');
if isfield(opts, 'Interface') && strcmp(opts.Interface, 'none')    % full space (validacaoHomogeneo)
    def.SemDir = '/Volumes/Data/RTECilindro/validacaoHomogeneo/fullspace';  def.DataDir = def.SemDir;  def.Emission = 'far';
elseif isfield(opts, 'Interface') && ~strcmp(opts.Interface, 'free')
    k = strrep(opts.Interface, '-', '');                  % solidsolid / solidfluid
    def.SemDir = ['/Volumes/Data/RTELamb/SEM_' k];  def.DataDir = ['/Volumes/Data/RTELamb/SEMvsRTE_' k];
    def.Emission = 'hybrid';
end
for f = fieldnames(def).'
    if ~isfield(opts, f{1}) || isempty(opts.(f{1})), opts.(f{1}) = def.(f{1}); end
end
names = struct('free', 'Lamb', 'solid_solid', 'Stoneley', 'solid_fluid', 'Scholte', 'none', 'Full');
name = names.(strrep(opts.Interface, '-', '_'));
tag = sprintf('SEM_%s_%glambda', name, depthLambda);
S = load(fullfile(opts.SemDir, [tag '.mat']));
G = load(fullfile(opts.DataDir, 'sem_gll.mat'), 'Rg');
Etot = G.Rg([G.Rg.depthLambda] == depthLambda).Etot;

ks = 3:opts.FrameStep:numel(S.t) - 2;
tF = S.t(ks);
em = cellstr(opts.Emission);
xf = @(e) '';                                             % ExportDir: particles for cpp lamb2d_run
if isfield(opts, 'ExportDir'), xf = @(e) fullfile(opts.ExportDir, sprintf('cpp2d_in_%s_%glambda_%s.h5', name, depthLambda, e)); end
MC = cellfun(@(e) rte2d_lamb_line_force(depthLambda, struct('tFrames', tF, 'WriteGif', false, ...
    'Emission', e, 'Interface', opts.Interface, 'ExportFile', xf(e))), em, 'UniformOutput', false);
MC = [MC{:}];
xE = MC(1).xEdges;  zE = MC(1).zEdges;  area = diff(xE(1:2))*diff(zE(1:2));

% SEM node -> MC bin map
[X, Z] = meshgrid(S.x, S.z);
ix = discretize(X, xE);  iz = discretize(Z, zE);
in = ~isnan(ix) & ~isnan(iz);
nb = [numel(xE) - 1, numel(zE) - 1];
lin = sub2ind(nb, ix(in), iz(in));

nm = numel(MC);
semF = cell(1, numel(ks));  mcF = cell(nm, numel(ks));  ops = [];
for i = 1:numel(ks)
    [e, ops] = sem_gll_energy_density(S, ks(i), ops);
    eb = accumarray(lin, ops.W2(in).*e(in), [prod(nb) 1]);
    semF{i} = reshape(eb, nb)/(area*Etot);
    for m = 1:nm
        fr = MC(m).frames{i};
        mcF{m, i} = fr.P + fr.SV + reshape(fr.iw, nb);
    end
end
if isfield(opts, 'CppFiles')                              % {label, lamb2d_run output} pairs: extra variants
    for c = 1:size(opts.CppFiles, 1)
        fn = opts.CppFiles{c, 2};  tc = h5read(fn, '/frames/t');
        assert(numel(tc) == numel(tF) && max(abs(tc(:) - tF(:))) < 1e-12, 'C++ frames on other times');
        F = h5read(fn, '/frames/P') + h5read(fn, '/frames/SV') + h5read(fn, '/frames/iw');   % nx x nz x nt
        for i = 1:numel(ks), mcF{nm + c, i} = double(F(:, :, i)); end
        em{end + 1} = opts.CppFiles{c, 1};                   %#ok<AGROW>
    end
end
D = struct('S', S, 'tF', tF, 'xE', xE, 'zE', zE, 'area', area, 'semF', {semF}, 'mcF', {mcF}, ...
    'em', {em}, 'MC', MC, 'name', name, 'tag', tag, 'opts', opts);
end
