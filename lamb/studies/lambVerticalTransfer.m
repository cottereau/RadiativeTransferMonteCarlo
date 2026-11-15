function out = lambVerticalTransfer(opts)
%LAMBVERTICALTRANSFER  Report: the vertical wavevector transfer q_z.
%   out = lambVerticalTransfer()                        (~5 min)
%   out = lambVerticalTransfer('ka', [0.03 0.1 0.3 1 3])
%
%   Depth-integrated rates involving the interface wave, per medium (lambRandomKernels,
%   'Depth','integrated'): IW1 -> body and IW1 -> IW (scatterers in each medium), and
%   P1/SV1/SH1 at 45 deg -> IW1 (lower medium). Three treatments of q_z against the exact
%   half-space double depth integral ('exact'):
%     'real'  q_z = Re(...), the evanescent decay dropped: interfaceFormFactors (q = k_b n - k_I x)
%     'full'  the local pair form with complex q_z (assumes the correlation fits in the medium)
%   plus F = exact/point (point: Phi(0), the size of the form-factor effect itself).
%   Free surface (Rayleigh), solid-fluid (Scholte), solid-solid (Stoneley); Gaussian and
%   von Karman (nu = 0.5); k_S a = opts.ka.
arguments
    opts.ka (1,:) double = [0.03 0.1 0.3 1 3]
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
s0 = lamb.Medium(1, sqrt(3), 1);  w = 1;  cv = [0.05 0.08 0.10];  cr = [0.5 0.3 0.4];
IF = {lamb.Interface(s0), lamb.Interface(s0, lamb.Medium(0.8, 0.9)), ...
      lamb.Interface(s0, lamb.Medium(5, 0.9*sqrt(3), 0.9))};
out = struct('iface', {}, 'law', {}, 'ka', {}, 'what', {}, 'F', {}, 'real', {}, 'full', {});
for c = 1:3
    I = IF{c};  M = LambModel(I, 1);  cells = lambMediumCells(I);
    fprintf('\n%s (IW1 k/k_S = %.4f)   misfits vs exact half-space integral\n', I.kind, M.T.poles(1).k);
    fprintf('  %-9s %5s  %-16s %8s %9s %9s\n', 'law', 'k a', 'rate', 'F', 'real', 'full');
    for L = {'gaussian', 'VonKarman'}
        for a = opts.ka
            mc = MaterialClass(struct('dimension', 3), w/(2*pi), 0, [s0.alpha s0.beta], cv, cr, L{1}, a);
            if strcmp(L{1}, 'VonKarman'), mc.SpectralParam = struct('nu', 0.5); end
            mc.CalcSigma;
            het = struct('Phi', mc.Phi, 'a', a, 'cv', cv, 'corr', cr);
            het0 = het;  het0.Phi = @(x) mc.Phi(0) + 0*x;
            hs = {het, het, het, het0};  qs = {'exact', 'real', 'full', 'full'};
            run = @(inc, p, z, v) lambRandomKernels(M.T, inc, p, w, z, hs{v}, 'Tflip', M.Tflip, ...
                                                    'Depth', 'integrated', 'Qz', qs{v});
            for m = 1:numel(cells)
                zs = (3 - 2*m)*1e-6;  R = cell(1, 4);
                for v = 1:4, R{v} = run('IW1', [], zs, v); end
                out = [out, row(I.kind, L{1}, a, sprintf('IW1 -> body (%d)', m), cellfun(@(K) K.total - sum(K.iw), R))]; %#ok<AGROW>
                out = [out, row(I.kind, L{1}, a, sprintf('IW1 -> IW (%d)', m), cellfun(@(K) sum(K.iw), R))]; %#ok<AGROW>
            end
            for t = 1:numel(cells(1).types)
                ty = cells(1).types{t};  R = cell(1, 4);
                for v = 1:4, R{v} = run(ty, sin(pi/4)/cells(1).c(t), 1e-6, v); end
                out = [out, row(I.kind, L{1}, a, [ty ' 45 -> IW1'], cellfun(@(K) K.iw(1), R))]; %#ok<AGROW>
            end
        end
    end
end
end

function o = row(kind, law, a, what, v)
% v = [exact real full point]
o = struct('iface', kind, 'law', law, 'ka', a, 'what', what, 'F', v(1)/v(4), ...
           'real', v(2)/v(1) - 1, 'full', v(3)/v(1) - 1);
fprintf('  %-9s %5.2f  %-16s %8.4f %+8.1f%% %+8.1f%%\n', law, a, what, o.F, 100*o.real, 100*o.full);
end
