function out = testLambEquipartitionRandomMedium(opts)
%TESTLAMBEQUIPARTITIONRANDOMMEDIUM  Stationarity of equipartition in a random medium.
%   out = testLambEquipartitionRandomMedium('Iface', 'free', 'Law', 'gaussian', 'ka', 1)     (~10 min free surface)
%
%   testLambSlabTransport/testLocalRuleStationarity with the random-medium path of lambStationarity (nonlocal Gram, lambRandomGram): uniform
%   equipartition must stay stationary under the local rule (rule B with Q_t -> Gram, coherent
%   labels, auto evanescent share, tunnelling). Depth windows 0-1/2, 1/2-1, 1-3 lambda_S on each
%   side (8 GL depths each). Pass: every body cell J/R within 3 % per window; tunnelling
%   |sum Jbnd - sum Rtun| per type within 3 % of its sum; total balance per depth 1e-9 (free
%   surface) / 1e-7 (two media: the point-scatterer testLambSlabTransport/testLocalRuleStationarity level, quadrature-limited).
%   Iface 'free' | 'fluid' (rho 0.8, alpha 0.9) | 'solid' (rho 5, 0.9 sqrt 3, 0.9);
%   Law 'gaussian' | 'exp'; k_S a = ka (same random medium statistics on both sides).
%   Law 'mono': hard spheres, eta 0.40 (lambMonodispersePhi, numerical lambDepthCorr); here ka
%   is k_S D (8.48 = 8 mm at 500 kHz, vs 2962 m/s), and a = Lc.
arguments
    opts.Iface char {mustBeMember(opts.Iface, {'free', 'fluid', 'solid', 'fluid15'})} = 'free'
    opts.Law char {mustBeMember(opts.Law, {'gaussian', 'exp', 'point', 'mono'})} = 'gaussian'   % point: testLambSlabTransport/testLocalRuleStationarity
    opts.ka (1,1) double = 1
end
here = fileparts(mfilename('fullpath'));
addpath(fullfile(here, '..', '..'));  AddRTMCLib(fullfile(here, '..', '..'), false);
s0 = lamb.Medium(1, sqrt(3), 1);  cv = [0.05 0.08 0.10];  cr = [0.5 0.3 0.4];
switch opts.Iface
    case 'free',  I = lamb.Interface(s0);
    case 'fluid', I = lamb.Interface(s0, lamb.Medium(0.8, 0.9));
    case 'fluid15', I = lamb.Interface(s0, lamb.Medium(1, 1.5));  % the box fluid of testLambEquipartitionBox
    case 'solid', I = lamb.Interface(s0, lamb.Medium(5, 0.9*sqrt(3), 0.9));
end
a = opts.ka;
if strcmp(opts.Law, 'point')                                       % testLambSlabTransport/testLocalRuleStationarity (point scatterers)
    hp = struct('n', 4e-3, 'V', 10, 'drho', 0.3, 'dmu', 0.3);
    M = lambScatteringModel(LambModel(I, 1), hp, hp, 'dslab', 0);
else
    if strcmp(opts.Law, 'mono')
        [Phi, a] = lambMonodispersePhi(0.40, opts.ka);
    else
        mc = MaterialClass(struct('dimension', 3), 1/(2*pi), 0, [s0.alpha s0.beta], cv, cr, opts.Law, a);  mc.CalcSigma;
        Phi = mc.Phi;
    end
    het = struct('Phi', Phi, 'a', a, 'cv', cv, 'corr', cr, 'law', opts.Law);
    M = LambModel(I, 1);  M.het = {het, het};
end
lam = 2*pi;  win = [0 0.5; 0.5 1; 1 3]*lam;  [x, wx] = lamb.quad.gaussLegendre(8);
z = [];  wz = [];  id = [];
sides = 1:1 + ~isempty(I.upper);
for sgn = 3 - 2*sides
    for i = 1:3
        z = [z, sgn*(win(i, 1) + diff(win(i, :))*(x.' + 1)/2)]; %#ok<AGROW>
        wz = [wz, diff(win(i, :))*wx.'/2];  id = [id, sgn*i*ones(1, 8)]; %#ok<AGROW>
    end
end
tic;  o = lambStationarity(M, z);  t = toc;
out = struct('balance', max(abs(o.balance(:, 1)./o.balance(:, 2) - 1), [], 'includenan'), 'cells', 0, 'tun', 0, ...
             'neg', sum(o.neg(:, 1))/sum(o.neg(:, 2)), 'time', t);
fprintf('testLambEquipartitionRandomMedium %s, %s, k_S a = %g: %d depths [%.0f s]\n', opts.Iface, opts.Law, a, numel(z), t);
fprintf('  total balance per depth: max %.1e\n', out.balance);
for m = sides
    for i = 1:3
        sel = id == (3 - 2*m)*i;  worst = 0;  where = '';
        for b = 1:numel(o.cells(m).types)
            J = sum(o.J{m}{b}(:, :, sel).*reshape(wz(sel), 1, 1, []), 3);
            R = sum(o.R{m}{b}(:, :, sel).*reshape(wz(sel), 1, 1, []), 3);
            e = abs(J(:)./R(:) - 1);  e(R(:) == 0 & J(:) == 0) = 0;
            if any(isnan(e)), worst = NaN;  where = [o.cells(m).types{b} ' NaN'];  break, end
            if max(e) > worst, worst = max(e);  where = o.cells(m).types{b}; end
        end
        fprintf('  medium %d window %d (%.1f-%.1f lambda): max |J/R - 1| %.2f %% (%s)\n', m, i, win(i, :)/lam, 100*worst, where);
        out.cells = max(out.cells, worst, 'includenan');
    end
end
if numel(sides) == 2                                               % tunnelling, per type
    for m = sides
        o2 = 3 - m;  sel = sign(z) == (3 - 2*o2);                  % events in the OTHER medium
        for b = 1:numel(o.cells(m).types)
            Jb = sum(o.Jbnd{m}{b}(:, sel).*wz(sel), 2);  Rt = sum(o.Rtun{m}{b}(:, sel).*wz(sel), 2);
            if sum(abs(Rt)) == 0, continue, end
            e = abs(sum(Jb) - sum(Rt))/sum(abs(Rt));  out.tun = max(out.tun, e);
            fprintf('  tunnelling into %s: |sum Jbnd - sum Rtun| / sum|Rtun| %.1e\n', o.cells(m).types{b}, e);
        end
    end
end
out.pass = ~isnan(out.cells) && out.balance < 1e-9 + 1e-7*(numel(sides) == 2) && out.cells < 0.03 && out.tun < 0.03;
fprintf('  neg/pos label mass %.1f %%   ->  %s\n', 100*out.neg, string(ifelse(out.pass, 'PASS', 'FAIL')));
out.o = o;  out.z = z;  out.wz = wz;  out.id = id;
end

function r = ifelse(c, a, b)
if c, r = a; else, r = b; end
end

