%% Physical checks of TMatrix.sphereScattering
%
% 1. INCLUSION = HOST -> no scattering
% 2. RAYLEIGH LIMIT  -> sigma proportional to omega^4 as ka -> 0
% 3. CONVERGENCE     -> stable result as nmax increases
% 4. RECIPROCITY     -> sig_PS / sig_SP = 2*(vp/vs)^2 (detailed balance)

clear; clc
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root); AddRTMCLib(root,false);

host = struct('lam',1.1229e10,'mu',1.0378e10,'rho',2050);
inclusion = struct('lam',2.5774e10,'mu',2.8322e10,'rho',2450);
a  = 4e-3;

vp = sqrt((host.lam+2*host.mu)/host.rho);
vs = sqrt(host.mu/host.rho);

%% 1) inclusion identical to the host
o = TMatrix.sphereScattering(a,host,host,2*pi*500e3);
fprintf('1) inclusion = host: sig_P/(pi a^2) = %.2e , sig_S/(pi a^2) = %.2e  (expected ~0)\n', ...
        o.sig_P/(pi*a^2), o.sig_S/(pi*a^2));

%% 2) Rayleigh limit: sigma ~ omega^4
fprintf('\n2) Rayleigh limit (slope of log sigma vs log omega, expected 4):\n');
fs = [2e3 4e3 8e3 16e3];
sP = zeros(size(fs)); sS = sP;
for i = 1:numel(fs)
    o = TMatrix.sphereScattering(a,host,inclusion,2*pi*fs(i));
    sP(i) = o.sig_P; sS(i) = o.sig_S;
end
pP = polyfit(log(fs),log(sP),1);
pS = polyfit(log(fs),log(sS),1);
fprintf('   P incidence: %.3f | S incidence: %.3f\n',pP(1),pS(1));
fprintf('   ka_S at the lowest: %.4f\n',2*pi*fs(1)*a/vs);

%% 3) convergence in nmax
fprintf('\n3) convergence in nmax (500 kHz):\n');
ref = TMatrix.sphereScattering(a,host,inclusion,2*pi*500e3,struct('nmax',24));
for nm = [8 12 16 20]
    o = TMatrix.sphereScattering(a,host,inclusion,2*pi*500e3,struct('nmax',nm));
    fprintf('   nmax=%2d: sig_P dif %.2e | sig_S dif %.2e\n',nm, ...
            abs(o.sig_P-ref.sig_P)/ref.sig_P,abs(o.sig_S-ref.sig_S)/ref.sig_S);
end

%% 4) detailed balance: sig_PS/sig_SP = 2*(vp/vs)^2
% Links the two paths, solved by independent systems and projections: the
% strongest cross-check available here.
fprintf('\n4) detailed balance, expected 2*(vp/vs)^2 = %.4f:\n',2*(vp/vs)^2);
for f = [300e3 500e3 800e3]
    o = TMatrix.sphereScattering(a,host,inclusion,2*pi*f);
    razao = o.sig_PS/o.sig_SP;
    fprintf('   f=%3.0f kHz: %.4f  (error %.2f%%)\n', ...
            f/1e3,razao,100*abs(razao/(2*(vp/vs)^2)-1));
    assert(abs(razao/(2*(vp/vs)^2)-1) < 0.02,'detailed balance violated')
end

%% 5) cross-sections in the three bands of the study
fprintf('\n5) cross-sections in the bands (normalized by pi a^2):\n');
fprintf('   %8s %8s %10s %10s %10s %10s\n','f (kHz)','ka_S','sPP','sPS','sSS','sSP');
for f = [300e3 500e3 800e3]
    o = TMatrix.sphereScattering(a,host,inclusion,2*pi*f);
    n0 = pi*a^2;
    fprintf('   %8.0f %8.2f %10.4f %10.4f %10.4f %10.4f\n', ...
            f/1e3,2*pi*f*a/vs,o.sig_PP/n0,o.sig_PS/n0,o.sig_SS/n0,o.sig_SP/n0);
end
