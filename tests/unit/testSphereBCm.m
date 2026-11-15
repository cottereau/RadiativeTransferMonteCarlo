%% Validates TMatrix.sphereBCkernel for a general azimuthal order m
%
% 1. legAssoc against finite differences
% 2. FACTORIZATION: feeding the true P_n^m, each quantity must be written as
%    (radial factor) x (angular function), with the radial factor independent
%    of th AND of phi. This only happens if all the algebra is right, and it
%    uses the Legendre equation, which did not enter the derivation.
%
%    expected angular functions, with C=cos(m ph), S=sin(m ph):
%      spheroidal (P, SV):   ur,srr ~ P_n^m C | uth,srt ~ dP_n^m/dth C
%                            uph,srp ~ (m/sin th) P_n^m S
%      toroidal (SH):        ur,srr = 0       | uth,srt ~ (m/sin th) P_n^m C
%                            uph,srp ~ dP_n^m/dth S
%
%    The toroidal field has C and S swapped relative to the spheroidal one: with
%    psi ~ sin(m ph), u_th = (1/(r sin th)) d psi/d ph ~ cos(m ph) e
%    u_ph = -(1/r) d psi/d th ~ sin(m ph).

clear; clc
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root); AddRTMCLib(root,false);

lam = 1.1229e10; mu = 1.0378e10; rho = 2050;
vs  = sqrt(mu/rho); ks = 2*pi*500e3/vs;
a   = 4e-3;

%% 1) legAssoc
fprintf('--- legAssoc against finite differences ---\n');
u0 = 0.37; h = 1e-5;
g = @(nn,uu) primeiro(@() TMatrix.legAssoc(nn,1,uu));
for n = [1 3 7]
    [L0,L1,L2,L3] = TMatrix.legAssoc(n,1,u0);
    d1 = (g(n,u0+h)-g(n,u0-h))/(2*h);
    d2 = (g(n,u0+h)-2*g(n,u0)+g(n,u0-h))/h^2;
    d3 = (g(n,u0+2*h)-2*g(n,u0+h)+2*g(n,u0-h)-g(n,u0-2*h))/(2*h^3);
    fprintf('  n=%d: err L1 %.1e  L2 %.1e  L3 %.1e (L3 by FD is noisy)\n', ...
            n,abs(L1-d1)/abs(d1),abs(L2-d2)/abs(d2),abs(L3-d3)/abs(d3));
end

%% 2) factorization
fprintf('\n--- kernel factorization (relative spread of the radial factor) ---\n');
ths = [0.4 0.9 1.5 2.3];
phs = [0.2 1.1 2.5];
for m = [0 1]
    for n = max(m,0+ (m>0)):3:9
        if n < m, continue, end
        [Z0,Z1,Z2,Z3] = TMatrix.sphereFun('j',n,ks*a);
        Zr = [Z0, ks*Z1, ks^2*Z2, ks^3*Z3];

        F = []; c = 0;
        for th = ths
            for ph = phs
                c = c+1;
                u = cos(th);
                [L0,L1,L2,L3] = TMatrix.legAssoc(n,m,u);
                bc = TMatrix.sphereBCkernel(a,th,ph,m,lam,mu,Zr(1),Zr(2),Zr(3),Zr(4),L0,L1,L2,L3);

                C = cos(m*ph); S = sin(m*ph);
                dP = -sin(th)*L1;
                ax = m*L0/sin(th);

                angE = [L0*C; dP*C; ax*S; L0*C; dP*C; ax*S];   % spheroidal
                angT = [1;     ax*C; dP*S; 1;     ax*C; dP*S];  % toroidal
                F(:,c) = [bc(1:6)./angE; bc(7:12)./angE; bc(13:18)./angT]; %#ok<AGROW>
            end
        end

        % rows identically zero by symmetry (ur and srr of the toroidal field,
        % and everything carrying m when m=0) are reported separately.
        % A row is left out only if it is identically zero or NaN (0/0, when
        % the angular function vanishes by symmetry). A global relative
        % threshold does not work: stress and displacement differ by ~1e13 in
        % scale, and the displacement ended up excluded from the test.
        esc  = max(abs(F),[],2);
        vivo = isfinite(esc) & esc > 0;
        disp_rel = zeros(size(esc));
        disp_rel(vivo) = max(abs(F(vivo,:)-mean(F(vivo,:),2)),[],2)./abs(mean(F(vivo,:),2));

        fprintf('  m=%d n=%d: P sph %.1e | SV sph %.1e | SH tor %.1e | zero rows: %s\n', ...
                m,n,max(disp_rel(1:6)),max(disp_rel(7:12)),max(disp_rel(13:18)), ...
                mat2str(find(~vivo).'));
    end
end

function v = primeiro(f)
[v,~,~,~] = f();
end
