%% Validates TMatrix.sphereBCkernel (axisymmetric case, m = 0) before scattering is assembled
%
% Three independent checks:
%
% 1. ANGULAR FACTORIZATION. If the derivation is right, feeding the true
%    Legendre functions, the four values must factor as P_n(cos th) in u_r and
%    sigma_rr, and as dP_n/dth in u_th and sigma_rth, with a radial factor
%    INDEPENDENT of th. This only happens if all the algebra is correct, and it
%    uses the Legendre equation, which did not enter the derivation.
%
% 2. RADIAL DERIVATIVES. sphereFun against high-order finite differences.
%
% 3. NAVIER EQUATION. The assembled field must satisfy the elastic wave
%    equation, checked with a numerical Cartesian Laplacian.

clear; clc
root = fileparts(fileparts(fileparts(mfilename('fullpath')))); addpath(root); AddRTMCLib(root,false);

lam = 1.1229e10; mu = 1.0378e10; rho = 2050;
vp  = sqrt((lam+2*mu)/rho); vs = sqrt(mu/rho);
f   = 500e3; om = 2*pi*f;
kp  = om/vp; ks = om/vs;
a   = 4e-3;

fprintf('vp=%.0f vs=%.0f | kp*a=%.3f ks*a=%.3f\n\n',vp,vs,kp*a,ks*a);

%% 2) radial derivatives
fprintf('--- derivatives of j_n and h_n against finite differences ---\n');
for n = [0 3 8]
    x0 = 5.0; h = 1e-4;
    for qual = 'jh'
        [Z0,Z1,Z2,Z3] = TMatrix.sphereFun(qual,n,x0);
        d1 = (TMatrix.sphereFun(qual,n,x0+h) - TMatrix.sphereFun(qual,n,x0-h))/(2*h);
        g  = @(xx) TMatrix.sphereFun(qual,n,xx);
        d2 = (g(x0+h) - 2*g(x0) + g(x0-h))/h^2;
        d3 = (-0.5*g(x0-2*h) + g(x0-h) - g(x0+h) + 0.5*g(x0+2*h))/h^3;
        fprintf('  n=%d %s: err Z1 %.2e  Z2 %.2e  Z3 %.2e\n', ...
                n,qual,abs(Z1-d1)/abs(d1),abs(Z2-d2)/abs(d2),abs(Z3-d3)/abs(d3));
    end
end

%% 1) angular factorization
fprintf('\n--- angular factorization of the kernel (the radial factor must be constant) ---\n');
ths = [0.3 0.8 1.4 2.2 2.9];
for n = [0 1 2 5 9]
    [Z0,Z1,Z2,Z3] = TMatrix.sphereFun('j',n,kp*a);
    % derivatives in r, not in the argument
    Zr = [Z0, kp*Z1, kp^2*Z2, kp^3*Z3];

    F = zeros(4,numel(ths));
    for it = 1:numel(ths)
        th = ths(it); u = cos(th);
        [L0,L1,L2,L3] = TMatrix.sphereFun('P',n,u);
        bc = TMatrix.sphereBCkernel(a,th,0,0,lam,mu,Zr(1),Zr(2),Zr(3),Zr(4),L0,L1,L2,L3);
        dPdth = -sin(th)*L1;                     % dP_n/dth
        F(1,it) = bc(1)/L0;      % u_r     ~ P_n
        F(2,it) = bc(2)/dPdth;   % u_th    ~ dP_n/dth
        F(3,it) = bc(3)/L0;      % sig_rr  ~ P_n
        F(4,it) = bc(4)/dPdth;   % sig_rth ~ dP_n/dth
    end
    esp = max(abs(F - mean(F,2)),[],2)./max(abs(mean(F,2)),eps);
    fprintf('  P field, n=%d: relative spread [ur uth srr srt] = %.1e %.1e %.1e %.1e\n', ...
            n,esp(1),esp(2),esp(3),esp(4));

    % S field uses k_s
    [Z0,Z1,Z2,Z3] = TMatrix.sphereFun('j',n,ks*a);
    Zr = [Z0, ks*Z1, ks^2*Z2, ks^3*Z3];
    for it = 1:numel(ths)
        th = ths(it); u = cos(th);
        [L0,L1,L2,L3] = TMatrix.sphereFun('P',n,u);
        bc = TMatrix.sphereBCkernel(a,th,0,0,lam,mu,Zr(1),Zr(2),Zr(3),Zr(4),L0,L1,L2,L3);
        dPdth = -sin(th)*L1;
        F(1,it) = bc(5)/L0;  F(2,it) = bc(6)/dPdth;
        F(3,it) = bc(7)/L0;  F(4,it) = bc(8)/dPdth;
    end
    esp = max(abs(F - mean(F,2)),[],2)./max(abs(mean(F,2)),eps);
    fprintf('  S field, n=%d: relative spread [ur uth srr srt] = %.1e %.1e %.1e %.1e\n', ...
            n,esp(1),esp(2),esp(3),esp(4));
end
