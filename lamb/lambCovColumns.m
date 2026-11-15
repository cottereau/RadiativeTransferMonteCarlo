function L = lambCovColumns(med, het)
%LAMBCOVCOLUMNS  Columns L of the covariance C = L L' of the fluctuations of (lambda, mu, rho):
%   C_cd = cv_c cv_d r_cd m_c m_d (het.cv coefficients of variation, het.corr = [r_lm r_lr r_mr]).
m = [med.lambda; med.mu; med.rho];  sd = het.cv(:).*m;  r = het.corr;
C = (sd*sd.').*[1 r(1) r(2); r(1) 1 r(3); r(2) r(3) 1];
[V, E] = eig((C + C.')/2);  L = V*sqrt(max(E, 0));
end
