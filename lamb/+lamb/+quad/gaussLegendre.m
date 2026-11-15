function [x, w] = gaussLegendre(n, a, b)
%GAUSSLEGENDRE  Golub-Welsch Gauss-Legendre nodes and weights (columns) on [a, b], default [-1, 1].
if nargin < 2, a = -1; b = 1; end
i = (1:n-1)';
beta = i./sqrt(4*i.^2 - 1);
[V, D] = eig(diag(beta, 1) + diag(beta, -1));
[x, idx] = sort(diag(D));
w = 2*V(1, idx)'.^2;
x = (b - a)/2*x + (a + b)/2;
w = (b - a)/2*w;
end
