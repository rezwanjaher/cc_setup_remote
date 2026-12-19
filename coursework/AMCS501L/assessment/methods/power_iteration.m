function [lam, x, iter, converged] = power_iteration(A, x0, tol, maxit)
% POWER_ITERATION  Largest (in absolute value) eigenvalue of A.
%
%   y = A*x,  lambda = x'*y (Rayleigh quotient),  x = y/||y||
%
% Stop when the eigen-residual ||A*x - lambda*x|| < tol*|lambda|.

x = x0 / norm(x0);
converged = false;

for iter = 1:maxit
    y = A * x;
    lam = x' * y;
    if norm(y - lam * x) < tol * abs(lam)
        converged = true;
        break;
    end
    x = y / norm(y);
end
end
