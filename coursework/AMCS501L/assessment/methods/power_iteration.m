function [lam, x, iter, conv] = power_iteration(A, x0, tol, maxit)
% POWER_ITERATION  Largest-magnitude eigenvalue: x <- Ax/||Ax||,
% lambda = x'Ax (Rayleigh quotient). Stops when ||Ax - lambda x|| < tol*|lambda|.
x = x0 / norm(x0); conv = false;
for iter = 1:maxit
    y = A*x;  lam = x'*y;
    if norm(y - lam*x) < tol*abs(lam), conv = true; break; end
    x = y / norm(y);
end
end
