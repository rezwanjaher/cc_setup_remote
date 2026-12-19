function [lam, x, iter, converged] = inverse_iteration(A, sigma, x0, tol, maxit)
% INVERSE_ITERATION  Eigenvalue of A closest to the shift sigma.
%
%   solve (A - sigma*I)*y = x,  x = y/||y||,  lambda = x'*A*x
%
% (A - sigma*I) is factorised once with LU, and the factors are reused.
% Stop when ||A*x - lambda*x|| < tol*|lambda|.

n = size(A, 1);
[L, U, P] = lu(full(A) - sigma * eye(n));
x = x0 / norm(x0);
converged = false;

for iter = 1:maxit
    y = U \ (L \ (P * x));
    x = y / norm(y);
    Ax = A * x;
    lam = x' * Ax;
    if norm(Ax - lam * x) < tol * abs(lam)
        converged = true;
        break;
    end
end
end
