function [lam, x, iter, conv] = inverse_iteration(A, sigma, x0, tol, maxit)
% INVERSE_ITERATION  Eigenvalue closest to the shift sigma:
% solve (A - sigma I) y = x with one LU factorization, x <- y/||y||,
% lambda = x'Ax. Stops when ||Ax - lambda x|| < tol*|lambda|.
n = size(A,1);
[L, U, P] = lu(full(A) - sigma*eye(n));
x = x0 / norm(x0); conv = false;
for iter = 1:maxit
    y = U \ (L \ (P*x));
    x = y / norm(y);
    Ax = A*x;  lam = x'*Ax;
    if norm(Ax - lam*x) < tol*abs(lam), conv = true; break; end
end
end
