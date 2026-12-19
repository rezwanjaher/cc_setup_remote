function [x, iter, flag] = jacobi_solve(A, b, x0, tol, maxit)
% JACOBI_SOLVE  Jacobi iteration x_{k+1} = x_k + D^{-1}(b - A x_k).
% Stops when ||b - A x||/||b|| < tol.
% flag: 0 converged, 1 max iterations, 2 diverged, 3 zero on diagonal.
d = full(diag(A)); x = x0; nb = norm(b); iter = 0;
if any(d == 0), flag = 3; return; end
for iter = 1:maxit
    r = b - A*x;
    x = x + r ./ d;
    res = norm(b - A*x) / nb;
    if res < tol, flag = 0; return; end
    if ~isfinite(res) || res > 1e10, flag = 2; return; end
end
flag = 1;
end
