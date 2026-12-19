function [x, iter, flag] = gauss_seidel_solve(A, b, x0, tol, maxit)
% GAUSS_SEIDEL_SOLVE  Gauss-Seidel x_{k+1} = x_k + (D+L)^{-1}(b - A x_k),
% i.e. each new component is used as soon as it is computed.
% Stops when ||b - A x||/||b|| < tol.
% flag: 0 converged, 1 max iterations, 2 diverged, 3 zero on diagonal.
M = tril(A); x = x0;
ws = warning('off', 'all');   % tril(A) can be badly conditioned; the result is still reported
cleanup = onCleanup(@() warning(ws));
 nb = norm(b); iter = 0;
if any(diag(A) == 0), flag = 3; return; end
for iter = 1:maxit
    r = b - A*x;
    x = x + M \ r;                     % forward substitution
    res = norm(b - A*x) / nb;
    if res < tol, flag = 0; return; end
    if ~isfinite(res) || res > 1e10, flag = 2; return; end
end
flag = 1;
end
