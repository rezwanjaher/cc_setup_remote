function [x, iter, status] = gauss_seidel_solve(A, b, x0, tol, maxit)
% GAUSS_SEIDEL_SOLVE  Solve Ax = b with the Gauss-Seidel iteration.
%
%   x_i(new) = ( b_i - sum_{j < i} a_ij * x_j(new) - sum_{j > i} a_ij * x_j(old) ) / a_ii
%
% Each new component is used as soon as it is computed.
% Stop when the relative residual ||b - Ax|| / ||b|| < tol.
% status: 'converged', 'max iterations reached', 'diverged'
%         or 'zero on diagonal: not applicable'.

A = full(A);
n = length(b);
x = x0;
iter = 0;

if any(diag(A) == 0)
    status = 'zero on diagonal: not applicable';
    return;
end

for iter = 1:maxit
    x_old = x;
    for i = 1:n
        s1 = A(i, 1:i-1) * x(1:i-1);          % new values (j < i)
        s2 = A(i, i+1:n) * x_old(i+1:n);      % old values (j > i)
        x(i) = (b(i) - s1 - s2) / A(i, i);
    end

    res = norm(b - A * x) / norm(b);          % relative residual
    if res < tol
        status = 'converged';
        return;
    end
    if ~isfinite(res) || res > 1e10
        status = 'diverged';
        return;
    end
end
status = 'max iterations reached';
end
