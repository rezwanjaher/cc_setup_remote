function [x, iter, status] = jacobi_solve(A, b, x0, tol, maxit)
% JACOBI_SOLVE  Solve Ax = b with the Jacobi iteration.
%
%   x_i(new) = ( b_i - sum_{j ~= i} a_ij * x_j(old) ) / a_ii
%
% Every component uses only the OLD values.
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
        s = A(i, :) * x_old - A(i, i) * x_old(i);   % sum over j ~= i
        x(i) = (b(i) - s) / A(i, i);
    end

    res = norm(b - A * x) / norm(b);              % relative residual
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
