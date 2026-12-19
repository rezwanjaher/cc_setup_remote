function [x, iter, status] = cg_solve(M, f, x0, tol, maxit)
% CG_SOLVE  Conjugate gradient for M x = f, M symmetric positive definite.
%
% In Problem 1, M = A'A and f = A'b.
% Stop when ||f - Mx|| / ||f|| < tol.

x = x0;
r = f - M * x;          % residual
p = r;                  % search direction
rr = r' * r;
status = 'max iterations reached';

for iter = 1:maxit
    Mp = M * p;
    alpha = rr / (p' * Mp);        % step length
    x = x + alpha * p;             % new approximation
    r = r - alpha * Mp;            % new residual
    rr_new = r' * r;

    if sqrt(rr_new) / norm(f) < tol
        status = 'converged';
        return;
    end

    beta = rr_new / rr;
    p = r + beta * p;              % new search direction
    rr = rr_new;
end
end
