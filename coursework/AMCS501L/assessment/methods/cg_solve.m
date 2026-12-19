function [x, iter, flag] = cg_solve(M, f, x0, tol, maxit)
% CG_SOLVE  Conjugate gradient for symmetric positive definite M x = f.
% Stops when ||f - M x||/||f|| < tol.  flag: 0 converged, 1 max iterations.
x = x0; r = f - M*x; p = r; rr = r'*r; nf = norm(f); flag = 1; iter = 0;
for iter = 1:maxit
    Mp = M*p;
    alpha = rr / (p'*Mp);
    x = x + alpha*p;  r = r - alpha*Mp;
    rr_new = r'*r;
    if sqrt(rr_new)/nf < tol, flag = 0; return; end
    p = r + (rr_new/rr)*p;  rr = rr_new;
end
end
