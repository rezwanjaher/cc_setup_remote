function [x, iter, flag] = gmres_solve(A, b, x0, tol, maxit)
% GMRES_SOLVE  Full (unrestarted) GMRES: Arnoldi (modified Gram-Schmidt)
% plus Givens rotations. Stops when ||b - A x||/||b|| < tol.
% flag: 0 converged, 1 max iterations.
n = length(b); maxit = min(maxit, n);
r0 = b - A*x0; beta = norm(r0); nb = norm(b);
V = zeros(n, maxit+1); H = zeros(maxit+1, maxit);
cs = zeros(maxit,1); sn = zeros(maxit,1);
g = zeros(maxit+1,1); g(1) = beta; V(:,1) = r0/beta;
flag = 1;
for k = 1:maxit
    w = A*V(:,k);
    for j = 1:k
        H(j,k) = V(:,j)'*w;  w = w - H(j,k)*V(:,j);
    end
    H(k+1,k) = norm(w);
    if H(k+1,k) > 0, V(:,k+1) = w/H(k+1,k); end
    for j = 1:k-1                                   % old rotations
        t = cs(j)*H(j,k) + sn(j)*H(j+1,k);
        H(j+1,k) = -sn(j)*H(j,k) + cs(j)*H(j+1,k);  H(j,k) = t;
    end
    rho = hypot(H(k,k), H(k+1,k));                  % new rotation
    cs(k) = H(k,k)/rho;  sn(k) = H(k+1,k)/rho;
    H(k,k) = rho;  H(k+1,k) = 0;
    g(k+1) = -sn(k)*g(k);  g(k) = cs(k)*g(k);
    if abs(g(k+1))/nb < tol, flag = 0; break; end
end
iter = k;
y = H(1:k,1:k) \ g(1:k);
x = x0 + V(:,1:k)*y;
end
