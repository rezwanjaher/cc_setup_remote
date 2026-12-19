function [lam, V, iter, conv] = qr_unshifted(A, tol, maxit)
% QR_UNSHIFTED  Basic QR algorithm: A_k = Q_k R_k, A_{k+1} = R_k Q_k.
% V accumulates Q_1 Q_2 ... (eigenvectors for symmetric A).
% Stops when the strictly lower part is small: ||tril(A_k,-1)||_F < tol*||A||_F.
Ak = full(A); n = size(Ak,1); V = eye(n); nA = norm(Ak, 'fro'); conv = false;
for iter = 1:maxit
    [Q, R] = qr(Ak);
    Ak = R*Q;  V = V*Q;
    if norm(tril(Ak,-1), 'fro') < tol*nA, conv = true; break; end
end
lam = diag(Ak);
end
