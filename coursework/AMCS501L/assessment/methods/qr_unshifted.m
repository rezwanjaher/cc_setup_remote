function [lam, V, iter, converged] = qr_unshifted(A, tol, maxit)
% QR_UNSHIFTED  QR algorithm without shift.
%
%   A_k = Q_k * R_k,   A_{k+1} = R_k * Q_k.
%
% A_k converges to a (nearly) diagonal matrix for symmetric A; its diagonal
% holds the eigenvalues. V = Q_1*Q_2*... holds the eigenvectors.
% Stop when the part below the diagonal is small: ||tril(A_k,-1)||_F < tol*||A||_F.

Ak = full(A);
n = size(Ak, 1);
V = eye(n);
converged = false;

for iter = 1:maxit
    [Q, R] = qr(Ak);
    Ak = R * Q;
    V = V * Q;
    if norm(tril(Ak, -1), 'fro') < tol * norm(A, 'fro')
        converged = true;
        break;
    end
end
lam = diag(Ak);
end
