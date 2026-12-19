function [V, T, k, broke] = lanczos_iter(A, b, m, tol, reorth)
% LANCZOS_ITER  m steps of Lanczos for symmetric A (three-term recurrence).
% T is tridiagonal. Without breakdown: V is n x (m+1), T is (m+1) x m.
% Breakdown (beta_k < tol*||A||_1): V is n x k, T is k x k.
% reorth = true adds full reorthogonalization against all previous vectors.
if nargin < 5, reorth = false; end
n = length(b); m = min(m, n);
V = zeros(n, m+1); alpha = zeros(m,1); beta = zeros(m,1);
V(:,1) = b / norm(b); nA = norm(A, 1); broke = false;
for k = 1:m
    w = A*V(:,k);
    if k > 1, w = w - beta(k-1)*V(:,k-1); end
    alpha(k) = V(:,k)'*w;
    w = w - alpha(k)*V(:,k);
    if reorth, w = w - V(:,1:k)*(V(:,1:k)'*w); end
    beta(k) = norm(w);
    if beta(k) < tol*nA
        broke = true; V = V(:,1:k);
        T = diag(alpha(1:k)) + diag(beta(1:k-1),1) + diag(beta(1:k-1),-1);
        return;
    end
    V(:,k+1) = w / beta(k);
end
k = m;
T = zeros(m+1, m);
T(1:m,1:m) = diag(alpha) + diag(beta(1:m-1),1) + diag(beta(1:m-1),-1);
T(m+1,m) = beta(m);
end
