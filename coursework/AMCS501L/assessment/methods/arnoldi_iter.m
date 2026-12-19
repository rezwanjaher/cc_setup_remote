function [V, H, k, broke] = arnoldi_iter(A, b, m, tol)
% ARNOLDI_ITER  m steps of Arnoldi with modified Gram-Schmidt, done twice
% ("twice is enough") so the basis stays orthonormal to rounding error.
% Without breakdown: V is n x (m+1), H is (m+1) x m, and A*V(:,1:m) = V*H.
% Breakdown (h_{k+1,k} < tol*||A||_1): V is n x k, H is k x k, A*V = V*H.
n = length(b); m = min(m, n);
V = zeros(n, m+1); H = zeros(m+1, m);
V(:,1) = b / norm(b); nA = norm(A, 1); broke = false;
for k = 1:m
    w = A*V(:,k);
    for j = 1:k
        H(j,k) = V(:,j)'*w;  w = w - H(j,k)*V(:,j);
    end
    for j = 1:k                                   % second pass
        c = V(:,j)'*w;  H(j,k) = H(j,k) + c;  w = w - c*V(:,j);
    end
    H(k+1,k) = norm(w);
    if H(k+1,k) < tol*nA
        broke = true; V = V(:,1:k); H = H(1:k,1:k); return;
    end
    V(:,k+1) = w / H(k+1,k);
end
k = m;
end
