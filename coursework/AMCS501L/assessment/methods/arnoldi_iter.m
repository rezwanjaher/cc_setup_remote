function [V, H, k, breakdown] = arnoldi_iter(A, b, m, tol)
% ARNOLDI_ITER  m steps of the Arnoldi iteration.
%
% Builds orthonormal vectors V(:,1), V(:,2), ... and the Hessenberg matrix H.
% Gram-Schmidt is done twice ("twice is enough") so that V stays orthonormal.
%
% No breakdown: V is n x (m+1), H is (m+1) x m, and A*V(:,1:m) = V*H.
% Breakdown (H(k+1,k) < tol*||A||_1): V is n x k, H is k x k, and A*V = V*H.

n = length(b);
m = min(m, n);
V = zeros(n, m+1);
H = zeros(m+1, m);
V(:, 1) = b / norm(b);
breakdown = false;

for k = 1:m
    % Step 1: new direction
    w = A * V(:, k);

    % Step 2: remove the parts along V(:,1..k) (modified Gram-Schmidt)
    for j = 1:k
        H(j, k) = V(:, j)' * w;
        w = w - H(j, k) * V(:, j);
    end

    % Step 3: do it once more, to remove rounding errors
    for j = 1:k
        c = V(:, j)' * w;
        H(j, k) = H(j, k) + c;
        w = w - c * V(:, j);
    end

    % Step 4: normalise, or stop if w is (almost) zero
    H(k+1, k) = norm(w);
    if H(k+1, k) < tol * norm(A, 1)
        breakdown = true;
        V = V(:, 1:k);
        H = H(1:k, 1:k);
        return;
    end
    V(:, k+1) = w / H(k+1, k);
end
k = m;
end
