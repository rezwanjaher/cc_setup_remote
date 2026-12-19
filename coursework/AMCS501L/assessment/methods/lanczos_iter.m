function [V, T, k, breakdown] = lanczos_iter(A, b, m, tol, reorth)
% LANCZOS_ITER  m steps of the Lanczos iteration (A must be symmetric).
%
%   w = A*v_k - beta_{k-1}*v_{k-1},  alpha_k = v_k'*w,
%   w = w - alpha_k*v_k,             beta_k = ||w||,  v_{k+1} = w/beta_k.
%
% T is tridiagonal (alpha on the diagonal, beta next to it).
% reorth = true also removes the parts along ALL earlier vectors
% (full reorthogonalization), which keeps V orthonormal.
%
% No breakdown: V is n x (m+1), T is (m+1) x m.
% Breakdown (beta_k < tol*||A||_1): V is n x k, T is k x k.

n = length(b);
m = min(m, n);
V = zeros(n, m+1);
alpha = zeros(m, 1);
beta = zeros(m, 1);
V(:, 1) = b / norm(b);
breakdown = false;

for k = 1:m
    % Step 1: three-term recurrence
    w = A * V(:, k);
    if k > 1
        w = w - beta(k-1) * V(:, k-1);
    end
    alpha(k) = V(:, k)' * w;
    w = w - alpha(k) * V(:, k);

    % Step 2 (optional): full reorthogonalization
    if reorth
        w = w - V(:, 1:k) * (V(:, 1:k)' * w);
    end

    % Step 3: normalise, or stop if w is (almost) zero
    beta(k) = norm(w);
    if beta(k) < tol * norm(A, 1)
        breakdown = true;
        V = V(:, 1:k);
        T = diag(alpha(1:k)) + diag(beta(1:k-1), 1) + diag(beta(1:k-1), -1);
        return;
    end
    V(:, k+1) = w / beta(k);
end

% Build the (m+1) x m tridiagonal matrix
k = m;
T = zeros(m+1, m);
T(1:m, 1:m) = diag(alpha) + diag(beta(1:m-1), 1) + diag(beta(1:m-1), -1);
T(m+1, m) = beta(m);
end
