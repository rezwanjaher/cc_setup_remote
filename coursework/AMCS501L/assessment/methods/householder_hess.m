function [H, Q] = householder_hess(A)
% HOUSEHOLDER_HESS  Reduce A to upper Hessenberg form with Householder reflections.
%
% Output: H upper Hessenberg, Q orthogonal, with A = Q*H*Q'.
% Step k uses the reflector P = I - 2vv' to make H(k+2:n, k) zero.

H = full(A);
n = size(H, 1);
Q = eye(n);

for k = 1:n-2
    % Step 1: the part of column k below the diagonal
    x = H(k+1:n, k);

    % Step 2: Householder vector v = x + sign(x1)*||x||*e1, then normalise
    s = sign(x(1));
    if s == 0
        s = 1;
    end
    v = x;
    v(1) = v(1) + s * norm(x);
    if norm(v) == 0
        continue;                 % column is already reduced
    end
    v = v / norm(v);

    % Step 3: H = P*H*P and Q = Q*P (P acts on rows/columns k+1..n)
    H(k+1:n, :) = H(k+1:n, :) - 2 * v * (v' * H(k+1:n, :));
    H(:, k+1:n) = H(:, k+1:n) - 2 * (H(:, k+1:n) * v) * v';
    Q(:, k+1:n) = Q(:, k+1:n) - 2 * (Q(:, k+1:n) * v) * v';

    % Step 4: set the tiny rounding errors below the subdiagonal to 0
    H(k+2:n, k) = 0;
end
end
