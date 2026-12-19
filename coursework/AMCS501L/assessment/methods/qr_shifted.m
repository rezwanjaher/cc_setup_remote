function [lam, V, iter, converged] = qr_shifted(A, tol, maxit)
% QR_SHIFTED  QR algorithm with Wilkinson shift and deflation.
%
% Step 1: reduce A to Hessenberg form H (tridiagonal if A is symmetric).
% Step 2: repeat on the active block H(1:m, 1:m):
%           H - mu*I = Q*R,   H = R*Q + mu*I   (mu = Wilkinson shift)
% Step 3: when |H(m,m-1)| is tiny, H(m,m) is an eigenvalue: make the block
%         smaller (deflation, m = m - 1).

[H, V] = householder_hess(A);         % A = V*H*V'
n = size(H, 1);
m = n;
iter = 0;
converged = false;

while m > 1 && iter < maxit
    % ----- deflation test
    if abs(H(m, m-1)) < tol * (abs(H(m, m)) + abs(H(m-1, m-1)))
        H(m, m-1) = 0;
        m = m - 1;
        continue;
    end
    iter = iter + 1;

    % ----- Wilkinson shift: eigenvalue of the last 2x2 block closer to H(m,m)
    a = H(m-1, m-1);
    b = H(m, m-1);
    c = H(m, m);
    d = (a - c) / 2;
    s = sign(d);
    if s == 0
        s = 1;
    end
    mu = c - s * b^2 / (abs(d) + sqrt(d^2 + b^2));

    % ----- one shifted QR step on the active block
    I = eye(m);
    [Q, R] = qr(H(1:m, 1:m) - mu * I);
    H(1:m, 1:m) = R * Q + mu * I;
    H(1:m, m+1:n) = Q' * H(1:m, m+1:n);   % keep the rest of H consistent
    V(:, 1:m) = V(:, 1:m) * Q;            % update the eigenvectors
end

if m == 1
    converged = true;
end
lam = diag(H);
end
