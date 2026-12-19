function [lam, V, iter, conv] = qr_shifted(A, tol, maxit)
% QR_SHIFTED  QR algorithm with Wilkinson shift and deflation.
% A is first reduced to upper Hessenberg form by Householder reflections
% (tridiagonal if A is symmetric), so that deflation only needs a(m,m-1).
% A_k - mu I = Q R,  A_{k+1} = R Q + mu I, acting on the active block 1:m.
% Deflate when |a(m,m-1)| < tol*(|a(m,m)| + |a(m-1,m-1)|).
[H, V] = householder_hess(A);  % A = V*H*V'
n = size(H,1); m = n; iter = 0; conv = false;
while m > 1 && iter < maxit
    if abs(H(m,m-1)) < tol*(abs(H(m,m)) + abs(H(m-1,m-1)))
        H(m,m-1) = 0; m = m - 1; continue;           % deflate
    end
    iter = iter + 1;
    a = H(m-1,m-1); b = H(m,m-1); c = H(m,m); d = (a - c)/2;
    s = sign(d); if s == 0, s = 1; end
    mu = c - s*b^2/(abs(d) + sqrt(d^2 + b^2));       % Wilkinson shift
    I = eye(m);
    [Q, R] = qr(H(1:m,1:m) - mu*I);
    H(1:m,1:m) = R*Q + mu*I;
    H(1:m,m+1:n) = Q'*H(1:m,m+1:n);                  % keep the full similarity
    V(:,1:m) = V(:,1:m)*Q;
end
if m == 1, conv = true; end
lam = diag(H);
end
