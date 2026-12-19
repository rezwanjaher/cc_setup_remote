function [H, Q] = householder_hess(A)
% HOUSEHOLDER_HESS  Reduce A to upper Hessenberg form by Householder
% reflections: A = Q*H*Q', Q orthogonal, H upper Hessenberg.
H = full(A); n = size(H,1); Q = eye(n);
for k = 1:n-2
    x = H(k+1:n, k);
    s = sign(x(1)); if s == 0, s = 1; end
    v = x; v(1) = v(1) + s*norm(x);           % v = x + sign(x1)||x|| e1
    nv = norm(v);
    if nv == 0, continue; end                  % column already reduced
    v = v / nv;
    H(k+1:n, k:n) = H(k+1:n, k:n) - 2*v*(v'*H(k+1:n, k:n));   % P*H
    H(:, k+1:n)   = H(:, k+1:n)   - 2*(H(:, k+1:n)*v)*v';     % H*P
    Q(:, k+1:n)   = Q(:, k+1:n)   - 2*(Q(:, k+1:n)*v)*v';     % Q*P
    H(k+2:n, k) = 0;                                          % exact zeros
end
end
