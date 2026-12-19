function [x, iter, status] = gmres_solve(A, b, x0, tol, maxit)
% GMRES_SOLVE  Solve Ax = b with GMRES (no restart).
%
% At step k, GMRES finds the x in the Krylov space that makes
% ||b - Ax|| as small as possible. It uses
%   - Arnoldi (modified Gram-Schmidt) to build an orthonormal basis V,
%   - Givens rotations to solve the small least-squares problem.
% Stop when ||b - Ax|| / ||b|| < tol.

n = length(b);
maxit = min(maxit, n);

r0 = b - A * x0;
beta = norm(r0);

V = zeros(n, maxit+1);        % basis vectors
H = zeros(maxit+1, maxit);    % Hessenberg matrix
cs = zeros(maxit, 1);         % Givens cosines
sn = zeros(maxit, 1);         % Givens sines
g = zeros(maxit+1, 1);        % right-hand side of the small problem
g(1) = beta;
V(:, 1) = r0 / beta;
status = 'max iterations reached';

for k = 1:maxit
    % Step 1: Arnoldi step
    w = A * V(:, k);
    for j = 1:k
        H(j, k) = V(:, j)' * w;
        w = w - H(j, k) * V(:, j);
    end
    H(k+1, k) = norm(w);
    if H(k+1, k) > 0
        V(:, k+1) = w / H(k+1, k);
    end

    % Step 2: apply the old Givens rotations to the new column
    for j = 1:k-1
        temp = cs(j) * H(j, k) + sn(j) * H(j+1, k);
        H(j+1, k) = -sn(j) * H(j, k) + cs(j) * H(j+1, k);
        H(j, k) = temp;
    end

    % Step 3: new rotation to zero H(k+1, k)
    rho = sqrt(H(k, k)^2 + H(k+1, k)^2);
    cs(k) = H(k, k) / rho;
    sn(k) = H(k+1, k) / rho;
    H(k, k) = rho;
    H(k+1, k) = 0;
    g(k+1) = -sn(k) * g(k);
    g(k) = cs(k) * g(k);

    % Step 4: |g(k+1)| is the residual norm
    if abs(g(k+1)) / norm(b) < tol
        status = 'converged';
        break;
    end
end
iter = k;

% Step 5: solve the small triangular system and form x
y = H(1:k, 1:k) \ g(1:k);
x = x0 + V(:, 1:k) * y;
end
