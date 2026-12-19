function run_eigen(A, label, lam_exact)
% RUN_EIGEN  Problem 3 driver. Eigenvalues and eigenvectors of A by the QR
% algorithm (without and with shift), power iteration, inverse iteration,
% Arnoldi and Lanczos. Prints runtime, iterations and eigenvalue accuracy.
A = full(A); n = size(A,1);
lam_exact = sort(lam_exact(:));
x0 = randn(n,1);
fprintf('\n==============================================================\n');
fprintf('%s   (n = %d)\n', label, n);
fprintf('Exact eigenvalues: min = %.10f, max = %.10f\n', lam_exact(1), lam_exact(end));
fprintf('eig. error = max |computed - exact| over the eigenvalues each method returns\n');
fprintf('vec. resid = max ||A v - lambda v|| over the returned eigenpairs\n');
fprintf('%-24s %9s %7s %8s %12s %12s  %s\n', 'Method', 'time (s)', 'iters', '# eigs', 'eig. error', 'vec. resid', 'status');

t = tic; [lam, V, it, ok] = qr_unshifted(A, 1e-12, 20000); tm = toc(t);
all_eigs('QR, no shift', tm, it, lam, V, ok);
t = tic; [lam, V, it, ok] = qr_shifted(A, 1e-14, 10000); tm = toc(t);
all_eigs('QR, Wilkinson shift', tm, it, lam, V, ok);

t = tic; [lam, v, it, ok] = power_iteration(A, x0, 1e-10, 200000); tm = toc(t);
one_eig('Power iteration', tm, it, lam, v, ok, lam_exact(end));          % largest
sigma = min(diag(A) - (sum(abs(A),2) - abs(diag(A))));                    % Gershgorin lower bound
t = tic; [lam, v, it, ok] = inverse_iteration(A, sigma, x0, 1e-10, 200000); tm = toc(t);
one_eig(sprintf('Inverse it. (s=%.3g)', sigma), tm, it, lam, v, ok, lam_exact(1));  % smallest

t = tic; [V, H, k] = arnoldi_iter(A, x0, n, 1e-8);
[Y, D] = eig(H(1:k,1:k)); tm = toc(t);
all_eigs('Arnoldi', tm, k, diag(D), V(:,1:k)*Y, true);
t = tic; [V, T, k] = lanczos_iter(A, x0, n, 1e-8, false);
[Y, D] = eig(T(1:k,1:k)); tm = toc(t);
all_eigs('Lanczos', tm, k, diag(D), V(:,1:k)*Y, true);
t = tic; [V, T, k] = lanczos_iter(A, x0, n, 1e-8, true);
[Y, D] = eig(T(1:k,1:k)); tm = toc(t);
all_eigs('Lanczos (full reorth.)', tm, k, diag(D), V(:,1:k)*Y, true);

    function all_eigs(name, tm, it, lam, V, ok)
        [lam, p] = sort(real(lam)); V = V(:,p);
        if numel(lam) == n
            err = max(abs(lam - lam_exact));
        else                                          % fewer Ritz values (breakdown)
            err = max(arrayfun(@(l) min(abs(l - lam_exact)), lam));
        end
        res = max(sqrt(sum((A*V - V*diag(lam)).^2, 1)) ./ sqrt(sum(V.^2, 1)));
        pr(name, tm, it, numel(lam), err, res, ok);
    end
    function one_eig(name, tm, it, lam, v, ok, target)
        pr(name, tm, it, 1, abs(lam - target), norm(A*v - lam*v)/norm(v), ok);
    end
end

function pr(name, tm, it, ne, err, res, ok)
if ok, st = 'converged'; else, st = 'max iterations reached'; end
fprintf('%-24s %9.4f %7d %8d %12.3e %12.3e  %s\n', name, tm, it, ne, err, res, st);
end
