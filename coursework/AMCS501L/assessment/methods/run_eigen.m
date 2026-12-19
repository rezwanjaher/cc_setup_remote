function run_eigen(A, label, lam_exact)
% RUN_EIGEN  Problem 3: eigenvalues and eigenvectors of A.
%
% Methods: QR without and with shift, power iteration, inverse iteration,
% Arnoldi and Lanczos. Errors are measured against the exact eigenvalues.

A = full(A);
n = size(A, 1);
lam_exact = sort(lam_exact(:));
x0 = randn(n, 1);                    % starting vector

fprintf('\n==============================================================\n');
fprintf('%s   (n = %d)\n', label, n);
fprintf('Exact eigenvalues: min = %.10f, max = %.10f\n', lam_exact(1), lam_exact(end));
fprintf('eig. error = max |computed - exact| over the eigenvalues each method returns\n');
fprintf('vec. resid = max ||A v - lambda v|| over the returned eigenpairs\n');
fprintf('%-24s %9s %7s %8s %12s %12s  %s\n', 'Method', 'time (s)', 'iters', '# eigs', 'eig. error', 'vec. resid', 'status');

% ----- QR algorithm without shift
tic; [lam, V, it, ok] = qr_unshifted(A, 1e-12, 20000); t = toc;
print_eig_row('QR, no shift', t, it, n, eig_error(lam, lam_exact), eigvec_residual(A, lam, V), ok);

% ----- QR algorithm with Wilkinson shift
tic; [lam, V, it, ok] = qr_shifted(A, 1e-14, 10000); t = toc;
print_eig_row('QR, Wilkinson shift', t, it, n, eig_error(lam, lam_exact), eigvec_residual(A, lam, V), ok);

% ----- power iteration: largest eigenvalue
tic; [lam, v, it, ok] = power_iteration(A, x0, 1e-10, 200000); t = toc;
print_eig_row('Power iteration', t, it, 1, abs(lam - lam_exact(end)), eigvec_residual(A, lam, v), ok);

% ----- inverse iteration: smallest eigenvalue
% shift = Gershgorin lower bound = min_i ( a_ii - sum_{j ~= i} |a_ij| )
sigma = min(diag(A) - (sum(abs(A), 2) - abs(diag(A))));
tic; [lam, v, it, ok] = inverse_iteration(A, sigma, x0, 1e-10, 200000); t = toc;
name = sprintf('Inverse it. (s=%.3g)', sigma);
print_eig_row(name, t, it, 1, abs(lam - lam_exact(1)), eigvec_residual(A, lam, v), ok);

% ----- Arnoldi: eigenvalues of H_k (Ritz values), vectors V_k*y (Ritz vectors)
tic;
[V, H, k] = arnoldi_iter(A, x0, n, 1e-8);
[Y, D] = eig(H(1:k, 1:k));
t = toc;
lam = diag(D);
print_eig_row('Arnoldi', t, k, k, eig_error(lam, lam_exact), eigvec_residual(A, lam, V(:, 1:k) * Y), true);

% ----- Lanczos without reorthogonalization
tic;
[V, T, k] = lanczos_iter(A, x0, n, 1e-8, false);
[Y, D] = eig(T(1:k, 1:k));
t = toc;
lam = diag(D);
print_eig_row('Lanczos', t, k, k, eig_error(lam, lam_exact), eigvec_residual(A, lam, V(:, 1:k) * Y), true);

% ----- Lanczos with full reorthogonalization
tic;
[V, T, k] = lanczos_iter(A, x0, n, 1e-8, true);
[Y, D] = eig(T(1:k, 1:k));
t = toc;
lam = diag(D);
print_eig_row('Lanczos (full reorth.)', t, k, k, eig_error(lam, lam_exact), eigvec_residual(A, lam, V(:, 1:k) * Y), true);
end
