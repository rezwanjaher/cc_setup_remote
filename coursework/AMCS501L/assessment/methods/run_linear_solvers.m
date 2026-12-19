function run_linear_solvers(A, label, cg_only)
% RUN_LINEAR_SOLVERS  Problem 1: solve Ax = b with every method and print a table.
%
% For x_exact = floor(3*rand(n,1)) and x_exact = ones(n,1), set b = A*x_exact
% and apply GE, LU, QR, SVD, Cholesky, Jacobi, Gauss-Seidel, GMRES and
% CG on A'Ax = A'b. cg_only = true runs only CG (for the rectangular matrix).

tol = 1e-8;                 % tolerance for the iterative methods
[m, n] = size(A);

fprintf('\n==============================================================\n');
fprintf('%s   (%d x %d)\n', label, m, n);
if m == n
    fprintf('cond_inf(A) = %.4e\n', cond(full(A), inf));
else
    fprintf('A is not square: cond_inf(A) is undefined.\n');
    fprintf('cond_2(A) = %.4e,  cond_inf(A''A) = %.4e\n', cond(full(A)), cond(full(A' * A), inf));
end

for c = 1:2
    % ----- the exact solution and the right-hand side
    if c == 1
        x_exact = floor(3 * rand(n, 1));
        fprintf('\nx_exact = floor(3*rand(n,1))\n');
    else
        x_exact = ones(n, 1);
        fprintf('\nx_exact = ones(n,1)\n');
    end
    b = A * x_exact;
    x0 = zeros(n, 1);       % initial guess for the iterative methods

    fprintf('%-14s %10s %7s %12s %12s  %s\n', 'Method', 'time (s)', 'iters', 'rel. error', 'rel. resid', 'status');

    if ~cg_only
        % ----- direct methods
        tic; x = gauss_elim(A, b); t = toc;
        print_row('Gauss elim', t, NaN, x, x_exact, A, b, 'direct');

        tic; x = solve_lu(A, b); t = toc;
        print_row('LU', t, NaN, x, x_exact, A, b, 'direct');

        tic; x = solve_qr(A, b); t = toc;
        print_row('QR', t, NaN, x, x_exact, A, b, 'direct');

        tic; x = solve_svd(A, b); t = toc;
        print_row('SVD', t, NaN, x, x_exact, A, b, 'direct');

        tic; [x, ok] = solve_cholesky(A, b); t = toc;
        if ok
            print_row('Cholesky', t, NaN, x, x_exact, A, b, 'direct');
        else
            fprintf('%-14s %10s %7s %12s %12s  %s\n', 'Cholesky', '-', '-', '-', '-', 'A is not SPD: not applicable');
        end

        % ----- iterative methods
        tic; [x, it, st] = jacobi_solve(A, b, x0, tol, 10000); t = toc;
        print_row('Jacobi', t, it, x, x_exact, A, b, st);

        tic; [x, it, st] = gauss_seidel_solve(A, b, x0, tol, 10000); t = toc;
        print_row('Gauss-Seidel', t, it, x, x_exact, A, b, st);

        tic; [x, it, st] = gmres_solve(A, b, x0, tol, n); t = toc;
        print_row('GMRES', t, it, x, x_exact, A, b, st);
    end

    % ----- CG on the normal equations A'A x = A'b
    M = A' * A;
    f = A' * b;
    tic; [x, it, st] = cg_solve(M, f, x0, tol, max(10*n, 1000)); t = toc;
    print_row('CG on A''A', t, it, x, x_exact, A, b, st);
end
end
