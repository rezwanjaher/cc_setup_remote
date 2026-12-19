function run_linear_solvers(A, label, cgOnly)
% RUN_LINEAR_SOLVERS  Problem 1 driver. For x_exact = floor(3*rand(n,1)) and
% x_exact = ones(n,1), set b = A*x_exact and apply GE, LU, QR, SVD,
% Cholesky, Jacobi, Gauss-Seidel, GMRES and CG on A'Ax = A'b.
% Prints cond_inf(A) and a table of runtime, iterations and accuracy.
if nargin < 3, cgOnly = false; end
tol = 1e-8;                       % iterative methods: ||b - Ax||/||b|| < tol
[m, n] = size(A);
fprintf('\n==============================================================\n');
fprintf('%s   (%d x %d)\n', label, m, n);
if m == n
    fprintf('cond_inf(A) = %.4e\n', cond(full(A), inf));
else
    fprintf('A is not square: cond_inf(A) is undefined.\n');
    fprintf('cond_2(A) = %.4e,  cond_inf(A''A) = %.4e\n', cond(full(A)), cond(full(A'*A), inf));
end
xnames = {'x_exact = floor(3*rand(n,1))', 'x_exact = ones(n,1)'};
for c = 1:2
    if c == 1, xe = floor(3*rand(n,1)); else, xe = ones(n,1); end
    b = A*xe;
    fprintf('\n%s\n', xnames{c});
    fprintf('%-14s %10s %7s %12s %12s  %s\n', 'Method', 'time (s)', 'iters', 'rel. error', 'rel. resid', 'status');
    x0 = zeros(n,1);
    if ~cgOnly
        t = tic; x = gauss_elim(A, b);  row('Gauss elim', toc(t), NaN, x, 'direct');
        t = tic; x = solve_lu(A, b);    row('LU', toc(t), NaN, x, 'direct');
        t = tic; x = solve_qr(A, b);    row('QR', toc(t), NaN, x, 'direct');
        t = tic; x = solve_svd(A, b);   row('SVD', toc(t), NaN, x, 'direct');
        t = tic; [x, ok] = solve_cholesky(A, b);
        if ok, row('Cholesky', toc(t), NaN, x, 'direct');
        else,  fprintf('%-14s %10s %7s %12s %12s  %s\n', 'Cholesky', '-', '-', '-', '-', 'A is not SPD: not applicable'); end
        t = tic; [x, it, fl] = jacobi_solve(A, b, x0, tol, 10000);       row('Jacobi', toc(t), it, x, status(fl));
        t = tic; [x, it, fl] = gauss_seidel_solve(A, b, x0, tol, 10000); row('Gauss-Seidel', toc(t), it, x, status(fl));
        t = tic; [x, it, fl] = gmres_solve(A, b, x0, tol, n);            row('GMRES', toc(t), it, x, status(fl));
    end
    M = A'*A; f = A'*b;
    t = tic; [x, it, fl] = cg_solve(M, f, x0, tol, max(10*n, 1000));     row('CG on A''A', toc(t), it, x, status(fl));
end

    function row(name, tm, it, x, st)
        err = norm(x - xe) / max(norm(xe), eps);
        res = norm(A*x - b) / max(norm(b), eps);
        if isnan(it), its = '-'; else, its = sprintf('%d', it); end
        fprintf('%-14s %10.4f %7s %12.3e %12.3e  %s\n', name, tm, its, err, res, st);
    end
end

function s = status(flag)
switch flag
    case 0, s = 'converged';
    case 1, s = 'max iterations reached';
    case 2, s = 'diverged';
    case 3, s = 'zero on diagonal: not applicable';
end
end
