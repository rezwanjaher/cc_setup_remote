% Problem 3 (i): A = spdiags([-ones 2*ones -ones], -1:1, n, n)   (n = 50 chosen; not given)
% Exact eigenvalues: 2 - 2cos(k*pi/(n+1)), k = 1..n
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 50;
A = spdiags([-ones(n,1) 2*ones(n,1) -ones(n,1)], -1:1, n, n);
lam_exact = 2 - 2*cos((1:n)'*pi/(n+1));
run_eigen(A, 'Problem 3 (i): A = tridiag(-1, 2, -1)', lam_exact);
