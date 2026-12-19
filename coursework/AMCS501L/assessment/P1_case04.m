% Problem 1 (iv): A = spdiags([-ones 2*ones -ones], -1:1, n, n), n = 200
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 200;
A = spdiags([-ones(n,1) 2*ones(n,1) -ones(n,1)], -1:1, n, n);
run_linear_solvers(A, 'Problem 1 (iv): A = tridiag(-1, 2, -1), n = 200');
