% Problem 1 (iv): A = tridiag(-1, 2, -1), n = 200
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 200;
A = spdiags([-ones(n,1) 2*ones(n,1) -ones(n,1)], -1:1, n, n);

run_linear_solvers(A, 'Problem 1 (iv): A = tridiag(-1, 2, -1), n = 200', false);
