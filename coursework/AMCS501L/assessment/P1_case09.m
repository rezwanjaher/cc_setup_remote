% Problem 1 (ix): A = tril(rand(n,n)), n = 50
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 50;
A = tril(rand(n, n));
run_linear_solvers(A, 'Problem 1 (ix): A = tril(rand(n,n)), n = 50');
