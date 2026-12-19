% Problem 1 (vi): A = rand(2*n,n), n = 50. Only CG (on A'Ax = A'b).
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 50;
A = rand(2*n, n);

run_linear_solvers(A, 'Problem 1 (vi): A = rand(2n,n), n = 50 (CG only)', true);
