% Problem 1 (i): A = randi(n,n), n = 500
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 500;
A = randi(n, n);

run_linear_solvers(A, 'Problem 1 (i): A = randi(n,n), n = 500', false);
