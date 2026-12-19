% Problem 1 (viii): A = triu(rand(n,n)), n = 50
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 50;
A = triu(rand(n, n));

run_linear_solvers(A, 'Problem 1 (viii): A = triu(rand(n,n)), n = 50', false);
