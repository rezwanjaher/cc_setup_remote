% Problem 1 (ii): A = hilb(n), n = 10
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 10;
A = hilb(n);

run_linear_solvers(A, 'Problem 1 (ii): A = hilb(n), n = 10', false);
