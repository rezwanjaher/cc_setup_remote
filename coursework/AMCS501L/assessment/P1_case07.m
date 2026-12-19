% Problem 1 (vii): A = gallery('poisson', n), n = 20 (A is 400 x 400)
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 20;
A = gallery('poisson', n);

run_linear_solvers(A, 'Problem 1 (vii): A = gallery(''poisson'', 20)', false);
