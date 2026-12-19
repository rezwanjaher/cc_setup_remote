% Problem 1 (iii): A = floor(10*rand(n)), n = 500
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 500;
A = floor(10 * rand(n));

run_linear_solvers(A, 'Problem 1 (iii): A = floor(10*rand(n)), n = 500', false);
