% Problem 2 (i): A = 0.1*randi(n,n)   (n = 100 chosen; not given)
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 100;
A = 0.1 * randi(n, n);

run_hessenberg(A, 'Problem 2 (i): A = 0.1*randi(n,n)');
