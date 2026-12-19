% Problem 2 (iv): A = randi(n,n); A = A*A'   (n = 100)
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 100;
A = randi(n, n);
A = A * A';

run_hessenberg(A, 'Problem 2 (iv): A = randi(n,n); A = A*A''');
