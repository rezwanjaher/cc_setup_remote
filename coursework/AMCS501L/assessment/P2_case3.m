% Problem 2 (iii): A = sprand(n,n,0.02); A = A + A'   (n = 100)
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 100;
A = sprand(n, n, 0.02);
A = A + A';

run_hessenberg(A, 'Problem 2 (iii): A = sprand + sprand''');
