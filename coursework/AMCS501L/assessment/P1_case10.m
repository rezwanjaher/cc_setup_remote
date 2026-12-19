% Problem 1 (x): A(i,i) = 20, A(i,i-1) = A(i-1,i) = -1, n = 1000
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
n = 1000;
A = zeros(n, n);
for i = 1:n
    A(i, i) = 20;
    if i > 1
        A(i, i-1) = -1;
        A(i-1, i) = -1;
    end
end

run_linear_solvers(A, 'Problem 1 (x): tridiag(-1, 20, -1), n = 1000', false);
