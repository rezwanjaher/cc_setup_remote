% Problem 3 (ii): tridiagonal, A(i,i) = 40, A(i,i-1) = A(i-1,i) = -1   (n = 50)
% Exact eigenvalues: 40 - 2cos(k*pi/(n+1)), k = 1..n
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 50;
A = zeros(n, n);
for i = 1:n
    A(i,i) = 40;
    if i > 1
        A(i,i-1) = -1; A(i-1,i) = -1;
    end
end
lam_exact = 40 - 2*cos((1:n)'*pi/(n+1));
run_eigen(A, 'Problem 3 (ii): A = tridiag(-1, 40, -1)', lam_exact);
