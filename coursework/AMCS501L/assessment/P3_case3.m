% Problem 3 (iii): A = gallery('poisson', N), symmetric positive definite
% (N = 10 chosen, so A is 100 x 100)
% Exact eigenvalues: 4 - 2cos(j*pi/(N+1)) - 2cos(k*pi/(N+1)), j, k = 1..N
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); N = 10;
A = gallery('poisson', N);
[J, K] = meshgrid(1:N, 1:N);
lam_exact = 4 - 2*cos(J(:)*pi/(N+1)) - 2*cos(K(:)*pi/(N+1));
run_eigen(A, 'Problem 3 (iii): A = gallery(''poisson'', 10)', lam_exact);
