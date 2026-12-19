% Problem 3 (iii): A = gallery('poisson', N), symmetric positive definite
% (N = 10 chosen, so A is 100 x 100)
% Exact eigenvalues: 4 - 2cos(j*pi/(N+1)) - 2cos(k*pi/(N+1)), j, k = 1..N
% Run this file from the 'assessment' folder (the folder that holds 'methods').
addpath('methods');

rng(2026);
N = 10;
A = gallery('poisson', N);
lam_exact = zeros(N*N, 1);
idx = 0;
for j = 1:N
    for k = 1:N
        idx = idx + 1;
        lam_exact(idx) = 4 - 2 * cos(j * pi / (N+1)) - 2 * cos(k * pi / (N+1));
    end
end

run_eigen(A, 'Problem 3 (iii): A = gallery(''poisson'', 10)', lam_exact);
