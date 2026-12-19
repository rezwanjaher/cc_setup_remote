% Problem 2 (ii): A = spdiags([ones ones ones], -1:1, n, n)   (n = 100)
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 100;
A = spdiags([ones(n,1) ones(n,1) ones(n,1)], -1:1, n, n);
run_hessenberg(A, 'Problem 2 (ii): A = tridiag(1, 1, 1)');
