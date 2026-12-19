% Problem 2 (iv): A = randi(n,n); A = A*A'   (n = 100)
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 100;
A = randi(n, n); A = A*A';
run_hessenberg(A, 'Problem 2 (iv): A = randi(n,n); A = A*A''');
