% Problem 1 (v): A = sprand(n,n,0.02); A = A + A'; A = A + (n+1)*speye(n), n = 100
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 100;
A = sprand(n, n, 0.02); A = A + A'; A = A + (n+1)*speye(n);
run_linear_solvers(A, 'Problem 1 (v): A = sprand + sprand'' + (n+1)I, n = 100');
