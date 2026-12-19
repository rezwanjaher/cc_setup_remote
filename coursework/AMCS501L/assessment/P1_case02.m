% Problem 1 (ii): A = hilb(n), n = 10
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 10;
A = hilb(n);
run_linear_solvers(A, 'Problem 1 (ii): A = hilb(n), n = 10');
