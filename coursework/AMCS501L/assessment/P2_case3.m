% Problem 2 (iii): A = sprand(n,n,0.02); A = A + A'   (n = 100)
addpath(fullfile(fileparts(mfilename('fullpath')), 'methods'));
rng(2026); n = 100;
A = sprand(n, n, 0.02); A = A + A';
run_hessenberg(A, 'Problem 2 (iii): A = sprand + sprand''');
