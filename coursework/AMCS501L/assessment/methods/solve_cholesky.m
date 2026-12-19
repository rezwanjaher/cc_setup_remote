function [x, ok] = solve_cholesky(A, b)
% SOLVE_CHOLESKY  Solve Ax = b with the Cholesky decomposition.
%
% Works only when A is symmetric positive definite (SPD).
% A = R'R with R upper triangular, so
%   Step 1: solve R'y = b
%   Step 2: solve Rx = y
% ok = false means A is not SPD, so the method does not apply.

A = full(A);
n = size(A, 1);
x = NaN(n, 1);
ok = false;

if ~isequal(A, A')        % not symmetric
    return;
end

[R, p] = chol(A);         % p > 0 means A is not positive definite
if p > 0
    return;
end

y = R' \ b;
x = R \ y;
ok = true;
end
