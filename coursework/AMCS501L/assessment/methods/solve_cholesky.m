function [x, ok] = solve_cholesky(A, b)
% SOLVE_CHOLESKY  Cholesky for symmetric positive definite A:
% A = R'R, R'y = b, Rx = y.  ok = false if A is not SPD.
A = full(A); x = NaN(size(A,1),1); ok = false;
if ~isequal(A, A'), return; end            % not symmetric
[R, p] = chol(A);
if p > 0, return; end                       % not positive definite
x = R \ (R' \ b); ok = true;
end
