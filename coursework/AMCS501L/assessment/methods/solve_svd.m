function x = solve_svd(A, b)
% SOLVE_SVD  Solve Ax = b with the singular value decomposition.
%
% A = U*S*V', so x = V * S^(-1) * U'*b.
% S is diagonal, so S^(-1) just divides by each singular value.

[U, S, V] = svd(full(A), 'econ');
s = diag(S);              % singular values
c = U' * b;
x = V * (c ./ s);
end
