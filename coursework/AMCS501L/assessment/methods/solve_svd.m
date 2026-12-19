function x = solve_svd(A, b)
% SOLVE_SVD  SVD: A = U*S*V', x = V * S^{-1} * U'b.
[U, S, V] = svd(full(A), 'econ');
x = V * ((U'*b) ./ diag(S));
end
