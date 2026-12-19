function x = solve_lu(A, b)
% SOLVE_LU  LU decomposition with partial pivoting: PA = LU, Ly = Pb, Ux = y.
[L, U, P] = lu(full(A));
x = U \ (L \ (P*b));
end
