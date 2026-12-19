function x = solve_lu(A, b)
% SOLVE_LU  Solve Ax = b with the LU decomposition.
%
% PA = LU, so Ax = b becomes L(Ux) = Pb.
%   Step 1: solve Ly = Pb  (forward substitution)
%   Step 2: solve Ux = y   (back substitution)

[L, U, P] = lu(full(A));
y = L \ (P * b);
x = U \ y;
end
