function x = solve_qr(A, b)
% SOLVE_QR  Solve Ax = b with the QR decomposition.
%
% A = QR with Q orthogonal (Q'Q = I) and R upper triangular,
% so Ax = b becomes Rx = Q'b.

[Q, R] = qr(full(A), 0);
x = R \ (Q' * b);
end
