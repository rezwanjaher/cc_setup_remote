function x = solve_qr(A, b)
% SOLVE_QR  QR decomposition: A = QR, Rx = Q'b.
[Q, R] = qr(full(A), 0);
x = R \ (Q'*b);
end
