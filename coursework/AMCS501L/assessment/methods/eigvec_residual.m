function res = eigvec_residual(A, lam, V)
% EIGVEC_RESIDUAL  Largest ||A*v - lambda*v|| / ||v|| over the computed pairs.

res = 0;
for i = 1:length(lam)
    v = V(:, i);
    r = norm(A * v - lam(i) * v) / norm(v);
    res = max(res, r);
end
end
