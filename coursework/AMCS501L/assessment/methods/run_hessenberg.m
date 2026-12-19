function run_hessenberg(A, label)
% RUN_HESSENBERG  Problem 2 driver. With a random unit vector b, compute the
% Hessenberg matrix of A by Householder reflections, Arnoldi and (for
% symmetric A) Lanczos, with breakdown tolerance 1e-8, and verify
% A*V_k = V_k*H_k and V_k'*V_k = I.
tol = 1e-8;
A = full(A); n = size(A,1);
b = randn(n,1); b = b / norm(b);                 % ||b||_2 = 1
sym = isequal(A, A');
fprintf('\n==============================================================\n');
fprintf('%s   (n = %d, symmetric = %d)\n', label, n, sym);
fprintf('k = number of steps; break = 1 if h_{k+1,k} fell below the tolerance (then A*V_k = V_k*H_k holds exactly).\n');
fprintf('H~ = the (k+1) x k Hessenberg matrix, so A*V_k = V_{k+1}*H~ holds at every step.\n');
fprintf('Breakdown test: h_{k+1,k} < %.0e * ||A||_1\n', tol);
fprintf('Residuals are relative: divided by ||A||_2 = %.3e\n', norm(A));
fprintf('%-24s %9s %5s %6s %13s %13s %13s\n', 'Method', 'time (s)', 'k', 'break', ...
        '||AVk-VkHk||', '||AVk-V H~||', '||Vk''Vk-I||');

t = tic; [H, Q] = householder_hess(A); tm = toc(t);
nA = norm(A);
pr('Householder', tm, n, 0, norm(A*Q - Q*H)/nA, NaN, norm(Q'*Q - eye(n)));
fprintf('%-24s H upper Hessenberg: max|H(i,j)|, i > j+1 = %.1e\n', '', max(max(abs(tril(H,-2)))));

t = tic; [V, Ht, k, br] = arnoldi_iter(A, b, n, tol); tm = toc(t);
report('Arnoldi', tm, V, Ht, k, br);

if sym
    t = tic; [V, T, k, br] = lanczos_iter(A, b, n, tol, false); tm = toc(t);
    report('Lanczos', tm, V, T, k, br);
    t = tic; [V, T, k, br] = lanczos_iter(A, b, n, tol, true); tm = toc(t);
    report('Lanczos (full reorth.)', tm, V, T, k, br);
else
    fprintf('%-24s A is not symmetric: Lanczos does not apply.\n', 'Lanczos');
end

    function report(name, tm, V, Ht, k, br)
        Vk = V(:,1:k); Hk = Ht(1:k,1:k);
        e1 = norm(A*Vk - Vk*Hk)/nA;               % = h_{k+1,k}/||A|| unless breakdown
        if br, e2 = e1; else, e2 = norm(A*Vk - V*Ht)/nA; end
        pr(name, tm, k, br, e1, e2, norm(Vk'*Vk - eye(k)));
    end
end

function pr(name, tm, k, br, e1, e2, e3)
if isnan(e2), s2 = sprintf('%13s', '-'); else, s2 = sprintf('%13.3e', e2); end
fprintf('%-24s %9.4f %5d %6d %13.3e %s %13.3e\n', name, tm, k, br, e1, s2, e3);
end
