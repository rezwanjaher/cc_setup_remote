function run_hessenberg(A, label)
% RUN_HESSENBERG  Problem 2: Hessenberg matrix by Householder, Arnoldi and Lanczos.
%
% b is a random unit vector (||b|| = 1), breakdown tolerance 1e-8.
% We check A*V_k = V_k*H_k and V_k'*V_k = I.
% Residuals are divided by ||A||, so matrices of different size can be compared.

tol = 1e-8;
A = full(A);
n = size(A, 1);
b = randn(n, 1);
b = b / norm(b);                     % ||b||_2 = 1
is_sym = isequal(A, A');
nA = norm(A);

fprintf('\n==============================================================\n');
fprintf('%s   (n = %d, symmetric = %d)\n', label, n, is_sym);
fprintf('k = number of steps; break = 1 if h_{k+1,k} fell below the tolerance (then A*V_k = V_k*H_k holds exactly).\n');
fprintf('H~ = the (k+1) x k Hessenberg matrix, so A*V_k = V_{k+1}*H~ holds at every step.\n');
fprintf('Breakdown test: h_{k+1,k} < %.0e * ||A||_1\n', tol);
fprintf('Residuals are relative: divided by ||A||_2 = %.3e\n', nA);
fprintf('%-24s %9s %5s %6s %13s %13s %13s\n', 'Method', 'time (s)', 'k', 'break', ...
        '||AVk-VkHk||', '||AVk-V H~||', '||Vk''Vk-I||');

% ----- Householder: A*Q = Q*H with V = Q (k = n)
tic; [H, Q] = householder_hess(A); t = toc;
e1 = norm(A * Q - Q * H) / nA;
e3 = norm(Q' * Q - eye(n));
print_hess_row('Householder', t, n, 0, e1, NaN, e3);
fprintf('%-24s H upper Hessenberg: max|H(i,j)|, i > j+1 = %.1e\n', '', max(max(abs(tril(H, -2)))));

% ----- Arnoldi
tic; [V, Ht, k, br] = arnoldi_iter(A, b, n, tol); t = toc;
Vk = V(:, 1:k);
Hk = Ht(1:k, 1:k);
e1 = norm(A * Vk - Vk * Hk) / nA;
e2 = norm(A * Vk - V * Ht) / nA;
e3 = norm(Vk' * Vk - eye(k));
print_hess_row('Arnoldi', t, k, br, e1, e2, e3);

% ----- Lanczos (only for symmetric A)
if ~is_sym
    fprintf('%-24s A is not symmetric: Lanczos does not apply.\n', 'Lanczos');
    return;
end

tic; [V, T, k, br] = lanczos_iter(A, b, n, tol, false); t = toc;
Vk = V(:, 1:k);
Tk = T(1:k, 1:k);
e1 = norm(A * Vk - Vk * Tk) / nA;
e2 = norm(A * Vk - V * T) / nA;
e3 = norm(Vk' * Vk - eye(k));
print_hess_row('Lanczos', t, k, br, e1, e2, e3);

tic; [V, T, k, br] = lanczos_iter(A, b, n, tol, true); t = toc;
Vk = V(:, 1:k);
Tk = T(1:k, 1:k);
e1 = norm(A * Vk - Vk * Tk) / nA;
e2 = norm(A * Vk - V * T) / nA;
e3 = norm(Vk' * Vk - eye(k));
print_hess_row('Lanczos (full reorth.)', t, k, br, e1, e2, e3);
end
