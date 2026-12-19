function x = gauss_elim(A, b)
% GAUSS_ELIM  Solve Ax = b by Gaussian elimination with partial pivoting
% and back substitution.
A = full(A); n = size(A,1);
Ab = [A b];
for k = 1:n-1
    [~, p] = max(abs(Ab(k:n,k)));  p = p + k - 1;
    if p ~= k, Ab([k p],:) = Ab([p k],:); end
    m = Ab(k+1:n,k) / Ab(k,k);
    Ab(k+1:n,k:end) = Ab(k+1:n,k:end) - m*Ab(k,k:end);
end
x = zeros(n,1);
for i = n:-1:1
    x(i) = (Ab(i,end) - Ab(i,i+1:n)*x(i+1:n)) / Ab(i,i);
end
end
