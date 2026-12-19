function x = gauss_elim(A, b)
% GAUSS_ELIM  Solve Ax = b by Gaussian elimination with partial pivoting.
%
% Input:  A (n x n matrix), b (n x 1 vector)
% Output: x (n x 1 solution vector)

A = full(A);             % work with an ordinary (full) matrix
n = size(A, 1);
Ab = [A b];              % augmented matrix [A | b]

% Forward elimination: make the matrix upper triangular
for k = 1:n-1
    % Step 1: partial pivoting. Find the row with the largest |entry| in column k.
    [~, p] = max(abs(Ab(k:n, k)));
    p = p + k - 1;                     % row number in the full matrix

    % Step 2: swap row k and row p
    if p ~= k
        temp = Ab(k, :);
        Ab(k, :) = Ab(p, :);
        Ab(p, :) = temp;
    end

    % Step 3: eliminate the entries below the pivot
    for i = k+1:n
        m = Ab(i, k) / Ab(k, k);           % multiplier
        Ab(i, :) = Ab(i, :) - m * Ab(k, :);
    end
end

% Back substitution: solve the upper triangular system
x = zeros(n, 1);
for i = n:-1:1
    s = Ab(i, n+1);
    for j = i+1:n
        s = s - Ab(i, j) * x(j);
    end
    x(i) = s / Ab(i, i);
end
end
