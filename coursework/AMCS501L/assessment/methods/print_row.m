function print_row(name, time, iter, x, x_exact, A, b, status)
% PRINT_ROW  Print one row of the Problem 1 table.
% iter = NaN for direct methods (printed as '-').

rel_error = norm(x - x_exact) / norm(x_exact);
rel_resid = norm(A * x - b) / norm(b);

if isnan(iter)
    iter_text = '-';
else
    iter_text = num2str(iter);
end

fprintf('%-14s %10.4f %7s %12.3e %12.3e  %s\n', name, time, iter_text, rel_error, rel_resid, status);
end
