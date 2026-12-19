function print_hess_row(name, time, k, breakdown, err1, err2, err3)
% PRINT_HESS_ROW  Print one row of the Problem 2 table.
% err2 = NaN is printed as '-'.

if isnan(err2)
    err2_text = sprintf('%13s', '-');
else
    err2_text = sprintf('%13.3e', err2);
end
fprintf('%-24s %9.4f %5d %6d %13.3e %s %13.3e\n', name, time, k, breakdown, err1, err2_text, err3);
end
