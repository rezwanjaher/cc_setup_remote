function print_eig_row(name, time, iter, num_eigs, err, res, converged)
% PRINT_EIG_ROW  Print one row of the Problem 3 table.

if converged
    status = 'converged';
else
    status = 'max iterations reached';
end
fprintf('%-24s %9.4f %7d %8d %12.3e %12.3e  %s\n', name, time, iter, num_eigs, err, res, status);
end
