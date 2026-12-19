function err = eig_error(lam, lam_exact)
% EIG_ERROR  Largest error of the computed eigenvalues.
%
% If all n eigenvalues were computed, compare them in sorted order.
% If fewer were computed (Arnoldi/Lanczos breakdown), compare each one
% with the nearest exact eigenvalue.

lam = sort(real(lam(:)));
lam_exact = sort(lam_exact(:));

if length(lam) == length(lam_exact)
    err = max(abs(lam - lam_exact));
else
    err = 0;
    for i = 1:length(lam)
        err = max(err, min(abs(lam(i) - lam_exact)));
    end
end
end
