# AMCS 501L assessment: MATLAB code

Open MATLAB in this folder (the one that holds `methods/`) and run any master file. Each master adds `methods/` to the path with `addpath('methods')`.

The code is written for beginners: one step per line, a comment on each step, and loops that follow the formulas in the notes.

| Master file | What it runs |
|---|---|
| `P1_case01.m` ... `P1_case10.m` | Problem 1, matrices (i)-(x): linear solvers |
| `P2_case1.m` ... `P2_case4.m` | Problem 2, matrices (i)-(iv): Hessenberg matrix |
| `P3_case1.m` ... `P3_case3.m` | Problem 3, matrices (i)-(iii): eigenvalues |
| `P1_run_all.m`, `P2_run_all.m`, `P3_run_all.m` | all cases of one problem |

## methods/

- Problem 1: `gauss_elim`, `solve_lu`, `solve_qr`, `solve_svd`, `solve_cholesky`, `jacobi_solve`, `gauss_seidel_solve`, `gmres_solve`, `cg_solve` (driver: `run_linear_solvers`, table row: `print_row`)
- Problem 2: `householder_hess`, `arnoldi_iter`, `lanczos_iter` (driver: `run_hessenberg`, table row: `print_hess_row`)
- Problem 3: `qr_unshifted`, `qr_shifted`, `power_iteration`, `inverse_iteration`, plus `arnoldi_iter` and `lanczos_iter` (driver: `run_eigen`, helpers: `eig_error`, `eigvec_residual`, `print_eig_row`)

## Choices

- `rng(2026)` in every master, so results repeat.
- Problem 1: both `x_exact = floor(3*rand(n,1))` and `x_exact = ones(n,1)`. Iterative methods stop at relative residual `1e-8`. Cholesky runs only when A is symmetric positive definite. Matrix (vi) is 100 x 50, so only CG on A'Ax = A'b runs and cond_inf(A) is replaced by cond_2(A) and cond_inf(A'A).
- Problem 2: n = 100 (not given). Breakdown when h_{k+1,k} < 1e-8 * ||A||_1. Lanczos runs only for symmetric A, with and without full reorthogonalization.
- Problem 3: n = 50 for (i) and (ii), N = 10 for (iii) (100 x 100). Errors are measured against the exact eigenvalue formulas. Power iteration finds the largest eigenvalue; inverse iteration finds the smallest, with the shift at the Gershgorin lower bound.
- Gaussian elimination, Jacobi and Gauss-Seidel use explicit loops, so they are slower than vectorised code (about 25-35 s for Jacobi and Gauss-Seidel on (iv) in Octave).
- The unshifted QR algorithm is slow on purpose (it shows why shifts matter): about 80 s for (iii) in Octave, less in MATLAB.

Checked in GNU Octave 8.4 before upload.
