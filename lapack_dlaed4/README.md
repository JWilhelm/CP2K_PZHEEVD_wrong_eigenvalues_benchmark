# DLAED4 needs more than 30 iterations

- `test_dlaed4.f90`: one secular equation (N = 37, I = 34) for which DLAED4 returns `INFO = 1`.
- `test_zheevd.f90`: diagonalizes the 24 matrices in `../matrix/Kr/` with ZHEEVD and ZHEEV (`./test_zheevd ../matrix/Kr/*.bin`).
- `output.txt`: output of both programs with the current LAPACK master (25 December 2026), reference BLAS and gfortran 14.3, first unchanged (`MAXIT = 30`), then with `MAXIT = 100` in `SRC/dlaed4.f`. The number at the start of each ZHEEVD line is the number of matrices with this result.
- `dlaed4_iterations.txt`: iterations of the equation in `test_dlaed4.f90` with a larger `MAXIT`. Columns: iteration, W, EPS*ERRETM, TAU, last step ETA, lower and upper bound.
- `random_equations.f90`, `random_equations.txt`: number of iterations for 44 million random secular equations. The program needs a DLAED4 with `MAXIT = 400` that writes the number of iterations to the common block `itcnt`: `dlaed4_count.f`.
