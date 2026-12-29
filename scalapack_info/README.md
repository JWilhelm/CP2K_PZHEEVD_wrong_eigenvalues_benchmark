# ScaLAPACK loses the error of DLAED4

Current ScaLAPACK (22 November 2026) without ("before") and with `fix.patch` ("after"), current LAPACK (25 December 2026, `MAXIT = 30` in DLAED4), reference BLAS, gfortran 13.2, OpenMPI 4.1.6.

- `test_info.f90`: calls PZHEEVD, PCHEEVD, PDSYEVD and PSSYEVD and prints the smallest and largest INFO of all processes, the number of failed calls of DLAED4/SLAED4 and the largest eigenvalue error compared to PZHEEV, PCHEEV, PDSYEV and PSSYEV (relative to the largest eigenvalue).
- `fail_laed4.c`: linked with `-Wl,--wrap=dlaed4_,--wrap=slaed4_`. Call number `FAIL_CALL` of DLAED4/SLAED4 on process `FAIL_RANK` returns a wrong result and INFO = 1.

Outputs (`outputs/`):

- `Kr_1_process_*.txt`: PZHEEVD for the 24 matrices in `../matrix/Kr/` on one process. DLAED4 fails for 16 of them.
- `artificial_failure_*.txt`: random matrices on 1, 2 and 4 processes, without failure and with a failure on the first or last process. For N = 60, NB = 64 on 4 processes the eigenvalue error is large before and after, also without a failure, because the eigenvalues are only computed on one process if N <= NB.
- `x?sep_*.txt`: the tests of ScaLAPACK for the symmetric eigenvalue problem on 4 processes.
