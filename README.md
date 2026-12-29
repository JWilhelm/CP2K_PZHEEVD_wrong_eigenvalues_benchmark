# ScaLAPACK PZHEEVD returns wrong eigenvalues and reports success

Test cases for a CP2K pull request. CP2K diagonalizes complex matrices, for example the Kohn-Sham matrix at a k-point, with PZHEEVD (`cp_cfm_heevd` in `src/fm/cp_cfm_diag.F`). In rare cases, PZHEEVD returns wrong eigenvalues and eigenvectors with `info = 0`: an iteration in the LAPACK routine DLAED4 does not converge ([Reference-LAPACK issue 1166](https://github.com/Reference-LAPACK/lapack/issues/1166)), and ScaLAPACK does not pass on this error. With the pull request, CP2K checks the eigenvalues and eigenvectors and repeats the diagonalization with PZHEEV if they are wrong.

![Eigenvalues, run time and memory](figure/wrong_eigenvalues.png)

(a) Lowest 100 of the 2660 eigenvalues of the Dirac matrix that the relativistic X2C method diagonalizes for ReO₃ at one k-point. The eigenvalues reach -93 MeV because of the very steep basis functions; the wrong ones are within 34 eV of zero. (b) Run time and (c) peak memory of a calculation in which PZHEEVD does not fail: ReO₃, PBE, all electrons, 2x2x2 k-points, 6 SCF steps, 4 MPI ranks with 2 OpenMP threads each, mean of four runs. With one MPI rank per k-point, CP2K uses LAPACK here, which reports the error, and the check is not needed.

All runs: CP2K master of 29 December 2026 without and with `pull_request.diff`, OpenBLAS 0.3.30, ScaLAPACK 2.2.2, AMD EPYC (Zen 5).

## Saved matrices

- `matrix/ReO3_matrix.bin.gz`: the matrix of the figure (2660 x 2660). Format: three 4-byte integers (the last two are the numbers of rows and columns), then the elements as complex numbers with 2 x 8 bytes.
- `matrix/Kr/`: 24 matrices (153 x 153) of an all-electron GW calculation of Kr, for which the LAPACK routine ZHEEVD stopped with `info = 192`. Format: number of rows as 8-byte integer, then the elements.

`scripts/diagonalize_saved_matrices.F` calls `cp_cfm_heevd` of CP2K with one MPI rank for every matrix and for 19 copies of it, in which every element is changed by a random relative amount of up to 5e-16. A result counts as wrong if an eigenvalue differs from that of LAPACK ZHEEV by more than 1e-10 of the largest eigenvalue.

| Wrong results | Current CP2K master | Pull request |
|---|---|---|
| ReO₃, 1 matrix x 20 copies | 3 of 20 | 0 of 20 |
| Kr, 24 matrices x 20 copies | 480 of 480 | 0 of 480 |

The largest error with the pull request is 8e-15. Outputs: `outputs/saved_matrices/`.

`outputs/pzheevd_without_cp2k/`: the same matrices with PZHEEVD alone (`scripts/pzheevd_without_cp2k.f90`), with 1, 2 and 4 MPI ranks and block sizes `nb`. In every wrong result of the ReO₃ matrix exactly one call of DLAED4 failed. No wrong result was found with 2 or 4 ranks for these matrices.

## Two calculations that aborted

ReO₃ (aug-TZVP-MOLOPT-ae-tier-2) and PtSb₂ (aug-DZVP-MOLOPT-ae-tier-1), PBE, all electrons, X2C. These are the 2 of 1926 calculations of a basis set test that aborted, with "X2C: large components are linearly dependent". They need [cp2k/cp2k#7509](https://github.com/cp2k/cp2k/pull/7509), in which the X2C matrices at the k-points are diagonalized with `cp_cfm_heevd`. `outputs/aborted_runs/before` is that code alone, `after` is that code with this change: both calculations converge. The files `*.dlaed4.log` give the number of calls of DLAED4 and of failed calls for each of the four MPI ranks: one failed call in each calculation. The band energies of the two calculations (8 highest occupied and 4 lowest empty bands) differ from those of a quadruple-zeta basis set by 1.1 meV (ReO₃) and 7.5 meV (PtSb₂) on average, as expected for these basis sets.

## Failure on several MPI ranks

`outputs/unit_test/`: the unit test `cp_cfm_diag_unittest` of CP2K while a library (`scripts/inject_dlaed4_failure.c`) makes call number 1, 20 or 60 of DLAED4 fail. File names: `<build>.<MPI ranks>.<number of the failed call>`. Current CP2K master: the test stops with wrong results in 9 of 9 runs (1, 2 and 4 ranks); pull request: right in 12 of 12 runs (1, 2, 4 and 6 ranks).
