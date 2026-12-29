! CP2K's cp_cfm_heevd for copies of a saved Hermitian matrix with random relative changes of 1.0E-15 (first copy: unchanged).
! Prints per copy the largest error of the eigenvalues against LAPACK ZHEEV, divided by the largest eigenvalue.
! diagonalize_saved_matrices <file> <copies> [<file for the eigenvalues of the first wrong copy>] [<first copy>]
PROGRAM diagonalize_saved_matrices
   USE cp_blacs_env, ONLY: cp_blacs_env_create, cp_blacs_env_release, cp_blacs_env_type
   USE cp_cfm_diag, ONLY: cp_cfm_heevd
   USE cp_cfm_types, ONLY: cp_cfm_create, cp_cfm_release, cp_cfm_set_submatrix, cp_cfm_type
   USE cp_fm_struct, ONLY: cp_fm_struct_create, cp_fm_struct_release, cp_fm_struct_type
   USE kinds, ONLY: dp, int_8
   USE message_passing, ONLY: mp_para_env_type, mp_world_finalize, mp_world_init
   IMPLICIT NONE
   TYPE(mp_para_env_type), POINTER :: para_env
   TYPE(cp_blacs_env_type), POINTER :: grid
   TYPE(cp_fm_struct_type), POINTER :: layout
   TYPE(cp_cfm_type) :: a, v
   COMPLEX(KIND=dp), ALLOCATABLE :: g(:, :), b(:, :), z(:, :), work(:)
   REAL(KIND=dp), ALLOCATABLE :: w(:), reference(:), rwork(:), rnd(:)
   INTEGER, ALLOCATABLE :: seed(:)
   INTEGER(KIND=int_8) :: n8
   INTEGER :: u, r, c, n, k, first, copies, j, i, info, ns
   CHARACTER(LEN=300) :: file, arg, dump
   ALLOCATE (para_env); CALL mp_world_init(para_env); NULLIFY (grid, layout)
   CALL get_command_argument(1, file); CALL get_command_argument(2, arg); READ (arg, *) copies; CALL get_command_argument(3, dump)
   CALL get_command_argument(4, arg); first = 1; IF (arg /= "") READ (arg, *) first
   OPEN (NEWUNIT=u, FILE=file, ACCESS="stream", FORM="unformatted", STATUS="old")
   IF (INDEX(file, "zheevd") > 0) THEN; READ (u) n8; n = INT(n8); ELSE; READ (u) r, c, n; END IF
   ALLOCATE (g(n, n), b(n, n), z(n, n), w(n), reference(n), rnd(n), work(66*n), rwork(3*n)); READ (u) g; CLOSE (u)
   CALL cp_blacs_env_create(grid, para_env); CALL cp_fm_struct_create(layout, nrow_global=n, ncol_global=n, context=grid)
   CALL cp_cfm_create(a, layout); CALL cp_cfm_create(v, layout); CALL RANDOM_SEED(SIZE=ns); ALLOCATE (seed(ns))
   DO k = first, copies
      seed = 1000 + k; CALL RANDOM_SEED(PUT=seed)
      DO j = 1, n
         CALL RANDOM_NUMBER(rnd); IF (k == 1) rnd = 0.5_dp
         DO i = 1, j; b(i, j) = g(i, j)*(1 + 1.0E-15_dp*(rnd(i) - 0.5_dp)); b(j, i) = CONJG(b(i, j)); END DO
      END DO
      CALL cp_cfm_set_submatrix(a, b); w = 0; CALL cp_cfm_heevd(a, v, w)
      ! the reference takes long for large matrices and does not depend on changes of 1.0E-15
      IF (k == first) CALL zheev("N", "U", n, b, n, reference, work, SIZE(work), rwork, info)
      IF (para_env%is_source()) THEN
         PRINT "(A,I6,A,I5,A,ES10.2)", "order", n, " copy", k, " error", MAXVAL(ABS(w - reference))/MAXVAL(ABS(reference)); FLUSH (6)
         IF (dump /= "" .AND. (k == copies .OR. .NOT. MAXVAL(ABS(w - reference)) < 1.0E-10_dp*MAXVAL(ABS(reference)))) THEN
            OPEN (NEWUNIT=u, FILE=dump); WRITE (u, "(I6,2ES24.15)") (i, reference(i), w(i), i=1, n); CLOSE (u); dump = ""
         END IF
      END IF
   END DO
   CALL cp_cfm_release(v); CALL cp_cfm_release(a); CALL cp_fm_struct_release(layout); CALL cp_blacs_env_release(grid)
   CALL mp_world_finalize(); DEALLOCATE (para_env)
END PROGRAM
