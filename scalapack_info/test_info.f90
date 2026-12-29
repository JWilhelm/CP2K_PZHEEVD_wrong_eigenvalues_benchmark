! INFO of P?SYEVD / P?HEEVD on all processes, number of failed ?LAED4 calls, and largest eigenvalue error against P?SYEV / P?HEEV.
! Arguments: matrix file or "random", N (only for random), NB
program test_info
   use mpi
   implicit none
   integer, parameter :: dp = kind(1.0d0), sp = kind(1.0)
   character(len=300) :: file, arg
   integer :: n, nb, u, ierr, me, np, nprow, npcol, myrow, mycol, ctx, nr, nc, da(9), info, i, j, k
   integer(8) :: n8
   integer, external :: numroc, indxl2g
   integer, allocatable :: seed(:), iwork(:)
   complex(dp), allocatable :: g(:, :), a(:, :), z(:, :), work(:)
   complex(sp), allocatable :: ac(:, :), zc(:, :), workc(:)
   real(dp), allocatable :: w(:), wq(:), r(:, :, :), rwork(:), ar(:, :), zr(:, :)
   real(sp), allocatable :: ws(:), wsq(:), rworks(:), as(:, :), zs(:, :)
   call mpi_init(ierr); call mpi_comm_rank(mpi_comm_world, me, ierr); call mpi_comm_size(mpi_comm_world, np, ierr)
   call get_command_argument(1, file); call get_command_argument(2, arg); read (arg, *) n
   call get_command_argument(3, arg); read (arg, *) nb
   if (file == "random") then
      call random_seed(size=k); allocate (seed(k)); seed = 17; call random_seed(put=seed)
      allocate (g(n, n), r(n, n, 2)); call random_number(r); g = cmplx(r(:, :, 1), r(:, :, 2), dp); g = g + conjg(transpose(g))
   else
      open (newunit=u, file=file, access="stream", form="unformatted", status="old"); read (u) n8; n = int(n8)
      allocate (g(n, n)); read (u) g; close (u)
   end if
   nprow = int(sqrt(real(np) + 0.01)); do while (mod(np, nprow) /= 0); nprow = nprow - 1; end do; npcol = np/nprow
   call blacs_get(-1, 0, ctx); call blacs_gridinit(ctx, "R", nprow, npcol); call blacs_gridinfo(ctx, nprow, npcol, myrow, mycol)
   nr = max(1, numroc(n, nb, myrow, 0, nprow)); nc = max(1, numroc(n, nb, mycol, 0, npcol))
   call descinit(da, n, n, nb, nb, 0, 0, ctx, nr, info)
   allocate (a(nr, nc), z(nr, nc), ar(nr, nc), zr(nr, nc), as(nr, nc), zs(nr, nc), ac(nr, nc), zc(nr, nc), w(n), wq(n), ws(n), wsq(n))
   k = 40*n*(nb + 10) + 10*nr*nc + 100000; allocate (work(k), rwork(k), rworks(k), workc(k), iwork(k))
   call fill(); call pzheev("V", "U", n, a, 1, 1, da, wq, z, 1, 1, da, work, k, rwork, k, info)
   call fill(); call laed4_reset(); call pzheevd("V", "U", n, a, 1, 1, da, w, z, 1, 1, da, work, k, rwork, k, iwork, k, info)
   call report("PZHEEVD", maxval(abs(w - wq))/maxval(abs(wq)))
   if (file == "random") then
      call fill(); call pcheev("V", "U", n, ac, 1, 1, da, wsq, zc, 1, 1, da, workc, k, rworks, k, info)
      call fill(); call laed4_reset(); call pcheevd("V", "U", n, ac, 1, 1, da, ws, zc, 1, 1, da, workc, k, rworks, k, iwork, k, info)
      call report("PCHEEVD", real(maxval(abs(ws - wsq))/maxval(abs(wsq)), dp))
      call fill(); call pdsyev("V", "U", n, ar, 1, 1, da, wq, zr, 1, 1, da, rwork, k, info)
      call fill(); call laed4_reset(); call pdsyevd("V", "U", n, ar, 1, 1, da, w, zr, 1, 1, da, rwork, k, iwork, k, info)
      call report("PDSYEVD", maxval(abs(w - wq))/maxval(abs(wq)))
      call fill(); call pssyev("V", "U", n, as, 1, 1, da, wsq, zs, 1, 1, da, rworks, k, info)
      call fill(); call laed4_reset(); call pssyevd("V", "U", n, as, 1, 1, da, ws, zs, 1, 1, da, rworks, k, iwork, k, info)
      call report("PSSYEVD", real(maxval(abs(ws - wsq))/maxval(abs(wsq)), dp))
   end if
   call mpi_finalize(ierr)
contains
   subroutine fill()
      do j = 1, numroc(n, nb, mycol, 0, npcol); do i = 1, numroc(n, nb, myrow, 0, nprow)
         a(i, j) = g(indxl2g(i, nb, myrow, 0, nprow), indxl2g(j, nb, mycol, 0, npcol))
      end do; end do
      ar = real(a, dp); as = real(ar, sp); ac = cmplx(a, kind=sp)
   end subroutine
   subroutine report(name, err)
      character(len=*), intent(in) :: name
      real(dp), intent(in) :: err
      integer :: f, lo, hi, nf
      real(dp) :: e
      call laed4_fails(f); call mpi_reduce(f, nf, 1, mpi_integer, mpi_sum, 0, mpi_comm_world, ierr)
      call mpi_reduce(info, lo, 1, mpi_integer, mpi_min, 0, mpi_comm_world, ierr)
      call mpi_reduce(info, hi, 1, mpi_integer, mpi_max, 0, mpi_comm_world, ierr)
      call mpi_reduce(err, e, 1, mpi_double_precision, mpi_max, 0, mpi_comm_world, ierr)
      if (me == 0) print '(A,I3,A,I5,A,I4,A,I4,A,I9,A,I9,A,ES9.2)', name//"  processes", np, "  N", n, "  NB", nb, "  failed LAED4", nf, &
         "  INFO min", lo, "  max", hi, "  eigenvalue error", e
   end subroutine
end program
