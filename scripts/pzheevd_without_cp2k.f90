! PZHEEVD for copies of a saved matrix with random relative changes of 1e-15 (the first copy unchanged), on any process grid.
! Per copy: info, number of failed DLAED4 calls, error of the trace, error of A x = V lambda V^H x, largest eigenvalue error against PZHEEV
program checks
   use mpi
   implicit none
   integer, parameter :: dp = kind(1.0d0)
   integer :: u, r, c, n, info, ctx, da(9), dx(9), i, j, k, il, jl, nb, copies, np, me, nprow, npcol, myrow, mycol, nr, nc, ncx, calls, fails, ierr, first
   integer(8) :: n8
   integer, external :: numroc, indxl2g
   complex(dp), allocatable :: g(:, :), a(:, :), s(:, :), v(:, :), x(:), y(:), z(:), work(:)
   real(dp), allocatable :: w(:), wq(:), rwork(:), rnd(:)
   integer, allocatable :: iwork(:), seed(:)
   complex(dp) :: q(1)
   real(dp) :: rq(1), trace, res, xn, t0, t1, t2, low, resq
   integer :: iq(1)
   character(len=200) :: file, arg
   complex(dp), parameter :: one = 1, zero = 0
   call mpi_init(ierr); call mpi_comm_rank(mpi_comm_world, me, ierr); call mpi_comm_size(mpi_comm_world, np, ierr)
   call get_command_argument(1, file); call get_command_argument(2, arg); read (arg, *) nb; call get_command_argument(3, arg); read (arg, *) copies
   call get_command_argument(4, arg); read (arg, *) first
   open (newunit=u, file=file, access="stream", form="unformatted", status="old")
   if (index(file, "zheevd") > 0) then; read (u) n8; n = int(n8); else; read (u) r, c, n; end if
   allocate (g(n, n), rnd(n), w(n), wq(n)); read (u) g; close (u)
   nprow = int(sqrt(real(np) + 0.01)); do while (mod(np, nprow) /= 0); nprow = nprow - 1; end do; npcol = np/nprow
   call blacs_get(-1, 0, ctx); call blacs_gridinit(ctx, "R", nprow, npcol); call blacs_gridinfo(ctx, nprow, npcol, myrow, mycol)
   nr = max(1, numroc(n, nb, myrow, 0, nprow)); nc = max(1, numroc(n, nb, mycol, 0, npcol))
   call descinit(da, n, n, nb, nb, 0, 0, ctx, nr, info); call descinit(dx, n, 1, nb, nb, 0, 0, ctx, nr, info)
   allocate (a(nr, nc), s(nr, nc), v(nr, nc), x(nr), y(nr), z(nr)); call random_seed(size=k); allocate (seed(k))
   do k = first, first + copies - 1
      seed = 1000 + k; call random_seed(put=seed); trace = 0
      do j = 1, n
         call random_number(rnd); if (k == 1) rnd = 0.5_dp
         do i = 1, n
            if (mod((j - 1)/nb, npcol) /= mycol .or. mod((i - 1)/nb, nprow) /= myrow) cycle
            il = nb*((i - 1)/(nb*nprow)) + mod(i - 1, nb) + 1; jl = nb*((j - 1)/(nb*npcol)) + mod(j - 1, nb) + 1
            a(il, jl) = g(i, j)*(1 + 1.0e-15_dp*(rnd(i) - 0.5_dp)); if (i == j) trace = trace + real(a(il, jl), dp)
         end do
      end do
      call mpi_allreduce(mpi_in_place, trace, 1, mpi_double_precision, mpi_sum, mpi_comm_world, ierr)
      s = a; x = 0
      if (mycol == 0) then
         do il = 1, numroc(n, nb, myrow, 0, nprow); x(il) = cos(real(indxl2g(il, nb, myrow, 0, nprow), dp)); end do
      end if
      t0 = mpi_wtime(); y = 0; call pzhemv("U", n, one, a, 1, 1, da, x, 1, 1, dx, 1, zero, y, 1, 1, dx, 1); t1 = mpi_wtime() - t0
      call pzheevd("V", "U", n, a, 1, 1, da, w, v, 1, 1, da, q, -1, rq, -1, iq, -1, info)
      allocate (work(int(real(q(1))) + 1000), rwork(int(rq(1)) + 1000000), iwork(iq(1))); call dlaed4_counts(calls, fails)
      t0 = mpi_wtime(); call pzheevd("V", "U", n, a, 1, 1, da, w, v, 1, 1, da, work, size(work), rwork, size(rwork), iwork, size(iwork), info); t2 = mpi_wtime() - t0
      deallocate (work, rwork, iwork); call dlaed4_counts(calls, fails); call mpi_allreduce(mpi_in_place, fails, 1, mpi_integer, mpi_sum, mpi_comm_world, ierr)
      low = 0
      do jl = 1, numroc(n, nb, mycol, 0, npcol); do il = 1, numroc(n, nb, myrow, 0, nprow)
         if (indxl2g(il, nb, myrow, 0, nprow) > indxl2g(jl, nb, mycol, 0, npcol)) low = max(low, abs(a(il, jl) - s(il, jl)))
      end do; end do
      call residual(res)
      a = s; call pzheev("V", "U", n, a, 1, 1, da, wq, v, 1, 1, da, q, -1, rq, -1, i)
      if (k == first .or. fails > 0 .or. .not. res < 1.0e-13_dp) then
         a = s; allocate (work(int(real(q(1))) + 1000), rwork(4*n)); t0 = mpi_wtime()
         call pzheev("V", "U", n, a, 1, 1, da, wq, v, 1, 1, da, work, size(work), rwork, size(rwork), i); t0 = mpi_wtime() - t0
         if (me == 0) print '(A,I6,2(A,F8.2))', "   PZHEEV info", i, "  time", t0, "   workspace (complex numbers / local matrix size)", real(size(work))/real(nr*nc)
         deallocate (work, rwork); xn = maxval(abs(w - wq)); w = wq; call residual(resq)
      else
         xn = -1; resq = -1
      end if
      if (me == 0) print '(A,I5,A,I3,A,I6,8(A,ES9.2))', "copy", k, " info", info, " failed DLAED4", fails, " trace", abs(sum(w) - trace)/maxval(abs(w)), &
         " Ax", res, " eig-err", xn/maxval(abs(w)), " Ax(QR)", resq, " lower", low, " t(Ax)", t1, " t(D&C)", t2; flush (6)
   end do
   call mpi_finalize(ierr)
contains
   subroutine residual(res)
      real(dp), intent(out) :: res
      real(dp) :: t(2), wm
      complex(dp), allocatable :: p(:), pc(:)
      integer :: dp1(9), info_descinit
      z = 0; call descinit(dp1, n, 1, nb, nb, 0, 0, ctx, nr, info_descinit); allocate (p(nr), pc(nr)); p = 0
      call pzgemv("C", n, n, one, v, 1, 1, da, x, 1, 1, dx, 1, zero, p, 1, 1, dp1, 1)
      if (mycol == 0) then; do il = 1, numroc(n, nb, myrow, 0, nprow); p(il) = p(il)*w(indxl2g(il, nb, myrow, 0, nprow)); end do; end if
      call pzgemv("N", n, n, one, v, 1, 1, da, p, 1, 1, dp1, 1, zero, z, 1, 1, dx, 1)
      t = 0; if (mycol == 0) t = [sum(abs(z - y)**2), sum(abs(x)**2)]
      call mpi_allreduce(mpi_in_place, t, 2, mpi_double_precision, mpi_sum, mpi_comm_world, ierr); wm = maxval(abs(w)); res = sqrt(t(1)/t(2))/wm
   end subroutine
end program
