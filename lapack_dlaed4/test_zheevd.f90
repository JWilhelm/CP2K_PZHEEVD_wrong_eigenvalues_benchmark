! Eigenvalues of a saved Hermitian matrix with ZHEEVD and ZHEEV: test_zheevd <file> ...
program test_zheevd
   implicit none
   integer(8) :: n8
   integer :: n, info, info_qr, k, u
   complex(8), allocatable :: a(:, :), v(:, :), work(:)
   double precision, allocatable :: w(:), w_qr(:), rwork(:)
   integer, allocatable :: iwork(:)
   character(len=300) :: file
   do k = 1, command_argument_count()
      call get_command_argument(k, file)
      open (newunit=u, file=file, access="stream", form="unformatted", status="old")
      read (u) n8; n = int(n8)
      allocate (a(n, n), v(n, n), work(2*n*n + 4*n), w(n), w_qr(n), rwork(2*n*n + 5*n + 1), iwork(5*n + 3))
      read (u) a; close (u)
      v = a; call zheevd("V", "U", n, v, n, w, work, size(work), rwork, size(rwork), iwork, size(iwork), info)
      v = a; call zheev("V", "U", n, v, n, w_qr, work, size(work), rwork, info_qr)
      print '(A,I5,A,I3,A,ES9.1)', "ZHEEVD INFO =", info, "  ZHEEV INFO =", info_qr, &
         "  largest difference of the eigenvalues, relative:", maxval(abs(w - w_qr))/maxval(abs(w_qr))
      deallocate (a, v, work, w, w_qr, rwork, iwork)
   end do
end program
