! iterations of DLAED4 for random secular equations (poles spread over many orders of magnitude, tiny z)
program random_eq
 implicit none; integer,parameter::dp=kind(1d0); integer::n,i,k,info,t,nitc,hist(4),mx,seed(64),bad,m; common /itcnt/ nitc
 real(dp)::rho,dlam,r,s,sumit; real(dp)::d(60),z(60),delta(60); character(20)::a
 call get_command_argument(1,a); read(a,*) k; seed=k*7919; call random_seed(put=seed(1:64)); hist=0; mx=0; sumit=0; bad=0; m=0
 do t=1,400000
  call random_number(r); n=3+int(r*50); d(1)=0
  do i=2,n; call random_number(r); d(i)=d(i-1)+10._dp**(-14*r); end do
  d(1:n)=d(1:n)/d(n); do i=1,n; call random_number(r); call random_number(s); z(i)=sign(10._dp**(-14*r),s-0.5_dp); end do
  z(1:n)=z(1:n)/sqrt(sum(z(1:n)**2)); call random_number(r); rho=10._dp**(-6*r)
  do i=2,n; if(d(i)-d(i-1)<=1e-15_dp) exit; end do; if(i<=n) cycle
  do i=1,n
   nitc=0; call dlaed4(n,i,d,z,delta,rho,dlam,info); m=m+1; sumit=sumit+nitc; mx=max(mx,nitc)
   if(info/=0) hist(4)=hist(4)+1; if(nitc>30) hist(3)=hist(3)+1; if(nitc>15) hist(2)=hist(2)+1
   if(dlam<d(i).or.(i<n.and.dlam>d(min(n,i+1)))) bad=bad+1
  end do
 end do
 print '(a,i10,a,f7.3,a,i4,a,i8,a,i8,a,i6,a,i6)',"calls",m," mean",sumit/m," max",mx," >15:",hist(2)," >30:",hist(3)," failed at 400:",hist(4)," outside:",bad
end program
