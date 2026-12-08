! Compact replicated coarse LU, no BLAS/LAPACK dependency.
! Factorization is exported offline. This is not a distributed factorization.
module stage14p_coarse
use iso_fortran_env, only: real64
implicit none
type coarse_factor
 integer :: n=0
 integer,allocatable :: pr(:),pc(:),li(:),lj(:),ui(:),uj(:)
 real(real64),allocatable :: lv(:),uv(:)
end type
contains
subroutine read_coarse(f,u,n)
 type(coarse_factor),intent(out)::f
 integer,intent(in)::u,n
 integer::nn,nl,nu
 read(u)nn,nl,nu
 if(nn/=n.or.nl<n.or.nu<n)error stop 'invalid coarse header'
 f%n=n
 allocate(f%pr(n),f%pc(n),f%li(n+1),f%lj(nl),f%lv(nl),f%ui(n+1),f%uj(nu),f%uv(nu))
 read(u)f%pr,f%pc,f%li,f%lj,f%lv,f%ui,f%uj,f%uv
 if(f%li(1)/=1.or.f%ui(1)/=1.or.f%li(n+1)/=nl+1.or.f%ui(n+1)/=nu+1)error stop 'invalid coarse CSR'
 if(minval(f%pr)<1.or.maxval(f%pr)>n.or.minval(f%pc)<1.or.maxval(f%pc)>n)error stop 'invalid permutation'
end subroutine
subroutine coarse_solve(f,b)
 type(coarse_factor),intent(in)::f
 real(real64),intent(inout)::b(f%n)
 real(real64)::v(f%n),s,diag
 integer::i,k,j
 do i=1,f%n
   v(f%pr(i))=b(i)
 enddo
 do i=1,f%n
   s=v(i)
   do k=f%li(i),f%li(i+1)-1
     j=f%lj(k)
     if(j<i)s=s-f%lv(k)*v(j)
   enddo
   v(i)=s
 enddo
 do i=f%n,1,-1
   s=v(i);diag=0
   do k=f%ui(i),f%ui(i+1)-1
     j=f%uj(k)
     if(j>i)s=s-f%uv(k)*v(j)
     if(j==i)diag=f%uv(k)
   enddo
   if(abs(diag)<tiny(diag))error stop 'zero coarse pivot'
   v(i)=s/diag
 enddo
 do i=1,f%n
   b(i)=v(f%pc(i))
 enddo
end subroutine
end module
