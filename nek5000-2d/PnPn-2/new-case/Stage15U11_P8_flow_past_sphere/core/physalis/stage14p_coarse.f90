! Compact replicated coarse LU, no BLAS/LAPACK dependency.
! Factorization is exported offline. This is not a distributed factorization.
module stage14p_coarse
use iso_fortran_env, only: real64
implicit none
type coarse_factor
 integer :: n=0
 integer :: cache_lo=1,cache_hi=0,cache_mode=2,cache_rank=0
 real(real64),allocatable :: cache(:,:)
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
! Fixed pressure coarse factor: each rank caches disjoint inverse columns
! using original permutations and LU. This is only a preconditioner action.
subroutine u4_coarse_init(f,rank,nproc)
 use iso_fortran_env,only:int64
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 type(coarse_factor),intent(inout)::f
 integer,intent(in)::rank,nproc
 integer::j,k
 real(real64)::bad(1),work(1)
 f%cache_rank=rank;f%cache_mode=2
 f%cache_lo=rank*f%n/nproc+1;f%cache_hi=(rank+1)*f%n/nproc
 k=f%cache_hi-f%cache_lo+1
 if(k<0.or.int(f%n,int64)*k*8_int64>134217728_int64)error stop 'U4 coarse cache memory cap'
 allocate(f%cache(f%n,k))
 do j=1,k
  f%cache(:,j)=0;f%cache(f%cache_lo+j-1,j)=1
  call coarse_solve(f,f%cache(:,j))
 enddo
 bad=0;if(.not.all(ieee_is_finite(f%cache)))bad=1
 call gop(bad,work,'+  ',1)
 if(bad(1)/=0)error stop 'U4 coarse cache nonfinite'
end subroutine
subroutine u4_coarse_apply(f,b)
 type(coarse_factor),intent(in)::f
 real(real64),intent(inout)::b(f%n)
 real(real64)::v(f%n),work(f%n)
 select case(f%cache_mode)
 case(0)
  call coarse_solve(f,b);return
 case(1)
  call u4_coarse_root(f,b,f%cache_rank);return
 case(2)
 case default
  error stop 'U4 invalid coarse strategy'
 end select
 if(.not.allocated(f%cache))error stop 'U4 missing coarse cache' 
 v=matmul(f%cache,b(f%cache_lo:f%cache_hi))
 call gop(v,work,'+  ',f%n)
 b=v
end subroutine

subroutine u4_coarse_root(f,b,rank)
 type(coarse_factor),intent(in)::f
 real(real64),intent(inout)::b(f%n)
 integer,intent(in)::rank
 real(real64)::work(f%n)
 if(rank==0)then
  call coarse_solve(f,b)
 else
  b=0
 endif
 call gop(b,work,'+  ',f%n)
end subroutine

end module
