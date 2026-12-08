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
