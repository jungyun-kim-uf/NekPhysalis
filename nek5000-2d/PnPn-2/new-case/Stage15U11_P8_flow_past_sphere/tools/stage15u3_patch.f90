! Stage15U3: alternate application of the UNCHANGED scaled patch preconditioner.
! K is an approximate patch Schur preconditioner, NOT the physical A_pp.
! No changes to the physical operator or its residual acceptance.
module stage15u3_patch
use iso_fortran_env, only: real64,int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use stage14o_lu, only: patch_lu_solve
implicit none
private
public :: u3_patch_init,u3_patch_apply,u3_patch_mode,u3_patch_seconds,u3_patch_calls,u3_inverse_seconds
integer :: u3_patch_mode=0,prank=0,plo=1,phi=0
integer :: u3_patch_calls=0
real(real64)::u3_patch_seconds=0,u3_inverse_seconds=0
real(real64),allocatable :: invcols(:,:)
contains
real(real64) function now()
 integer(int64)::c,r
 call system_clock(c,r);now=real(c,real64)/real(r,real64)
end function
subroutine u3_patch_init(lu,piv,rank,nproc,mode)
 real(real64),intent(in)::lu(:,:)
 integer,intent(in)::piv(:),rank,nproc,mode
 integer::n,j,f
 real(real64)::bad(1),work(1),t0
 n=size(piv);prank=rank;u3_patch_mode=mode
 if(mode<0.or.mode>2.or.nproc<1.or.rank<0.or.rank>=nproc.or.n<nproc)error stop 'U3 patch partition'
 if(any(shape(lu)/=[n,n]))error stop 'U3 LU shape'
 plo=rank*n/nproc+1;phi=(rank+1)*n/nproc
 if(allocated(invcols))deallocate(invcols)
 if(mode/=2)return
 ! Compute only each rank's columns of the inverse of the SCALED factor.
 ! Setup is amortized over steps. No new factorization, no use of inverse as target.
 t0=now();allocate(invcols(n,phi-plo+1));bad=0
 do j=plo,phi
  invcols(:,j-plo+1)=0;invcols(j,j-plo+1)=1
  call patch_lu_solve(lu,piv,invcols(:,j-plo+1),f)
  if(f/=0)bad=1
 enddo
 if(.not.all(ieee_is_finite(invcols)))bad=1
 call gop(bad,work,'+  ',1)
 if(bad(1)/=0)error stop 'U3 inverse cache construction failure'
 u3_inverse_seconds=now()-t0
end subroutine
subroutine original(K,lu,piv,row,col,rv,dx,flag)
 real(real64),intent(in)::K(:,:),lu(:,:),row(:),col(:),rv(:)
 integer,intent(in)::piv(:)
 real(real64),intent(out)::dx(:)
 integer,intent(out)::flag
 real(real64)::delta(size(rv))
 dx=row*rv
 call patch_lu_solve(lu,piv,dx,flag)
 if(flag/=0)return
 dx=col*dx
 delta=row*(rv-matmul(K,dx))
 call patch_lu_solve(lu,piv,delta,flag)
 if(flag/=0)return
 dx=dx+col*delta
end subroutine
subroutine u3_patch_apply(K,lu,piv,row,col,rv,dx)
 real(real64),intent(in)::K(:,:),lu(:,:),row(:),col(:),rv(:)
 integer,intent(in)::piv(:)
 real(real64),intent(out)::dx(:)
 integer::n,f
 real(real64)::t0,delta(size(rv)),work(size(rv)),bad(size(rv)+1),bwork(size(rv)+1)
 n=size(rv);t0=now();f=0
 select case(u3_patch_mode)
 case(0)
  call original(K,lu,piv,row,col,rv,dx,f)
  if(f/=0)error stop 'U3 replicated patch solve failure'
 case(1)
  ! One rank performs exactly the existing solve plus refinement, then broadcasts.
  bad=0
  if(prank==0)then
   call original(K,lu,piv,row,col,rv,dx,f)
   if(f/=0.or..not.all(ieee_is_finite(dx)))then
    bad(n+1)=1
   else
    bad(:n)=dx
   endif
  endif
  call gop(bad,bwork,'+  ',n+1)
  if(bad(n+1)/=0)error stop 'U3 root patch solve failure'
  dx=bad(:n)
 case(2)
  ! Matrix-vector actions on disjoint columns, one collective per action.
  dx=matmul(invcols,row(plo:phi)*rv(plo:phi))
  call gop(dx,work,'+  ',n);dx=col*dx
  delta=matmul(K(:,plo:phi),dx(plo:phi))
  call gop(delta,work,'+  ',n)
  delta=row*(rv-delta)
  delta=matmul(invcols,delta(plo:phi))
  call gop(delta,work,'+  ',n)
  dx=dx+col*delta
 end select
 if(.not.all(ieee_is_finite(dx)))error stop 'U3 nonfinite patch preconditioner'
 u3_patch_calls=u3_patch_calls+1
 u3_patch_seconds=u3_patch_seconds+now()-t0
end subroutine
end module
