! Solve one non-transposed RHS using existing DGETRF-packed LU and 1-based pivots.
! No external BLAS/LAPACK dependency. Does not factor or change the matrix.
module stage14o_lu
use iso_fortran_env, only: real64
use ieee_arithmetic, only: ieee_is_finite
implicit none
contains
subroutine patch_lu_solve(lu,piv,b,info)
real(real64),intent(in)::lu(:,:)
integer,intent(in)::piv(:)
real(real64),intent(inout)::b(:)
integer,intent(out)::info
integer n,j,k
real(real64) temp
n=size(b);info=-1
if(size(lu,1)/=n.or.size(lu,2)/=n.or.size(piv)/=n)return
do j=1,n
 if(piv(j)<j.or.piv(j)>n)return
 if(.not.ieee_is_finite(lu(j,j)).or.lu(j,j)==0._real64)then
  info=j;return
 endif
enddo
do j=1,n
 k=piv(j)
 temp=b(j);b(j)=b(k);b(k)=temp
enddo
do j=1,n-1
 temp=b(j)
 b(j+1:n)=b(j+1:n)-temp*lu(j+1:n,j)
enddo
do j=n,1,-1
 b(j)=b(j)/lu(j,j)
 temp=b(j)
 b(1:j-1)=b(1:j-1)-temp*lu(1:j-1,j)
enddo
info=0
if(.not.all(ieee_is_finite(b)))info=-2
end subroutine
end module
