! Native GSLIB bridge for the mixed OUTER elements only.
! The caller supplies positive unique global labels in the separate P8 u/v
! and P6 p spaces, and supplies per-element residuals in common coordinates.
! No native PLAN4 replacement or complete MPI solver is claimed.
module stage14_dist_assembly
use iso_fortran_env, only: real64,int64
implicit none
contains
subroutine setup_outer_gs(handle,labels,n,comm,nproc,inv_mult)
integer,intent(out)::handle
integer,intent(in)::n,comm,nproc
integer(int64),intent(in)::labels(n)
real(real64),intent(out)::inv_mult(n)
call fgslib_gs_setup(handle,labels,n,comm,nproc)
inv_mult=1._real64
call fgslib_gs_op(handle,inv_mult,1,1,0)
if(any(inv_mult<=0._real64))error stop 'invalid multiplicity'
inv_mult=1._real64/inv_mult
end subroutine
subroutine sum_outer_gs(handle,v,n)
integer,intent(in)::handle,n
real(real64),intent(inout)::v(n)
call fgslib_gs_op(handle,v,1,1,0)
end subroutine
! Interface extraction: assembled values occur once per element replica.
! Multiplicity weighting is necessary BEFORE global reduction.
! The rows are supplied as S (test restriction), not T (trial injection).
subroutine port_local(n,ni,nx,portrow,inv_mult,v,s,rx)
integer,intent(in)::n,ni,nx,portrow(n)
real(real64),intent(in)::inv_mult(n),v(n),s(ni,nx)
real(real64),intent(out)::rx(nx)
integer::i,j
real(real64)::r(ni)
r=0
do i=1,n
 j=portrow(i)
 if(j>0)r(j)=r(j)+inv_mult(i)*v(i)
enddo
rx=matmul(transpose(s),r)
! MPI caller must sum rx across ranks, then add local patch contribution ONCE.
end subroutine
subroutine port_global(n,ni,nx,portrow,inv_mult,v,s,rx,work)
integer,intent(in)::n,ni,nx,portrow(n)
real(real64),intent(in)::inv_mult(n),v(n),s(ni,nx)
real(real64),intent(out)::rx(nx),work(nx)
call port_local(n,ni,nx,portrow,inv_mult,v,s,rx)
! Signature matches original 9R core/comm_mpi.f, gop.
call gop(rx,work,'+  ',nx)
end subroutine
end module
