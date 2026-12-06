! Real MPI reductions; links actual GSLIB, not the serial stub.
module smoke_comm
use mpi
implicit none
logical,parameter::actual_mpi=.true.
contains
subroutine comm_start(comm,rank,np)
integer,intent(out)::comm,rank,np
integer::ierr
call MPI_INIT(ierr);comm=MPI_COMM_WORLD
call MPI_COMM_RANK(comm,rank,ierr);call MPI_COMM_SIZE(comm,np,ierr)
end subroutine
subroutine comm_max(x)
real(8),intent(inout)::x(:)
real(8)::tmp(size(x))
integer::ierr
call MPI_ALLREDUCE(x,tmp,size(x),MPI_DOUBLE_PRECISION,MPI_MAX,MPI_COMM_WORLD,ierr)
x=tmp
end subroutine
subroutine comm_finish(ok)
logical,intent(in)::ok
integer::ierr
if(.not.ok)call MPI_ABORT(MPI_COMM_WORLD,1,ierr)
call MPI_FINALIZE(ierr)
end subroutine
end module
subroutine gop(x,work,op,n)
use mpi
implicit none
integer::n,ierr
real(8)::x(n),work(n)
character(*)::op
if(op/='+  ')call MPI_ABORT(MPI_COMM_WORLD,2,ierr)
call MPI_ALLREDUCE(x,work,n,MPI_DOUBLE_PRECISION,MPI_SUM,MPI_COMM_WORLD,ierr)
x=work
end subroutine
