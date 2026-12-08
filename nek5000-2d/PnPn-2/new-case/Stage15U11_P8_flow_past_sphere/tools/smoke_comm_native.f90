! MPI lifetime is owned by actual Nek5000. No second MPI_INIT/FINALIZE.
! gop is supplied by native core/comm_mpi.f, not redefined here.
module smoke_comm
use mpi
use iso_fortran_env, only: real64
implicit none
logical,parameter::actual_mpi=.true.
integer,save::host_comm=MPI_COMM_NULL
contains
subroutine comm_start(comm,rank,np)
 integer,intent(out)::comm,rank,np
 integer::ierr,cmp
 logical::active
 call MPI_Initialized(active,ierr)
 if(ierr/=MPI_SUCCESS.or..not.active)error stop 'native MPI not initialized'
 call u2_host_communicator(host_comm)
 if(host_comm==MPI_COMM_NULL)call MPI_Abort(MPI_COMM_WORLD,13,ierr)
 call MPI_Comm_compare(host_comm,MPI_COMM_WORLD,cmp,ierr)
 if(ierr/=MPI_SUCCESS.or.(cmp/=MPI_IDENT.and.cmp/=MPI_CONGRUENT)) &
     call MPI_Abort(MPI_COMM_WORLD,14,ierr)
 comm=host_comm
 call MPI_Comm_rank(comm,rank,ierr)
 if(ierr/=MPI_SUCCESS)call MPI_Abort(comm,15,ierr)
 call MPI_Comm_size(comm,np,ierr)
 if(ierr/=MPI_SUCCESS.or.np/=32)call MPI_Abort(comm,16,ierr)
end subroutine
subroutine comm_max(x)
 real(real64),intent(inout)::x(:)
 real(real64)::tmp(size(x))
 integer::ierr
 call MPI_Allreduce(x,tmp,size(x),MPI_DOUBLE_PRECISION,MPI_MAX,host_comm,ierr)
 if(ierr/=MPI_SUCCESS)call MPI_Abort(host_comm,17,ierr)
 x=tmp
end subroutine
subroutine comm_finish(ok)
 logical,intent(in)::ok
 integer::ierr
 if(.not.ok)call MPI_Abort(host_comm,18,ierr)
 call MPI_Barrier(host_comm,ierr)
 if(ierr/=MPI_SUCCESS)call MPI_Abort(host_comm,19,ierr)
end subroutine
end module
