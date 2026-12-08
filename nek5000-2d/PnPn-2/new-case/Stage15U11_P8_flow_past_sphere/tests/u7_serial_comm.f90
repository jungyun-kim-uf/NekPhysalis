module smoke_comm
implicit none
logical,parameter::actual_mpi=.false.
contains
subroutine comm_start(comm,rank,np)
integer::comm,rank,np
comm=0;rank=0;np=1
end subroutine
subroutine comm_max(x)
real(8)::x(:)
end subroutine
subroutine comm_finish(ok)
logical::ok
if(.not.ok)stop 1
end subroutine
end module
subroutine gop(x,work,op,n)
integer::n
real(8)::x(n),work(n)
character(*)::op
if(op/='+  '.and.op/='M  ')stop 2
work=x
end subroutine
