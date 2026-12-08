! Accepted exterior state only, no feedback into the physical solver.
! Native partition may differ: collective gather at four I/O milestones.
subroutine u2_collect_fields(u,p,lo,hi,rank,ne,k,dt)
 use iso_fortran_env, only: real64
 use mpi
 use smoke_comm, only: host_comm
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
 integer,intent(in)::lo,hi,rank,ne,k
 real(real64),intent(in)::u(162,hi-lo+1),p(49,hi-lo+1),dt
 real(real64),allocatable::gu(:,:),gp(:,:)
 integer::counts(32),displs(32),i,ierr,iu
 character(64)::name
 if(ne/=6382.or.lo/=rank*ne/32+1.or.hi/=(rank+1)*ne/32) &
  call MPI_Abort(host_comm,82,ierr)
 if(.not.all(ieee_is_finite(u)).or..not.all(ieee_is_finite(p))) &
  call MPI_Abort(host_comm,83,ierr)
 allocate(gu(162,ne),gp(49,ne))
 do i=0,31
  counts(i+1)=(i+1)*ne/32-i*ne/32
  displs(i+1)=i*ne/32
 enddo
 call MPI_Allgatherv(u,size(u),MPI_DOUBLE_PRECISION,gu,162*counts,162*displs, &
 MPI_DOUBLE_PRECISION,host_comm,ierr)
 if(ierr/=MPI_SUCCESS)call MPI_Abort(host_comm,84,ierr)
 call MPI_Allgatherv(p,size(p),MPI_DOUBLE_PRECISION,gp,49*counts,49*displs, &
 MPI_DOUBLE_PRECISION,host_comm,ierr)
 if(ierr/=MPI_SUCCESS)call MPI_Abort(host_comm,85,ierr)
 ! Keep exact pre-interpolation raw data for independent readback audit.
 if(rank==0)then
  write(name,'(a,i8.8,a)') 'field_step',k,'.raw'
  open(newunit=iu,file=trim(name),status='new',access='stream',form='unformatted',convert='little_endian')
  write(iu) k,ne,9,7
  write(iu) gu,gp
  close(iu)
 endif
 call u2_native_outpost(gu,gp,k,dt)
end subroutine
