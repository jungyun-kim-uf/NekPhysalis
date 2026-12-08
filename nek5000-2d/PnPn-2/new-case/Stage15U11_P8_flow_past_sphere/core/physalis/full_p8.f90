! Research P8/P6 continuation only, frozen physical dt=2e-5.
subroutine u2_run_embedded(nekdt,neksteps,nekwrite)
use iso_fortran_env, only: real64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use solver_gate_context, only: initialize_session,advance_session,finish_session, &
 session_ready,session_next,laststep,rank,nproc,lo,hi,nu,nn,nv,np,nx, &
 checkpoint_stride,state,MON,export_exterior,checkpoint_due,perf_now
use smoke_comm, only: comm_max,actual_mpi
implicit none
real(real64),intent(in)::nekdt
integer,intent(in)::neksteps,nekwrite
character(1024)::args(16),filename
integer::j,k,f,l,iu,ios,checkstep
real(real64),allocatable::u(:,:),p(:,:),mu(:),ww(:),z(:),un(:),ut(:),pr(:),tz(:),tr(:)
real(real64)::m(1),hh,angle,uz,ur,t0
real(real64),parameter::dt=2.e-5_real64,hmin=0.0002259596719746948_real64,uref=1._real64
if(abs(nekdt-dt)>1.e-15_real64.or.neksteps/=40000.or.nekwrite/=10000)error stop 'native deck mismatch'
open(newunit=iu,file='u2_args.txt',status='old',action='read')
do j=1,16
 read(iu,'(a)',iostat=ios)args(j)
 if(ios/=0.or.len_trim(args(j))==0)error stop 'invalid native session args'
enddo
close(iu)
read(args(7),*)checkstep
if(checkstep>neksteps)error stop 'native numSteps mismatch' 
if(len_trim(args(4))==0)error stop 'output prefix required'
checkpoint_stride=1000
call initialize_session(args)
if(.not.session_ready)error stop 'initialization failed'
if(actual_mpi.and.nproc/=32)error stop 'validated baseline partition is 32 ranks'
if(nv/=9.or.np/=7.or.nu/=162.or.nn/=49)error stop 'frozen P8/P6 only'
allocate(u(nu,hi-lo+1),p(nn,hi-lo+1))
if(rank==0)then
 allocate(mu(MON%nw),ww(MON%nw),z(MON%nf),un(MON%nw),ut(MON%nw),pr(MON%nw),tz(MON%nw),tr(MON%nw))
 open(newunit=iu,file='surface_gl1024_mu.txt',status='old',action='read')
 do j=1,MON%nw
  read(iu,*,iostat=ios)mu(j),ww(j)
  if(ios/=0)error stop 'surface quadrature read'
 enddo
 close(iu)
 if(maxval(abs(ww-MON%w))>1.e-12_real64)error stop 'surface map quadrature mismatch'
endif
! Independently export the accepted restart state, without advancing it.
! First XUP is diagnostic; four later outputs are the physical milestones.
call export_exterior(u,p,f,l,k)
if(k/=4000)error stop 'U11 wrong accepted restart step'
t0=perf_now()
call u2_collect_fields(u,p,f,l,rank,6382,k,dt)
m(1)=perf_now()-t0
call comm_max(m)
if(rank==0)write(*,'(a,1x,i0,1x,es16.8)') 'PERF_FIELD_IO',k,m(1)
! The host has completed collective output before this read-only Python check.
! All ranks participate in the failure decision before any new timestep.
m=0
if(rank==0)then
 ios=0
 call execute_command_line('python3 ../../tools/check_restart_field.py set0.f00001', &
  wait=.true.,exitstat=ios,cmdstat=checkstep)
 if(ios/=0.or.checkstep/=0)m=1
endif
call comm_max(m)
if(m(1)>0)error stop 'U11 historical restart field regression failed'
do while(session_next<=laststep)
 t0=perf_now()
 call advance_session()
 call export_exterior(u,p,f,l,k)
 ! Conservative exterior nodal estimate, NOT composite-patch or native Nek CFL.
 ! u is in original Uref units, spacing in metres; hmin includes GLJ axis nodes.
 m(1)=maxval(abs(u(:81,:))+abs(u(82:,:)))*uref*dt/hmin
 call comm_max(m)
 if(.not.ieee_is_finite(m(1)))error stop 'nonfinite exterior CFL bound'
 if(rank==0)then
  write(*,'(a,1x,i0,2(1x,es24.16))') 'EXTERIOR_NODAL_CFL_BOUND',k,k*dt,m(1)
  if(m(1)>0.2_real64)write(*,'(a,1x,i0)') 'CFL_BOUND_ABOVE_TARGET',k

  if(modulo(k,100)==0.or.k==laststep)then
   z=matmul(MON%T,state(:nx))
   un=matmul(MON%un,z);ut=matmul(MON%ut,z);pr=matmul(MON%p,z)
   tz=matmul(MON%tz,z);tr=matmul(MON%tr,z)
   write(filename,'(a,i0,a)')trim(args(4))//'.surface.step',k,'.csv'
   open(newunit=iu,file=trim(filename),status='new',action='write')
   write(iu,'(a)')'step,time_s,theta_upstream_deg,area_weight_fraction,uz_m_s,ur_m_s,un_m_s,ut_m_s,p_surface_gauge_map,tz_surface_gauge_map,tr_surface_gauge_map'
   do j=1,MON%nw
    hh=sqrt(max(0._real64,1._real64-mu(j)**2))
    angle=acos(-mu(j))*180._real64/acos(-1._real64)
    uz=mu(j)*un(j)-hh*ut(j);ur=hh*un(j)+mu(j)*ut(j)
    write(iu,'(i0,10(",",es24.16))')k,k*dt,angle,ww(j),uz,ur,un(j),-ut(j),pr(j),tz(j),tr(j)
   enddo
   close(iu)
  endif
 endif
 if(m(1)>0.2_real64)error stop 'U11 exterior CFL acceptance failed'
 ! Collective after checkpoint writes: a logged milestone is not a replacement
 ! for replay or payload validation at the next restart.
 if(checkpoint_due(k))then
  m=0;call comm_max(m)
  if(rank==0)then
   write(*,'(a,1x,i0)')'CHECKPOINT_WRITES_COMPLETED',k
   flush(6)
  endif
 endif
 m(1)=perf_now()-t0
 call comm_max(m)
 if(rank==0)then
  write(*,'(a,1x,i0,1x,es16.8)')'PERF_STEP',k,m(1)
  flush(6)
 endif
 if(modulo(k,10000)==0.or.k==laststep)then
  t0=perf_now()
  call u2_collect_fields(u,p,f,l,rank,6382,k,dt)
  m(1)=perf_now()-t0
  call comm_max(m)
  if(rank==0)write(*,'(a,1x,i0,1x,es16.8)') 'PERF_FIELD_IO',k,m(1)
 endif
enddo
call finish_session()
end subroutine u2_run_embedded
