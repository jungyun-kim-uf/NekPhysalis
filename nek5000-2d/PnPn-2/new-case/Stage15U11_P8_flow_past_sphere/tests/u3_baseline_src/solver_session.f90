! Run with actual GSLIB+MPI or separate serial-only test harness.
module solver_gate_context
use iso_fortran_env,only: real64,int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use stage14_dist_assembly, only: sum_outer_gs
use stage15_monitor, only: wall_monitor,load_monitor,monitor_values
use stage14_coupled_gs
use stage14_tensor_gs,only: outer_init,outer_div_only,outer_grad_only
use smoke_comm
use stage14_fgmres, only: fgmres,u3_projection_seconds
use stage15u3_patch, only: u3_patch_init,u3_patch_apply,u3_patch_mode,u3_patch_seconds,u3_patch_calls,u3_inverse_seconds
use stage14o_lu, only: patch_lu_solve
use stage14o_pre, only: block, read_block, apply_inverse, configure_inverse, enable_fast_block, block_times, block_counts, inverse_counts
use stage14q_history, only: patch_history,load_history,patch_mc
implicit none
type(coupled_context)::C
integer::ne,nv,np,nq,nx,ni,nu,nn,comm,rank,nproc,lo,hi,iunit,i
integer(int64),allocatable::lu(:,:),lp(:,:)
integer,allocatable::pu(:,:),pp(:,:)
real(real64),allocatable::V(:,:),D(:,:),R(:,:,:),S(:,:,:),Pz(:,:),Q(:,:,:),g(:),w(:),r0(:),mu(:,:),mp(:,:),x(:),u(:,:),p(:,:),y(:),yt(:),ut(:,:),pt(:,:),fu(:,:),fp(:,:)
real(real64)::expected,dot,err(4)
character(1024)::path,outpath,casepath,mode
character(32)::tag
type(block)::bh,bm,bk
logical::startup=.false.,monitor_enabled=.false.
type(wall_monitor)::MON
integer::h1,h2,h3,h4,h5
integer::nf,nuL,npL,nt,flag,it,info,j,ne2,nx2,failures,pcalls=0,step,laststep,restart
type(patch_history)::PH
real(real64),allocatable::raw0(:,:),fixedu(:,:),pdmask(:,:),m0(:),c0(:),m1(:),c1(:),fixed(:),fm(:),unused(:),state(:),patchwork(:),portwork(:)
real(real64)::replay,mass_defect,patch_res
character(1024)::histpath,patchpath,resume_prefix
integer::resume_step,checkpoint_step
integer,allocatable::piv(:)
real(real64),allocatable::K(:,:),LUpatch(:,:),rs(:),cs(:),sU(:,:),sP(:,:),bvec(:),sol(:),known(:),tmp(:),row(:),col(:)
real(real64)::res,bnorm,errors(4),relres,tol,incnorm,incres,splitdef
real(real64),allocatable::previous(:),predictor(:),delta_state(:),inc_rhs(:),inc_sol(:),stress(:),J0(:,:),stress_fixed(:)
logical::incremental=.false.
character(32)::method
real(real64)::eta=0._real64
real(real64),allocatable::Gadd(:,:)
character(1024)::gradpath,preupdate


logical::session_ready=.false.
integer::session_next=0
! Retain three accepted states per snapshot for BDF2 replay.
integer::checkpoint_stride=1
! Default legacy mode; the batch job selects optimized variants explicitly.
character(16)::perf_mode='legacy'
character(32)::u2mode='reference'
character(32)::u3mode='reference'
logical::u3augment=.false.
integer::u3pmode=0
logical::u2kernels=.false.,u2predict=.false.,u2direct=.false.
integer::u2correction=0
real(real64)::u2cross=0,u2port=0

integer,parameter::recycle_cap=8
integer::recycle_n=0
real(real64),allocatable::recycle_x(:,:),recycle_ax(:,:)
integer::perf_inner=0,perf_patch=0
real(real64)::perf_pre=0,perf_solve=0,perf_monitor=0,perf_history=0,perf_checkpoint=0
real(real64)::perf_port=0
character(1024)::session_args(16)
contains
real(real64) function perf_now()
 integer(int64)::count,rate
 call system_clock(count,rate)
 perf_now=real(count,real64)/real(rate,real64)
end function
subroutine read_arg(k,a)
integer,intent(in)::k
character(*),intent(out)::a
a=session_args(k)
end subroutine
subroutine initialize_session(args)
character(*),intent(in)::args(16)
call get_environment_variable('PHYSALIS_U2_MODE',u2mode,status=info)
if(info/=0)u2mode='reference'
if(trim(u2mode)/='local_predict')error stop 'U3 requires validated U2 local_predict'
call get_environment_variable('PHYSALIS_U3_MODE',u3mode,status=info)
if(info/=0)u3mode='reference'
select case(trim(u3mode))
case('reference','recycle')
 u3pmode=0
case('partition')
 u3pmode=1
case('cached','combined')
 u3pmode=2
case default
 error stop 'invalid U3 mode'
end select
u3augment=trim(u3mode)=='recycle'.or.trim(u3mode)=='combined'
select case(trim(u2mode))
case('reference')
case('kernels','cycle','local','local_predict')
 u2kernels=.true.
case default
 error stop 'unknown U2 mode'
end select
u2predict=trim(u2mode)=='local_predict'
call get_environment_variable('PHYSALIS_PERF_MODE',perf_mode,status=info)
 if(info/=0)perf_mode='legacy'
 if(trim(perf_mode)/='legacy'.and.trim(perf_mode)/='exact'.and.trim(perf_mode)/='triangular') &
  error stop 'unknown PHYSALIS_PERF_MODE'
 if(trim(perf_mode)/='triangular')error stop 'U2 requires FAST triangular'
 if(session_ready)error stop 'session already active'
session_args=args
call comm_start(comm,rank,nproc)
call read_arg(1,path)
open(newunit=iunit,file=trim(path),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
read(iunit)ne,nv,np,nq,nx,ni
if(nproc>ne)error stop 'more ranks than elements'
nu=2*nv*nv;nn=np*np
lo=rank*ne/nproc+1;hi=(rank+1)*ne/nproc
allocate(V(nq,nv),D(nq,nv),R(nq,nv,2),S(nq,nv,2),Pz(nq,np),Q(nq,np,2),g(nq),w(nq),r0(ne),lu(nu,ne),lp(nn,ne),mu(nu,ne),mp(nn,ne),pu(nu,ne),pp(nn,ne))
read(iunit)V,D,R,S,Pz,Q,g,w,r0,lu,lp,mu,mp,pu,pp
C%nx=nx;C%ni=ni;C%rank=rank
allocate(C%J(nx,nx),C%T(ni,nx),C%S(ni,nx))
read(iunit)C%J,C%T,C%S
C%pu=reshape(pu(:,lo:hi),[nu*(hi-lo+1)])
C%pp=reshape(pp(:,lo:hi),[nn*(hi-lo+1)])
allocate(x(nx),y(nx),yt(nx),u(nu,ne),p(nn,ne),ut(nu,ne),pt(nn,ne),fu(nu,hi-lo+1),fp(nn,hi-lo+1))
read(iunit)x,u,p,yt,ut,pt,expected
close(iunit)
call outer_init(C%out,hi-lo+1,nv,np,nq,V,D,R,S,Pz,Q,g,w,r0(lo:hi),lu(:,lo:hi),lp(:,lo:hi),mu(:,lo:hi),mp(:,lo:hi),comm,nproc)
 call setup_port_elements(C)
 if(rank==0)print *, 'PERF_MODE',trim(perf_mode)


nuL=size(C%pu);npL=size(C%pp);nt=nx+nuL+npL
call read_arg(3,histpath)
open(newunit=iunit,file=trim(histpath),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
read(iunit)ne2
if(ne2/=ne)error stop 'history fixture mismatch'
allocate(raw0(nu,ne),fixedu(nu,ne),pdmask(nn,ne))
read(iunit)raw0,fixedu,pdmask
close(iunit)
call read_arg(6,patchpath)
if(rank==0)call load_history(PH,trim(patchpath))
call read_arg(2,path)
open(newunit=iunit,file=trim(path),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
read(iunit)ne2,nx2
if(ne2/=ne.or.nx2/=nx)error stop 'fixture mismatch'
allocate(K(nx,nx),LUpatch(nx,nx),row(nx),col(nx),piv(nx),sU(nu,ne),sP(nn,ne),rs(nt),cs(nt),bvec(nt),sol(nt),known(nt),tmp(nt))
read(iunit)row,col,K,LUpatch,piv,sU,sP
call read_block(bh,iunit,ne,lo,hi,C%out%hu,C%out%invu,C%out%mu)
call read_block(bm,iunit,ne,lo,hi,C%out%hp,C%out%invp,C%out%mp)
call read_block(bk,iunit,ne,lo,hi,C%out%hp,C%out%invp,reshape(pdmask(:,lo:hi),[npL]))
if(trim(perf_mode)/='legacy')then
 call enable_fast_block(bh)
 call enable_fast_block(bm)
 call enable_fast_block(bk)
endif
select case(trim(u2mode))
case('cycle')
 call configure_inverse(bm,1)
 call configure_inverse(bk,2)
 call configure_inverse(bh,2)
 u2correction=3
case('local','local_predict')
 call configure_inverse(bm,1)
 call configure_inverse(bk,2)
 call configure_inverse(bh,3)
 u2correction=3
end select
if(rank==0)print *, 'U2_MODE',trim(u2mode),bh%inverse_mode,bm%inverse_mode,bk%inverse_mode,u2correction
close(iunit)
rs=[row,reshape(sU(:,lo:hi),[nuL]),reshape(sP(:,lo:hi),[npL])]
cs=rs;cs(:nx)=col
known=[x,reshape(u(:,lo:hi),[nuL]),reshape(p(:,lo:hi),[npL])]
bvec=rs*[yt,reshape(ut(:,lo:hi),[nuL]),reshape(pt(:,lo:hi),[npL])]
if(u2kernels)call audit_u2_kernels()
call raw_action(known,tmp)
replay=sqrt(wdot(rs*tmp-bvec,rs*tmp-bvec))/sqrt(wdot(bvec,bvec))
if(rank==0)print *, 'OPEN_OUTLET_OPERATOR_REPLAY',replay
if(replay>1.e-10_real64)then
 call comm_finish(.false.);return
endif
allocate(m0(nt),c0(nt),m1(nt),c1(nt),fixed(nt),fm(nt),unused(nt),state(nt),patchwork(nx),portwork(ni))
call exterior_history(reshape(raw0(:,lo:hi),[nuL]),m0,c0)
if(rank==0)then
 m0(:nx)=m0(:nx)+PH%m0
 c0(:nx)=c0(:nx)+PH%c0
endif
! exterior_history returns replicated patch port. Broadcast ONLY the
! rank-zero additional patch contribution, not the already reduced port.
! reset and rebuild in a single collective call.
patchwork=0
if(rank==0)patchwork=PH%m0
call broadcast_patch(patchwork)
if(rank/=0)m0(:nx)=m0(:nx)+patchwork
patchwork=0
if(rank==0)patchwork=PH%c0
call broadcast_patch(patchwork)
if(rank/=0)c0(:nx)=c0(:nx)+patchwork
call history(known,m1,c1)
call exterior_history(reshape(fixedu(:,lo:hi),[nuL]),fm,unused)
call fixed_action(fixed)
! BDF1 startup check in the actual BDF2 representation:
! A1=A2-125*M, fixed1=fixed2-125*M_fixed.
call raw_action(known,tmp)
tmp=rs*(tmp-125._real64*(m1-fm)-(250._real64*m0-c0-(fixed-125._real64*fm)))
bvec=rs*(250._real64*m0-c0-(fixed-125._real64*fm))
replay=sqrt(wdot(tmp,tmp))/sqrt(wdot(bvec,bvec))
if(rank==0)print *, 'BDF1_HISTORY_REPLAY',replay
if(replay>1.e-8_real64)then
 call comm_finish(.false.);return
endif
call read_arg(4,outpath)
call read_arg(5,path)
tol=1.e-11_real64;if(len_trim(path)>0)read(path,*)tol
call read_arg(7,path)
laststep=3;if(len_trim(path)>0)read(path,*)laststep
call read_arg(8,path)
restart=20;if(len_trim(path)>0)read(path,*)restart
state=known
call read_arg(9,path)
if(len_trim(path)>0)then
 open(newunit=iunit,file=trim(path),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
 read(iunit)ne2
 if(ne2/=ne)error stop 'new initial fixture mismatch'
 read(iunit, iostat=info)u
 close(iunit)
 if(info/=0)error stop 'new initial fixture read failure'
 if(maxval(abs(u-raw0),mask=pu>0)>1.e-13_real64)error stop 'new initial port mismatch'
 if(maxval(abs(u-fixedu),mask=(mu==0.and.pu==0))>1.e-13_real64)error stop 'new initial BC mismatch'
 raw0=u
 call exterior_history(reshape(raw0(:,lo:hi),[nuL]),m0,c0)
 patchwork=0
 if(rank==0)patchwork=PH%m0
 call broadcast_patch(patchwork)
 m0(:nx)=m0(:nx)+patchwork
 patchwork=0
 if(rank==0)patchwork=PH%c0
 call broadcast_patch(patchwork)
 c0(:nx)=c0(:nx)+patchwork
 state=0
 state(nx+1:nx+nuL)=reshape(raw0(:,lo:hi),[nuL])*C%out%mu
 startup=.true.
 if(rank==0)print *, 'NEW_BDF1_STARTUP'
endif
i=2
if(startup)i=1
call read_arg(12,path)
if(len_trim(path)==0)error stop 'exact monitor required'
if(rank==0)then
 call load_monitor(MON,trim(path),nx)
 monitor_enabled=.true.
endif
call read_arg(13,method)
incremental=trim(method)=='increment'.or.trim(method)=='extrapolate'
if(len_trim(method)>0.and..not.incremental.and.trim(method)/='standard')error stop 'unknown solve method'
if(incremental)then
 allocate(previous(nt),predictor(nt),delta_state(nt),inc_rhs(nt),inc_sol(nt),stress(nt),stress_fixed(nt))
 if(rank==0)then
  allocate(J0(nx,nx))
  J0=C%J-375._real64*PH%H
 endif
 call fixed_stress_action(stress_fixed)
endif
call read_arg(10,resume_prefix)
call read_arg(11,path)
resume_step=1
if(len_trim(path)>0)read(path,*)resume_step
if(incremental.and.(len_trim(resume_prefix)==0.or.resume_step<3))error stop 'increment requires BDF2 restart >=3'
call read_arg(14,gradpath)
call read_arg(15,path)
if(len_trim(path)>0)read(path,*)eta
if(.not.ieee_is_finite(eta).or.eta/=4._real64)error stop 'Stage15L requires eta=4'
call read_arg(16,preupdate)
if(len_trim(gradpath)==0.or.len_trim(preupdate)==0)error stop 'missing localized matrix or updated factor'
if(resume_step<100.or.laststep>40000.or.laststep<=resume_step.or..not.incremental)error stop 'invalid fixed-operator session range'
! Original operator through step 100; eta=4 from step 101 onward.
if(resume_step>=101)call activate_localized()
if(len_trim(resume_prefix)>0)then
 if(.not.startup)error stop 'resume requires S32 initial file'
 if(resume_step<1.or.resume_step>laststep)error stop 'invalid resume step'
 if(resume_step==1)then
  call read_checkpoint(resume_prefix,1,state)
  step=1
  bvec=rs*(250._real64*m0-c0-(fixed-125._real64*fm))
 else
  ! Verify last accepted BDF2 equation using its actual two previous states.
  ! For step 2 the history at t=0 is already supplied by S32 initialization.
  if(resume_step>=3)then
   call read_checkpoint(resume_prefix,resume_step-2,state)
   call history(state,m0,c0)
  endif
  call read_checkpoint(resume_prefix,resume_step-1,state)
  if(incremental)previous=state
  call history(state,m1,c1)
  call read_checkpoint(resume_prefix,resume_step,state)
  step=resume_step
  bvec=rs*(250._real64*(2*m1-.5_real64*m0)-(2*c1-c0)-fixed)
 endif
 call scaled_action_reference(state/cs,tmp)
 tmp=tmp-bvec
 relres=sqrt(wdot(tmp,tmp))/sqrt(wdot(bvec,bvec))
 patch_res=norm2(tmp(:nx))/max(norm2(bvec(:nx)),tiny(1._real64))
 if(rank==0)print *, 'CHECKPOINT_BDF_REPLAY',resume_step,relres,patch_res
 if(.not.ieee_is_finite(relres).or..not.ieee_is_finite(patch_res).or. &
    relres>1.e-11_real64.or.patch_res>1.e-8_real64)error stop 'checkpoint failed BDF equation gates'
 if(resume_step>1)then
  m0=m1;c0=c1
 endif
 call history(state,m1,c1)
 call check_monitor(state(:nx),resume_step)
 i=resume_step+1
endif
if(resume_step==100)call activate_localized()
! Startup is already at the audited accepted restart step. Never audit an uninitialized step.
call initialize_u3()
session_next=i
session_ready=.true.
end subroutine
subroutine advance_session()
 real(real64)::ts,t0,perf_values(7),block_values(7)
 ts=perf_now()
 perf_pre=0;perf_solve=0;perf_monitor=0;perf_history=0;perf_checkpoint=0;perf_port=0
 perf_inner=0;perf_patch=0
 block_times=0;block_counts=0;inverse_counts=0;u2cross=0;u2port=0
 u3_patch_seconds=0;u3_patch_calls=0;u3_j_seconds=0;u3_j_calls=0;u3_projection_seconds=0
if(.not.session_ready.or.session_next>laststep)error stop 'session not ready or finished'
step=session_next
 if(step==1)then
  bvec=rs*(250._real64*m0-c0-(fixed-125._real64*fm))
 else
  bvec=rs*(250._real64*(2*m1-.5_real64*m0)-(2*c1-c0)-fixed)
 endif
 bnorm=sqrt(wdot(bvec,bvec))
 sol=state/cs;failures=0;pcalls=0
 if(incremental)then
  ! Recenter the SAME BDF2 equation about the last accepted state.
  predictor=state
  delta_state=state-previous
  call homogeneous_mass(delta_state,inc_rhs)
  if(trim(method)=='extrapolate')then
   predictor=state+delta_state
   call raw_stress_action(predictor,stress)
   inc_rhs=rs*(-250._real64*inc_rhs-(2*c1-c0)-stress-stress_fixed)
  else
   call raw_stress_action(state,stress)
   inc_rhs=rs*(125._real64*inc_rhs-(2*c1-c0)-stress-stress_fixed)
  endif
  incnorm=sqrt(wdot(inc_rhs,inc_rhs))
  call scaled_action(predictor/cs,tmp)
  tmp=bvec-tmp-inc_rhs
  splitdef=sqrt(wdot(tmp,tmp))/max(incnorm,tiny(1._real64))
  if(rank==0)print *, 'INCREMENT_RHS',step,incnorm/bnorm,splitdef
  if(.not.ieee_is_finite(splitdef).or.splitdef>1.e-6_real64)error stop 'increment split identity failure'
  inc_sol=0
  ! Warm start the same linear system from the previous accepted increment.
  if(trim(perf_mode)/='legacy')call initial_increment_guess(delta_state/cs,inc_rhs,inc_sol)
  t0=perf_now()
  if(trim(perf_mode)=='legacy')then
   call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag)
  else
   if(u3augment.and.recycle_n>0)then
    call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag,wdots, &
      recycle_x(:,:recycle_n),recycle_ax(:,:recycle_n))
   else
    call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag,wdots)
   endif
  endif
  perf_solve=perf_now()-t0
  call scaled_action_reference(inc_sol,tmp)
  tmp=tmp-inc_rhs
  incres=sqrt(wdot(tmp,tmp))/max(incnorm,tiny(1._real64))
  if(rank==0)print *, 'INCREMENT_RESIDUAL',step,incres
  if(.not.ieee_is_finite(incres).or.incres>max(10*tol,1.e-12_real64))error stop 'increment residual gate'
  if(trim(perf_mode)/='legacy'.and.flag==0.and.failures==0)call recycle_insert(inc_sol)
  sol=predictor/cs+inc_sol
 else
  call fgmres(scaled_action,precondition,wdot,bvec,sol,restart,160,tol,0._real64,it,res,flag)
 endif
 call scaled_action_reference(sol,tmp)
 tmp=tmp-bvec
 relres=sqrt(wdot(tmp,tmp))/bnorm
 patch_res=norm2(tmp(:nx))/max(norm2(bvec(:nx)),tiny(1._real64))
 if(rank==0)print *, 'STEP',step,'ITERATIONS',it,'STATUS',flag,'SUBFAIL',failures,'RELRES',relres,'PATCH_RES',patch_res
 if(flag/=0.or.failures/=0.or..not.ieee_is_finite(relres).or..not.ieee_is_finite(patch_res).or. &
    relres>1.e-11_real64.or.patch_res>1.e-8_real64)then
  call comm_finish(.false.);return
 endif
 if(incremental)previous=state
 state=cs*sol
 t0=perf_now()
 call check_monitor(state(:nx),step)
 perf_monitor=perf_now()-t0
 t0=perf_now()
 if(len_trim(outpath)>0.and.checkpoint_due(step))then
  write(tag,'(i0)')rank
  write(path,'(a,i0,a,a,a)')trim(outpath)//'.step',step,'.rank',trim(tag),'.bin'
  open(newunit=iunit,file=trim(path),access='stream',form='unformatted',status='replace',convert='little_endian')
  write(iunit)nx,nuL,npL,lo,hi
  write(iunit)state
  close(iunit)
 endif
 perf_checkpoint=perf_now()-t0
 if(step>1)then
  m0=m1;c0=c1
 endif
 t0=perf_now()
 call history(state,m1,c1)
 perf_history=perf_now()-t0
 perf_values=[perf_now()-ts,perf_solve,perf_pre,perf_port,perf_monitor,perf_history,perf_checkpoint]
 call comm_max(perf_values)
 if(rank==0)write(*,'(a,1x,i0,7(1x,es16.8),2(1x,i0))') 'PERF_ADVANCE',step,perf_values,perf_inner,perf_patch
 block_values=block_times
 call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,7(1x,es16.8),3(1x,i0))') 'PERF_BLOCK',step,block_values,block_counts
 if(rank==0)write(*,'(a,1x,i0,4(1x,i0))') 'U2_INVERSES',step,inverse_counts
 block_values=0;block_values(1:2)=[u2cross,u2port]
 call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,2(1x,es16.8))') 'U2_KERNEL_TIMES',step,block_values(1:2)
 block_values=0;block_values(1:3)=[u3_patch_seconds,u3_j_seconds,u3_projection_seconds]
 call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,3(1x,es16.8),2(1x,i0))') 'U3_PROFILE',step,block_values(1:3),u3_patch_calls,u3_j_calls
 session_next=step+1
end subroutine
logical function checkpoint_due(k)
integer,intent(in)::k
checkpoint_due=checkpoint_stride<=3.or.modulo(k,checkpoint_stride)>=checkpoint_stride-2.or. &
 modulo(k,checkpoint_stride)==0.or.k>=laststep-2
end function
subroutine finish_session()
if(.not.session_ready.or.session_next/=laststep+1)error stop 'unfinished session'
if(rank==0)print '(a)','STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS'
session_ready=.false.
call comm_finish(.true.)
end subroutine
! Export the accepted exterior trial state including live interface and
! fixed boundary data. It remains in the solver's native P8/P6 representation.
! This is a copy, NOT a push into Nek5000 COMMON or a physical inner-solid field.
subroutine export_exterior(uu,pv,first,last,accepted_step)
real(real64),intent(out)::uu(:,:),pv(:,:)
integer,intent(out)::first,last,accepted_step
real(real64)::trace(ni)
integer::j,k,e
if(.not.session_ready)error stop 'no active session'
if(any(shape(uu)/=[nu,hi-lo+1]).or.any(shape(pv)/=[nn,hi-lo+1]))error stop 'export shape'
trace=matmul(C%T,state(:nx))
uu=reshape(state(nx+1:nx+nuL)*C%out%mu,[nu,hi-lo+1])+fixedu(:,lo:hi)
pv=reshape(state(nx+nuL+1:)*C%out%mp,[nn,hi-lo+1])
do e=1,hi-lo+1
 do j=1,nu
  k=pu(j,lo+e-1)
  if(k>0)uu(j,e)=trace(k)
 enddo
 do j=1,nn
  k=pp(j,lo+e-1)
  if(k>0)pv(j,e)=trace(k)
 enddo
enddo
first=lo;last=hi;accepted_step=session_next-1
end subroutine
subroutine check_monitor(a,k)
real(real64),intent(in)::a(nx)
integer,intent(in)::k
real(real64)::v(12),bad(1)
bad=0
if(rank==0)then
 if(.not.monitor_enabled)error stop 'missing rank-zero exact monitor'
 call monitor_values(MON,a,v)
 write(*,'(a,1x,i0,12(1x,es24.16))') 'EXACT_WALL_FORCE_CLOSURE',k,v
 flush(6)
 if(maxval(v(1:2))>1.e-4_real64.or.maxval(v(3:4))>1.e-3_real64.or.v(10)>1.e-8_real64)bad=1
endif
call comm_max(bad)
if(bad(1)>0)then
 call comm_finish(.false.)
 error stop 'exact physical acceptance failed'
endif
end subroutine
subroutine activate_localized()
! coupled_apply uses the replicated C%J on EVERY rank.
! J0 is required only by rank zero in raw_stress_action.
 allocate(Gadd(nx,nx))
 open(newunit=iunit,file=trim(gradpath),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
 read(iunit)nx2
 if(nx2/=nx)error stop 'grad-div shape'
 read(iunit)Gadd
 close(iunit)
 if(.not.all(ieee_is_finite(Gadd)))error stop 'nonfinite grad-div matrix'
 C%J=C%J+eta*Gadd
 if(rank==0)J0=J0+eta*Gadd
 deallocate(Gadd)
 if(rank==0)print *, 'LOCALIZED_VOLUME_GRADDIV',eta
open(newunit=iunit,file=trim(preupdate),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
read(iunit)nx2,expected
if(nx2/=nx.or.expected/=eta)error stop 'updated patch factor metadata mismatch'
read(iunit)K,LUpatch,piv
close(iunit)
if(.not.all(ieee_is_finite(K)).or..not.all(ieee_is_finite(LUpatch)))error stop 'invalid updated patch factor'
if(rank==0)print *, 'UPDATED_PATCH_SCHUR_FACTOR',eta
end subroutine
subroutine read_checkpoint(prefix,k,a)
character(*),intent(in)::prefix
integer,intent(in)::k
real(real64),intent(out)::a(nt)
character(1024)::fname
character(32)::rstr
integer::iu,ios,h(5)
integer(int64)::bytes
real(real64)::delta(1),patch(nx),shared_u(nuL),shared_p(npL)
write(rstr,'(i0)')rank
write(fname,'(a,i0,a,a,a)')trim(prefix)//'.step',k,'.rank',trim(rstr),'.bin'
open(newunit=iu,file=trim(fname),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
inquire(unit=iu,size=bytes)
if(bytes/=20_int64+8_int64*nt)error stop 'checkpoint byte count mismatch'
read(iu,iostat=ios)h
if(ios/=0)error stop 'checkpoint header read failure'
if(any(h/=[nx,nuL,npL,lo,hi]))error stop 'checkpoint partition mismatch'
read(iu,iostat=ios)a
close(iu)
if(ios/=0)error stop 'checkpoint payload read failure'
delta(1)=0
if(.not.all(ieee_is_finite(a)))delta(1)=1
call comm_max(delta)
if(delta(1)>0)error stop 'checkpoint nonfinite state'
patch=0
if(rank==0)patch=a(:nx)
call broadcast_patch(patch)
delta(1)=maxval(abs(a(:nx)-patch))/max(1._real64,maxval(abs(patch)))
call comm_max(delta)
if(delta(1)>1.e-13_real64)error stop 'checkpoint patch replication mismatch'
! Do not repair corrupted data. Check free trial-vector replicas.
shared_u=a(nx+1:nx+nuL)
shared_p=a(nx+nuL+1:)
call sum_outer_gs(C%out%hu,shared_u,nuL)
call sum_outer_gs(C%out%hp,shared_p,npL)
delta(1)=max(maxval(abs(shared_u*C%out%invu-a(nx+1:nx+nuL))), &
             maxval(abs(shared_p*C%out%invp-a(nx+nuL+1:))))/max(1._real64,maxval(abs(a(nx+1:))))
delta(1)=max(delta(1),maxval(abs(a(nx+1:nx+nuL)*(1-C%out%mu))), &
                     maxval(abs(a(nx+nuL+1:)*(1-C%out%mp))))
call comm_max(delta)
if(delta(1)>1.e-12_real64)error stop 'checkpoint shared/masked coordinate mismatch'
if(rank==0)print *, 'CHECKPOINT_STATE_PASS',k,delta(1)
end subroutine
subroutine broadcast_patch(a)
real(real64),intent(inout)::a(:)
real(real64)::work(size(a))
call gop(a,work,'+  ',size(a))
end subroutine
subroutine port_rows(fu,fp,include_pressure,port)
real(real64),intent(in)::fu(:),fp(:)
logical,intent(in)::include_pressure
real(real64),intent(out)::port(nx)
real(real64)::r(ni),work(ni)
integer i,j
r=0
do i=1,nuL
 j=C%pu(i)
 if(j>0)r(j)=r(j)+C%out%invu(i)*fu(i)
enddo
if(include_pressure)then
 do i=1,npL
  j=C%pp(i)
  if(j>0)r(j)=r(j)+C%out%invp(i)*fp(i)
 enddo
endif
call gop(r,work,'+  ',ni)
port=matmul(transpose(C%S),r)
end subroutine
subroutine exterior_history(uu,m,c0)
use stage14_tensor_gs,only:outer_apply
real(real64),intent(in)::uu(nuL)
real(real64),intent(out)::m(nt),c0(nt)
real(real64)::fu0(nuL),fp0(npL),zero(npL)
zero=0;m=0;c0=0
call outer_apply(C%out,uu,zero,fu0,fp0,0._real64,0._real64,1._real64,0,.false.)
call port_rows(fu0,fp0,.false.,m(:nx))
m(nx+1:nx+nuL)=fu0*C%out%mu
call outer_apply(C%out,uu,zero,fu0,fp0,0._real64,0._real64,0._real64,1,.false.)
call port_rows(fu0,fp0,.false.,c0(:nx))
c0(nx+1:nx+nuL)=fu0*C%out%mu
end subroutine
subroutine history(a,m,c0)
real(real64),intent(in)::a(nt)
real(real64),intent(out)::m(nt),c0(nt)
real(real64)::uu(nuL),trace(ni),pm(nx),pc(nx),dd,dm(1)
integer i,j
trace=matmul(C%T,a(:nx));uu=a(nx+1:nx+nuL)*C%out%mu+reshape(fixedu(:,lo:hi),[nuL])
do i=1,nuL
 j=C%pu(i)
 if(j>0)uu(i)=trace(j)
enddo
call exterior_history(uu,m,c0)
pm=0;pc=0;dd=0
if(rank==0)call patch_mc(PH,a(:nx),pm,pc,dd)
dm(1)=dd;call comm_max(dm)
if(rank==0)print *, 'PATCH_MASS_REPLAY',dm(1)
if(dm(1)>1.e-9_real64)error stop 'patch mass replay failed'
call broadcast_patch(pm);call broadcast_patch(pc)
m(:nx)=m(:nx)+pm;c0(:nx)=c0(:nx)+pc
end subroutine
subroutine fixed_action(y)
use stage14_tensor_gs,only:outer_apply
real(real64),intent(out)::y(nt)
real(real64)::fu0(nuL),fp0(npL),zero(npL),uu(nuL)
zero=0;uu=reshape(fixedu(:,lo:hi),[nuL])
call outer_apply(C%out,uu,zero,fu0,fp0,.02_real64,1._real64,375._real64,0,.false.)
call port_rows(fu0,fp0,.true.,y(:nx))
y(nx+1:nx+nuL)=fu0*C%out%mu;y(nx+nuL+1:)=fp0*C%out%mp
end subroutine
function wdot(a,b) result(d)
real(real64),intent(in)::a(:),b(:)
real(real64)::d
d=coupled_dot(C,a(:nx),a(nx+1:nx+nuL),a(nx+nuL+1:),b(:nx),b(nx+1:nx+nuL),b(nx+nuL+1:))
end function
! Recycle image-space directions only for this fixed BDF2 operator.
! Both projection and previous increment are merely initial guesses.
subroutine initial_increment_guess(warm,rhs,guess)
 real(real64),intent(in)::warm(:),rhs(:)
 real(real64),intent(out)::guess(:)
 real(real64)::r(size(rhs)),g(size(rhs)),h(recycle_cap),best,err
 guess=0;best=wdot(rhs,rhs)
 call scaled_action(warm,r);r=rhs-r
 err=wdot(r,r)
 if(ieee_is_finite(err).and.err<best)then
  guess=warm;best=err
 endif
 if(recycle_n>0)then
  call wdots(recycle_ax(:,:recycle_n),rhs,h(:recycle_n))
  g=matmul(recycle_x(:,:recycle_n),h(:recycle_n))
  call scaled_action(g,r);r=rhs-r
  err=wdot(r,r)
  if(ieee_is_finite(err).and.err<best)then
   guess=g;best=err
  endif
  if(u2predict)then
   call scaled_action(warm,r);r=rhs-r
   call wdots(recycle_ax(:,:recycle_n),r,h(:recycle_n))
   g=warm+matmul(recycle_x(:,:recycle_n),h(:recycle_n))
   call scaled_action(g,r);r=rhs-r
   err=wdot(r,r)
   if(ieee_is_finite(err).and.err<best)guess=g
  endif
 endif
end subroutine
subroutine recycle_insert(xnew)
 real(real64),intent(in)::xnew(:)
 real(real64)::v(size(xnew)),av(size(xnew)),h(recycle_cap),bn,an
 integer::j
 if(.not.allocated(recycle_x))allocate(recycle_x(size(xnew),recycle_cap),recycle_ax(size(xnew),recycle_cap))
 v=xnew
 call scaled_action(v,av)
 bn=sqrt(max(0._real64,wdot(av,av)))
 if(.not.ieee_is_finite(bn).or.bn<=tiny(bn))return
 if(recycle_n>0)then
  do j=1,2
   call wdots(recycle_ax(:,:recycle_n),av,h(:recycle_n))
   av=av-matmul(recycle_ax(:,:recycle_n),h(:recycle_n))
   v=v-matmul(recycle_x(:,:recycle_n),h(:recycle_n))
  enddo
 endif
 an=sqrt(max(0._real64,wdot(av,av)))
 ! Drop nearly dependent image vectors (avoid amplified cancellation).
 if(.not.ieee_is_finite(an).or.an<=1.e-5_real64*bn)return
 if(recycle_n==recycle_cap)then
  recycle_x(:,:recycle_cap-1)=recycle_x(:,2:recycle_cap)
  recycle_ax(:,:recycle_cap-1)=recycle_ax(:,2:recycle_cap)
  recycle_n=recycle_cap-1
 endif
 recycle_n=recycle_n+1
 recycle_x(:,recycle_n)=v/an;recycle_ax(:,recycle_n)=av/an
end subroutine
subroutine wdots(v,w,h)
 real(real64),intent(in)::v(:,:),w(:)
 real(real64),intent(out)::h(:)
 real(real64)::work(size(h)),wu(nuL),wp(npL)
 integer::j
 wu=C%out%invu*C%out%mu*w(nx+1:nx+nuL)
 wp=C%out%invp*C%out%mp*w(nx+nuL+1:)
 do j=1,size(h)
  h(j)=dot_product(wu,v(nx+1:nx+nuL,j))+dot_product(wp,v(nx+nuL+1:,j))
  if(rank==0)h(j)=h(j)+dot_product(w(:nx),v(:nx,j))
 enddo
 call gop(h,work,'+  ',size(h))
end subroutine
subroutine raw_action(a,b)
real(real64),intent(in)::a(:)
real(real64),intent(out)::b(:)
call coupled_apply(C,a(:nx),a(nx+1:nx+nuL),a(nx+nuL+1:),b(:nx),b(nx+1:nx+nuL),b(nx+nuL+1:),375._real64)
end subroutine
subroutine homogeneous_mass(a,m)
use stage14_tensor_gs,only:outer_apply
real(real64),intent(in)::a(nt)
real(real64),intent(out)::m(nt)
real(real64)::uu(nuL),trace(ni),pm(nx),fu0(nuL),fp0(npL),zero(npL)
integer i,j
trace=matmul(C%T,a(:nx))
uu=a(nx+1:nx+nuL)*C%out%mu
do i=1,nuL
 j=C%pu(i)
 if(j>0)uu(i)=trace(j)
enddo
zero=0;m=0
call outer_apply(C%out,uu,zero,fu0,fp0,0._real64,0._real64,1._real64,0,.false.)
call port_rows(fu0,fp0,.false.,m(:nx))
m(nx+1:nx+nuL)=fu0*C%out%mu
pm=0
if(rank==0)pm=matmul(PH%H,a(:nx))
call broadcast_patch(pm)
m(:nx)=m(:nx)+pm
end subroutine
subroutine raw_stress_action(a,b)
use stage14_tensor_gs,only:outer_apply
real(real64),intent(in)::a(nt)
real(real64),intent(out)::b(nt)
real(real64)::uu(nuL),pv(npL),trace(ni),fu0(nuL),fp0(npL),port(nx),px(nx)
integer i,j
trace=matmul(C%T,a(:nx))
uu=a(nx+1:nx+nuL)*C%out%mu
pv=a(nx+nuL+1:)*C%out%mp
do i=1,nuL
 j=C%pu(i)
 if(j>0)uu(i)=trace(j)
enddo
do i=1,npL
 j=C%pp(i)
 if(j>0)pv(i)=trace(j)
enddo
call outer_apply(C%out,uu,pv,fu0,fp0,.02_real64,1._real64,0._real64,0,.false.)
call port_rows(fu0,fp0,.true.,port)
px=0
if(rank==0)px=matmul(J0,a(:nx))
call broadcast_patch(px)
b(:nx)=px+port
b(nx+1:nx+nuL)=fu0*C%out%mu
b(nx+nuL+1:)=fp0*C%out%mp
end subroutine
subroutine fixed_stress_action(b)
use stage14_tensor_gs,only:outer_apply
real(real64),intent(out)::b(nt)
real(real64)::uu(nuL),zero(npL),fu0(nuL),fp0(npL)
uu=reshape(fixedu(:,lo:hi),[nuL]);zero=0
call outer_apply(C%out,uu,zero,fu0,fp0,.02_real64,1._real64,0._real64,0,.false.)
call port_rows(fu0,fp0,.true.,b(:nx))
b(nx+1:nx+nuL)=fu0*C%out%mu
b(nx+nuL+1:)=fp0*C%out%mp
end subroutine
subroutine scaled_action(a,b)
real(real64),intent(in)::a(:)
real(real64),intent(out)::b(:)
real(real64)::m(nt)
call raw_action(cs*a,b)
if(startup.and.step==1)then
 call homogeneous_mass(cs*a,m)
 b=b-125._real64*m
endif
b=rs*b
end subroutine
subroutine outer_pre(a,b)
real(real64)::a(:),b(:)
real(real64)::hu(nuL),q(npL),g0(npL),w(npL),f0(nuL),z0(nuL),zu(nuL),zp(npL)
integer f,oldmode
real(real64)::t0
zu=0;zp=0
perf_inner=perf_inner+4
call apply_inverse(bh,a(:nuL),hu,f);failures=failures+f
t0=perf_now()
if(u2kernels)then
 call outer_div_only(C%out,hu,g0)
else
 call outer_apply(C%out,hu,zp,f0,g0,.02_real64,1._real64,375._real64,0,.true.)
endif
u2cross=u2cross+perf_now()-t0
g0=g0-a(nuL+1:)
call apply_inverse(bm,g0,q,f);failures=failures+f
call apply_inverse(bk,g0,w,f);failures=failures+f
q=1.04_real64*q+375._real64*w
t0=perf_now()
if(u2kernels)then
 call outer_grad_only(C%out,q,f0)
else
 call outer_apply(C%out,zu,q,f0,g0,.02_real64,1._real64,375._real64,0,.true.)
endif
u2cross=u2cross+perf_now()-t0
oldmode=bh%inverse_mode
if(u2correction/=0)bh%inverse_mode=u2correction
call apply_inverse(bh,f0,z0,f);failures=failures+f
bh%inverse_mode=oldmode
b=[hu-z0,q]
end subroutine
subroutine precondition(a,b)
real(real64),intent(in)::a(:)
real(real64),intent(out)::b(:)
real(real64)::r(nt),v(nt),w(nt),dx(nx),delta(nx),rv(nx)
integer f
real(real64)::ts,t0
ts=perf_now()
r=a/rs;v=0
call outer_pre(r(nx+1:),v(nx+1:))
t0=perf_now()
if(u2direct)then
 call exterior_to_patch(C,v(nx+1:nx+nuL),v(nx+nuL+1:),w(:nx))
else
 call raw_action(v,w)
endif
u2port=u2port+perf_now()-t0
rv=r(:nx)-w(:nx)
! Keep original logical two inverse applications in PERF_ADVANCE for compatibility.
! U3_PROFILE identifies actual implementation and calls.
perf_patch=perf_patch+2
call u3_patch_apply(K,LUpatch,piv,row,col,rv,dx)
b(:nx)=dx
if(trim(perf_mode)=='triangular')then
 ! Lower block preconditioner, with the exact original global action retained.
 b(nx+1:)=v(nx+1:)
else
 t0=perf_now()
 if(trim(perf_mode)=='exact')then
  call patch_to_outer(C,dx,w(nx+1:nx+nuL),w(nx+nuL+1:))
 else
  v=0;v(:nx)=dx
  call raw_action(v,w)
 endif
 perf_port=perf_port+perf_now()-t0
 call outer_pre(r(nx+1:)-w(nx+1:),b(nx+1:))
endif
b=b/cs
pcalls=pcalls+1
perf_pre=perf_pre+perf_now()-ts
if(rank==0.and.ne>1000.and.trim(perf_mode)=='legacy')then
 print *,"PRECONDITION_CALL",pcalls,"SUBFAIL",failures
 flush(6)
endif
end subroutine
! Runtime audit against the unchanged full operator, including real port maps.
subroutine audit_u2_kernels()
 real(real64)::u0(nuL),p0(npL),f0(nuL),p1(npL),f1(nuL),p2(npL),z0(nuL),zp(npL),x0(nx),x1(nx),x2(nx),errs(3)
 integer::k
 logical::ok
 call audit_port_labels(C,ok)
 u2direct=ok
 if(rank==0)print *, 'U2_PORT_DIRECT',u2direct
 ! If the label contract is not met, retain the original reaction evaluation.
 z0=0;zp=0;x0=0
 do k=1,2
  if(k==1)then
   u0=known(nx+1:nx+nuL)*C%out%mu;p0=known(nx+nuL+1:)*C%out%mp
  else
   u0=sin(real(reshape(lu(:,lo:hi),[nuL]),real64))*C%out%mu
   p0=cos(real(reshape(lp(:,lo:hi),[npL]),real64))*C%out%mp
  endif
  call outer_apply(C%out,u0,zp,f0,p1,.02_real64,1._real64,375._real64,0,.true.)
  call outer_div_only(C%out,u0,p2)
  errs(1)=maxval(abs(p1-p2))/max(1._real64,maxval(abs(p1)))
  call outer_apply(C%out,z0,p0,f0,p1,.02_real64,1._real64,375._real64,0,.true.)
  call outer_grad_only(C%out,p0,f1)
  errs(2)=maxval(abs(f0-f1))/max(1._real64,maxval(abs(f0)))
  call coupled_apply(C,x0,u0,p0,x1,f0,p1,375._real64)
  if(u2direct)then
   call exterior_to_patch(C,u0,p0,x2)
  else
   x2=x1
  endif
  errs(3)=maxval(abs(x1-x2))/max(1._real64,maxval(abs(x1)))
  call comm_max(errs)
  if(rank==0)print *, 'U2_KERNEL_AUDIT',k,errs
  if(any(.not.ieee_is_finite(errs)).or.maxval(errs)>5.e-12_real64)error stop 'U2 kernel audit failed'
 enddo
end subroutine
! Original replicated operator independently verifies all accepted residuals.
subroutine scaled_action_reference(a,b)
 real(real64),intent(in)::a(:)
 real(real64),intent(out)::b(:)
 logical::saved
 saved=u3_split_j;u3_split_j=.false.
 call scaled_action(a,b)
 u3_split_j=saved
end subroutine
subroutine initialize_u3()
 real(real64)::rv(nx),zref(nx),znew(nx),e(nx),a(nt),b(nt),d(nt),errs(4),t(1),rr,dr,den
 integer::probe,l,saved
 logical::split
 if(rank==0)write(*,'(a,1x,a,1x,i0,1x,l1)') 'U3_MODE',trim(u3mode),u3pmode,u3augment
 u3_jlo=rank*nx/nproc+1;u3_jhi=(rank+1)*nx/nproc
 split=u3pmode/=0
 call u3_patch_init(LUpatch,piv,rank,nproc,u3pmode)
 t(1)=u3_inverse_seconds;call comm_max(t)
 if(rank==0)print *, 'U3_INVERSE_SETUP_SECONDS',t(1)
 ! Audit actual localized patch factor and target J with known + deterministic probes.
 saved=u3_patch_mode
 do probe=1,3
  e=[(sin(real(l*(probe+1),real64)),l=1,nx)]
  if(probe==1)then
   rv=matmul(K,known(:nx))
  else if(probe==2)then
   rv=e/row
  else
   rv=matmul(K,col*e)
  endif
  u3_patch_mode=0;call u3_patch_apply(K,LUpatch,piv,row,col,rv,zref)
  u3_patch_mode=saved;call u3_patch_apply(K,LUpatch,piv,row,col,rv,znew)
  den=max(norm2(row*rv),tiny(1._real64))
  rr=norm2(row*(rv-matmul(K,zref)))/den
  dr=norm2(row*(rv-matmul(K,znew)))/den
  errs(1)=norm2((znew-zref)/col)/max(norm2(zref/col),tiny(1._real64))
  errs(2)=dr/max(1.e-8_real64,100._real64*rr)
  a=known/cs
  if(probe>1)then
   a(:nx)=e
   a(nx+1:nx+nuL)=sin(real(reshape(lu(:,lo:hi),[nuL]),real64))*C%out%mu
   a(nx+nuL+1:)=cos(real(reshape(lp(:,lo:hi),[npL]),real64))*C%out%mp
  endif
  u3_split_j=.false.;call scaled_action(a,b)
  u3_split_j=split;call scaled_action(a,d)
  errs(3)=maxval(abs(b-d))/max(1._real64,maxval(abs(b)))
  errs(4)=norm2(b(:nx)-d(:nx))/max(1._real64,norm2(b(:nx)))
  call comm_max(errs)
  if(rank==0)print *, 'U3_STARTUP_AUDIT',probe,errs
  if(any(.not.ieee_is_finite(errs)).or.errs(1)>1.e-6_real64.or.errs(2)>1._real64.or.maxval(errs(3:4))>5.e-12_real64) &
   error stop 'U3 startup audit failure'
 enddo
 u3_split_j=split
end subroutine
end module
