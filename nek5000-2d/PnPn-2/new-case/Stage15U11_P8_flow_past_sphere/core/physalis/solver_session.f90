! Run with actual GSLIB+MPI or separate serial-only test harness.
module solver_gate_context
use iso_fortran_env,only: real64,int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use stage14_dist_assembly, only: sum_outer_gs
use stage15_monitor, only: wall_monitor,load_monitor,monitor_values
use stage14_coupled_gs
use stage14_tensor_gs,only: outer_init,outer_div_only,outer_grad_only,u4_bank_active, &
 u4_bank_init,u4_bank_calls,u4_cross_calls,u4_bank_s,u4_outer_s,u4_outer_gs_s,u4_cross_s
use smoke_comm
use stage14_fgmres, only: fgmres,u3_projection_seconds,u5_reuse,u5_attempt,u5_accept,u5_used,u5_cycles, &
 u5_project_s,u5_ratio,u5_reset
use stage15u6_predict,only:predict_history,history_push,history_guess
use stage15u3_patch, only: u3_patch_init,u3_patch_apply,u3_patch_mode,u3_patch_seconds,u3_patch_calls,u3_inverse_seconds
use stage14o_lu, only: patch_lu_solve
use stage14o_pre, only: block, read_block, apply_inverse, configure_inverse, enable_fast_block, block_times, block_counts, inverse_counts
use stage14q_history, only: patch_history,load_history,patch_mc
use stage14p_coarse,only:u4_coarse_init,u4_coarse_apply,u4_coarse_root
use stage14o_pre,only:pre,u4_fuse,u4_use_cache,u4_fused_calls,u4_coarse_calls, &
 u7_xxt_init,u7_xxt_free,u7_xxt_active,u7_xxt_calls,u7_xxt_seconds
use stage15u3_patch,only:u7_patch_init,u7_patch_fused,u7_patch_setup_s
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
character(32)::u4mode='reference',u5mode='reference'
logical::u5_cheap_upper=.false.
character(32)::u6mode='reference',u7mode='reference',u8mode='reference'
type(predict_history)::u6hist
real(real64),allocatable::u6_image(:)
integer::u6_accept=0,u6_order=0,u6_attempt=0,u6_fast_actions=0
real(real64)::u6_guess_s=0,u6_ratio=1
logical::u4_bank=.false.,u4_cache=.false.,u4_upper=.false.
real(real64)::u4_upper_s=0
integer::u4_upper_calls=0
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
call initialize_u4()
call initialize_u5()
call initialize_u6()
call initialize_u7()
call initialize_u8()
call u10r_metadata_audit()
session_next=i
session_ready=.true.
end subroutine
subroutine advance_session()
 real(real64)::ts,t0,perf_values(7),block_values(7)
 ts=perf_now()
 perf_pre=0;perf_solve=0;perf_monitor=0;perf_history=0;perf_checkpoint=0;perf_port=0
 perf_inner=0;perf_patch=0
 block_times=0;block_counts=0;inverse_counts=0;u2cross=0;u2port=0
 u7_xxt_calls=0;u7_xxt_seconds=0
 u8_trace_calls=0;u8_reaction_calls=0;u8_trace_s=0;u8_reaction_s=0
 u3_patch_seconds=0;u3_patch_calls=0;u3_j_seconds=0;u3_j_calls=0;u3_projection_seconds=0
 u4_bank_calls=0;u4_cross_calls=0;u4_bank_s=0;u4_outer_s=0;u4_outer_gs_s=0;u4_cross_s=0
 u4_fused_calls=0;u4_coarse_calls=0;u4_upper_calls=0;u4_upper_s=0
 u5_attempt=0;u5_accept=0;u5_used=0;u5_cycles=0;u5_project_s=0;u5_ratio=1
 u6_accept=0;u6_attempt=0;u6_order=0;u6_fast_actions=0;u6_guess_s=0;u6_ratio=1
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
  if(trim(u6mode)=='reference')then
   if(trim(perf_mode)/='legacy')call initial_increment_guess(delta_state/cs,inc_rhs,inc_sol)
  else
   call u6_initial_guess(delta_state/cs,inc_rhs,inc_sol)
  endif
  t0=perf_now()
  if(trim(perf_mode)=='legacy')then
   call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag)
  else
   if(u3augment.and.recycle_n>0)then
    call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag,wdots, &
      recycle_x(:,:recycle_n),recycle_ax(:,:recycle_n))
   else
    call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag,wdots, &
      canonical=u10r_canonical_trial)
   endif
  endif
  perf_solve=perf_now()-t0
  call scaled_action_reference(inc_sol,tmp)
  if(trim(u6mode)/='reference')u6_image=tmp
  tmp=tmp-inc_rhs
  incres=sqrt(wdot(tmp,tmp))/max(incnorm,tiny(1._real64))
  if(rank==0)print *, 'INCREMENT_RESIDUAL',step,incres
  if(.not.ieee_is_finite(incres).or.incres>max(10*tol,1.e-12_real64))error stop 'increment residual gate'
  if(trim(perf_mode)/='legacy'.and.flag==0.and.failures==0)then
   if(trim(u6mode)=='reference')then
    call recycle_insert(inc_sol)
   else
    call recycle_insert(inc_sol,u6_image)
   endif
  endif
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
 ! Audit the actual candidate without changing it. Never repair accepted history.
 tmp=cs*sol
 call u10r_check_trial(tmp,step)
 if(incremental)previous=state
 state=tmp
 t0=perf_now()
 call check_monitor(state(:nx),step)
 if(trim(u6mode)=='history'.or.trim(u6mode)=='affine')call history_push(u6hist,inc_sol,u6_image)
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
 block_values=0
 block_values(1:5)=[u4_bank_s,u4_outer_s,u4_outer_gs_s,u4_cross_s,u4_upper_s]
 call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,5(1x,es16.8),5(1x,i0))') 'U4_PROFILE',step,block_values(1:5), &
 u4_bank_calls,u4_cross_calls,u4_fused_calls,u4_coarse_calls,u4_upper_calls
 block_values=0;block_values(1)=u5_project_s;call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,4(1x,i0),2(1x,es16.8))') 'U5_PROFILE',step, &
 u5_attempt,u5_accept,u5_used,u5_cycles,block_values(1),u5_ratio
 block_values=0;block_values(1)=u6_guess_s;call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,4(1x,i0),2(1x,es16.8))') 'U6_PROFILE',step, &
  u6_attempt,u6_accept,u6_order,u6_fast_actions,block_values(1),u6_ratio
 block_values=0;block_values(1)=u7_xxt_seconds;call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,2(1x,i0),1x,es16.8)') 'U7_PROFILE',step,u7_xxt_calls,merge(u3_patch_calls,0,u7_patch_fused),block_values(1)
 block_values=0;block_values(1:2)=[u8_trace_s,u8_reaction_s];call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,2(1x,i0),2(1x,es16.8))') 'U8_PROFILE',step,u8_trace_calls,u8_reaction_calls,block_values(:2)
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
call u7_xxt_free(bk)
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
call u8_trace(C,state(:nx),trace)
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
call u10r_check_trial(a,k,.true.)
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
call u8_reduce_reaction(C,r,port)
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
call u8_trace(C,a(:nx),trace);uu=a(nx+1:nx+nuL)*C%out%mu+reshape(fixedu(:,lo:hi),[nuL])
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
subroutine recycle_insert(xnew,image)
 real(real64),intent(in)::xnew(:)
 real(real64),intent(in),optional::image(:)
 real(real64)::v(size(xnew)),av(size(xnew)),h(recycle_cap),bn,an
 integer::j
 if(.not.allocated(recycle_x))allocate(recycle_x(size(xnew),recycle_cap),recycle_ax(size(xnew),recycle_cap))
 v=xnew
 if(present(image))then
  av=image
 else
  call scaled_action(v,av)
 endif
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
call u8_trace(C,a(:nx),trace)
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
call u8_trace(C,a(:nx),trace)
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
integer f,old_bk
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
 if(u4_upper)then
  ! A_ep maps patch trial state to free exterior rows. Right upper block
  ! correction uses the SAME approximate exterior inverse; physical A unchanged.
  t0=perf_now()
  call patch_to_outer(C,dx,w(nx+1:nx+nuL),w(nx+nuL+1:))
  old_bk=bk%inverse_mode
  if(u5_cheap_upper)bk%inverse_mode=3
  call outer_pre(w(nx+1:),v(nx+1:))
  bk%inverse_mode=old_bk
  b(nx+1:)=b(nx+1:)-v(nx+1:)
  u4_upper_calls=u4_upper_calls+1;u4_upper_s=u4_upper_s+perf_now()-t0
 endif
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
 logical::saved,bank_saved,trace_saved,reaction_saved
 trace_saved=u8_trace_active;reaction_saved=u8_reaction_active
 u8_trace_active=.false.;u8_reaction_active=.false.
 saved=u3_split_j;u3_split_j=.false.
 bank_saved=u4_bank_active;u4_bank_active=.false.
 call scaled_action(a,b)
 u3_split_j=saved;u4_bank_active=bank_saved
 u8_trace_active=trace_saved;u8_reaction_active=reaction_saved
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
subroutine initialize_u4()
 use stage14p_coarse,only:coarse_solve
 real(real64)::a(nt),b(nt),d(nt),v(nuL),v2(nuL),p0(npL),p1(npL),p2(npL),x0(nx),x1(nx),e(7),t(2),t0
 real(real64)::c0(bk%ng),c1(bk%ng),rhs(bk%n,bk%ne),z0(bk%n,bk%ne),z1(bk%n,bk%ne),multcheck(bk%n,bk%ne)
 integer::probe,l,stat
 call get_environment_variable('PHYSALIS_U4_MODE',u4mode,status=stat)
 if(stat/=0)u4mode='reference'
 if(trim(u3mode)/='cached')error stop 'U4 requires verified U3 cached baseline'
 select case(trim(u4mode))
 case('reference')
 case('bank')
  u4_bank=.true.
 case('coarse')
  u4_cache=.true.
 case('combined','block')
  u4_bank=.true.;u4_cache=.true.
 case default
  error stop 'unknown U4 mode'
 end select
 u4_upper=trim(u4mode)=='block'
 ! GS fusion is an exact algebraic change, only for bank/combined/block.
 if(rank==0)write(*,'(a,1x,a,3(1x,l1),1x,i0)') 'U4_MODE',trim(u4mode),u4_bank,u4_cache,u4_upper,bk%ng
 t=0
 if(u4_bank)then
  t0=perf_now();call u4_bank_init(C%out);t(1)=perf_now()-t0
 endif
 if(u4_cache)then
  t0=perf_now();call choose_u4_coarse();t(2)=perf_now()-t0
 endif
 call comm_max(t)
 if(rank==0)print *, 'U4_SETUP_SECONDS',t
 ! Confirm multiplicity is exactly the inverse of GS replica count.
 ! No assumptions about a mask being constant across replicas are needed.
 multcheck=1;call sum_outer_gs(bk%handle,multcheck,size(multcheck))
 do probe=1,3
  a=known/cs
  if(probe>1)then
   a(:nx)=[(sin(real(l*probe,real64)),l=1,nx)]
   a(nx+1:nx+nuL)=sin(real(reshape(lu(:,lo:hi),[nuL]),real64)*probe)*C%out%mu
   a(nx+nuL+1:)=cos(real(reshape(lp(:,lo:hi),[npL]),real64)*probe)*C%out%mp
  endif
  u4_bank_active=.false.;call scaled_action(a,b)
  call outer_div_only(C%out,a(nx+1:nx+nuL),p1)
  call outer_grad_only(C%out,a(nx+nuL+1:),v)
  u4_bank_active=u4_bank;call scaled_action(a,d)
  call outer_div_only(C%out,a(nx+1:nx+nuL),p2)
  call outer_grad_only(C%out,a(nx+nuL+1:),v2)
  e(1)=maxval(abs(b-d))/max(1._real64,maxval(abs(b)))
  e(2)=norm2(b(:nx)-d(:nx))/max(1._real64,norm2(b(:nx)))
  e(3)=max(maxval(abs(p1-p2))/max(1._real64,maxval(abs(p1))),maxval(abs(v-v2))/max(1._real64,maxval(abs(v))))
  c0=[(sin(real(l*probe,real64)),l=1,bk%ng)];c1=c0
  call coarse_solve(bk%cf,c0)
  if(u4_cache)then
   call u4_coarse_apply(bk%cf,c1)
  else
   call coarse_solve(bk%cf,c1)
  endif
  e(4)=norm2(c0-c1)/max(norm2(c0),tiny(1._real64))
  rhs=reshape(a(nx+nuL+1:),shape(rhs))*bk%mask
  u4_use_cache=.false.;u4_fuse=.false.;call pre(bk,rhs,z0)
  u4_use_cache=u4_cache;u4_fuse=u4_bank;call pre(bk,rhs,z1)
  e(5)=norm2(z0-z1)/max(norm2(z0),tiny(1._real64))
  e(6)=maxval(abs(bk%mult*multcheck-1._real64))
  ! Independently audit the exact patch-to-exterior map used by the upper correction.
  u4_bank_active=.false.;v=0;p0=0
  call coupled_apply(C,a(:nx)*cs(:nx),v,p0,x0,v2,p1,375._real64)
  call patch_to_outer(C,a(:nx)*cs(:nx),v,p2)
  e(7)=max(maxval(abs(v-v2))/max(1._real64,maxval(abs(v2))), &
   maxval(abs(p2-p1))/max(1._real64,maxval(abs(p1))))
  call comm_max(e)
  if(rank==0)print *, 'U4_STARTUP_AUDIT',probe,e
  if(any(.not.ieee_is_finite(e)).or.maxval(e(:3))>5.e-12_real64.or.maxval(e(4:5))>1.e-9_real64.or.e(6)>1.e-13_real64.or.e(7)>5.e-12_real64) &
   error stop 'U4 startup equivalence failure'
 enddo
 u4_bank_active=u4_bank;u4_fuse=u4_bank;u4_use_cache=u4_cache
end subroutine

! Compare original sparse LU, one-owner sparse LU, distributed inverse on
! the actual pressure-coarse factor. Select only equivalent, measured actions.
! Large factors skip dense cache before allocation on every rank.
subroutine initialize_u5()
 integer::stat
 call get_environment_variable('PHYSALIS_U5_MODE',u5mode,status=stat)
 if(stat/=0)u5mode='reference'
 if(trim(u4mode)/='combined')error stop 'U5 requires U4 combined base'
 if(resume_step/=4000.or.laststep/=40000.or.restart/=20)error stop 'U11 fixed continuation window only'
 if(u3augment)error stop 'U10R requires nonaugmented mode'
 if(.not.incremental.or.trim(method)/='increment')error stop 'U5 fixed increment solver required'
 call u5_reset()
 select case(trim(u5mode))
 case('reference')
 case('long')
  restart=40
 case('project')
  restart=40;u5_reuse=.true.
 case('cheap_upper')
  u5_cheap_upper=.true.
 case('hybrid')
  restart=40;u5_reuse=.true.;u5_cheap_upper=.true.
 case default
  error stop 'unknown U5 mode'
 end select
 u4_upper=u5_cheap_upper
 if(rank==0)write(*,'(a,1x,a,1x,i0,2(1x,l1),1x,i0)') 'U5_MODE',trim(u5mode),restart,u5_reuse,u5_cheap_upper,bk%cf%cache_mode
end subroutine
subroutine initialize_u6()
 integer::stat
 call get_environment_variable('PHYSALIS_U6_MODE',u6mode,status=stat)
 if(stat/=0)u6mode='reference'
 if(trim(u5mode)/='project'.or.restart/=40.or..not.u5_reuse.or.u5_cheap_upper)error stop 'U6 requires U5 project'
 select case(trim(u6mode))
 case('reference','reuse','history','affine')
 case default
  error stop 'unknown U6 mode'
 end select
 if(trim(u6mode)/='reference')allocate(u6_image(nt))
 if(rank==0)print '(a,1x,a)','U6_MODE',trim(u6mode)
end subroutine
subroutine initialize_u7()
 integer::stat,probe,j
 logical::do_xxt,do_patch
 real(real64)::rhs(bk%n,bk%ne),z0(bk%n,bk%ne),z1(bk%n,bk%ne),rv(nx),a(nx),b(nx),err(2),t(1),r0err,den
 call get_environment_variable('PHYSALIS_U7_MODE',u7mode,status=stat)
 if(stat/=0)u7mode='reference'
 if(trim(u6mode)/='history')error stop 'U7 requires U6 history'
 select case(trim(u7mode))
 case('reference','xxt','patchcache','combined')
 case default
  error stop 'unknown U7 mode'
 end select
 do_xxt=trim(u7mode)=='xxt'.or.trim(u7mode)=='combined'
 do_patch=trim(u7mode)=='patchcache'.or.trim(u7mode)=='combined'
 if(rank==0)write(*,'(a,1x,a,2(1x,l1))') 'U7_MODE',trim(u7mode),do_xxt,do_patch
 if(do_xxt)then
  call u7_xxt_init(bk,comm,rank,nproc)
  do probe=1,3
   if(probe==1)then
    rhs=reshape(state(nx+nuL+1:),shape(rhs))*bk%mask
   else
    rhs=reshape(cos(real(lp(:,lo:hi),real64)*probe),shape(rhs))*bk%mask
   endif
   u7_xxt_active=.false.;call pre(bk,rhs,z0)
   u7_xxt_active=.true.;call pre(bk,rhs,z1)
   err(1)=norm2(z0-z1)/max(norm2(z0),tiny(1._real64))
   err(2)=maxval(abs(z0-z1))/max(maxval(abs(z0)),tiny(1._real64))
   if(.not.all(ieee_is_finite(err)))err=huge(1._real64)
   call comm_max(err)
   if(rank==0)print *, 'U7_PRESSURE_PRE_AUDIT',probe,err
   if(maxval(err)>1.e-9_real64)error stop 'U7 native pressure preconditioner differs from original'
  enddo
 endif
 if(do_patch)then
  call u7_patch_init(K,LUpatch,piv,row,col)
  t(1)=u7_patch_setup_s;call comm_max(t)
  if(rank==0)print *, 'U7_PATCH_SETUP_SECONDS',t(1)
  do probe=1,3
   if(probe==1)then
    rv=matmul(K,state(:nx))
   else
    rv=[(sin(real(j*probe,real64)),j=1,nx)]/row
   endif
   u7_patch_fused=.false.;call u3_patch_apply(K,LUpatch,piv,row,col,rv,a)
   u7_patch_fused=.true.;call u3_patch_apply(K,LUpatch,piv,row,col,rv,b)
   den=max(norm2(row*rv),tiny(1._real64))
   r0err=norm2(row*(rv-matmul(K,a)))/den
   err(1)=norm2((b-a)/col)/max(norm2(a/col),tiny(1._real64))
   err(2)=(norm2(row*(rv-matmul(K,b)))/den)/max(1.e-8_real64,100._real64*r0err)
   if(.not.all(ieee_is_finite(err)))err=huge(1._real64)
   call comm_max(err)
   if(rank==0)print *, 'U7_PATCH_AUDIT',probe,err
   if(err(1)>1.e-6_real64.or.err(2)>1._real64)error stop 'U7 fused patch audit failed'
  enddo
 endif
end subroutine
subroutine initialize_u8()
 integer::stat,probe,j
 logical::tr,rx
 real(real64)::a(nt),b(nt),d(nt),e(4),v(nx),w(nx),sz(1),counts(2),countwork(2)
 call get_environment_variable('PHYSALIS_U8_MODE',u8mode,status=stat)
 if(stat/=0)u8mode='reference'
 if(trim(u7mode)/='xxt')error stop 'U8 requires validated XXT'
 select case(trim(u8mode))
 case('reference','trace','reaction','compact')
 case default
  error stop 'unknown U8 mode'
 end select
 tr=trim(u8mode)=='trace'.or.trim(u8mode)=='compact'
 rx=trim(u8mode)=='reaction'.or.trim(u8mode)=='compact'
 if(rank==0)write(*,'(a,1x,a,2(1x,l1))') 'U8_MODE',trim(u8mode),tr,rx
 if(.not.(tr.or.rx))return
 call u8_init(C)
 sz(1)=size(C%u8_ids);call comm_max(sz)
 counts=[real(size(C%u8_ids),real64),merge(1._real64,0._real64,size(C%u8_ids)>0)]
 call gop(counts,countwork,'+  ',2)
 if(rank==0)print *, 'U8_PORT_LAYOUT',ni,int(sz(1)),int(counts(1)),int(counts(2))
 do probe=1,3
  a=state/cs
  if(probe>1)then
   a(:nx)=[(sin(real(j*probe,real64)),j=1,nx)]
   a(nx+1:nx+nuL)=sin(real(reshape(lu(:,lo:hi),[nuL]),real64)*probe)*C%out%mu
   a(nx+nuL+1:)=cos(real(reshape(lp(:,lo:hi),[npL]),real64)*probe)*C%out%mp
  endif
  u8_trace_active=.false.;u8_reaction_active=.false.
  call scaled_action(a,b)
  call exterior_to_patch(C,a(nx+1:nx+nuL),a(nx+nuL+1:),v)
  u8_trace_active=tr;u8_reaction_active=rx
  call scaled_action(a,d)
  call exterior_to_patch(C,a(nx+1:nx+nuL),a(nx+nuL+1:),w)
  e(1)=maxval(abs(b-d))/max(1._real64,maxval(abs(b)))
  e(2)=norm2(b(:nx)-d(:nx))/max(1._real64,norm2(b(:nx)))
  e(3)=norm2(row*(v-w))/max(1._real64,norm2(row*v))
  e(4)=maxval(abs(row*(v-w)))/max(1._real64,maxval(abs(row*v)))
  if(.not.all(ieee_is_finite(e)))e=huge(1._real64)
  call comm_max(e)
  if(rank==0)print *, 'U8_PORT_AUDIT',probe,e
  if(maxval(e)>5.e-12_real64)error stop 'U8 port equivalence failed'
 enddo
end subroutine
subroutine u6_initial_guess(warm,rhs,guess)
 real(real64),intent(in)::warm(:),rhs(:)
 real(real64),intent(out)::guess(:)
 real(real64)::rw(nt),r(nt),g(nt),work(nt),h(recycle_cap),hbest(recycle_cap),best,err,est,score,ts,old
 integer::which
 ts=perf_now();guess=0;r=rhs;best=wdot(rhs,rhs)
 call scaled_action(warm,rw);u6_fast_actions=u6_fast_actions+1;rw=rhs-rw
 err=wdot(rw,rw)
 if(ieee_is_finite(err).and.err<best)then
  guess=warm;r=rw;best=err
 endif
 ! Predict the image of a linear combination; verify only the chosen candidate.
 if(recycle_n>0)then
  score=best;which=0
  call wdots(recycle_ax(:,:recycle_n),rhs,h(:recycle_n))
  work=rhs-matmul(recycle_ax(:,:recycle_n),h(:recycle_n));est=wdot(work,work)
  if(ieee_is_finite(est).and.est<score)then
   which=1;score=est;hbest(:recycle_n)=h(:recycle_n)
  endif
  call wdots(recycle_ax(:,:recycle_n),rw,h(:recycle_n))
  work=rw-matmul(recycle_ax(:,:recycle_n),h(:recycle_n));est=wdot(work,work)
  if(ieee_is_finite(est).and.est<score)then
   which=2;score=est;hbest(:recycle_n)=h(:recycle_n)
  endif
  if(which/=0)then
   g=matmul(recycle_x(:,:recycle_n),hbest(:recycle_n))
   if(which==2)g=g+warm
   call scaled_action(g,work);u6_fast_actions=u6_fast_actions+1;work=rhs-work;err=wdot(work,work)
   if(ieee_is_finite(err).and.err<best)then
    guess=g;r=work;best=err
   endif
  endif
 endif
 if((trim(u6mode)=='history'.or.trim(u6mode)=='affine').and.u6hist%n>=2)then
  old=best;u6_attempt=1
  call history_guess(u6hist,scaled_action,wdot,wdots,rhs,guess,r,best,trim(u6mode)=='affine',u6_accept,u6_order)
  if(old>tiny(old))u6_ratio=sqrt(max(0._real64,best/old))
 endif
 u6_guess_s=perf_now()-ts
end subroutine
subroutine choose_u4_coarse()
 use stage14p_coarse,only:coarse_solve
 real(real64)::x(bk%ng),y(bk%ng),z(bk%ng),times(3),errors(3),ts
 integer::j,k,l,best,n
 logical::can_cache
 n=bk%ng;bk%cf%cache_rank=rank
 can_cache=.false. ! U5 fixed root policy; no unused dense inverse setup
 if(can_cache)call u4_coarse_init(bk%cf,rank,nproc)
 times=0;errors=0
 do j=1,3
  if(j==3.and..not.can_cache)then
   times(j)=1.e30_real64;errors(j)=1;cycle
  endif
  bk%cf%cache_mode=j-1
  do k=1,8
   x=[(sin(real(l,real64)*real(k,real64)*.123_real64),l=1,n)]
   y=x;call coarse_solve(bk%cf,y)
   z=x
   ts=perf_now();call u4_coarse_apply(bk%cf,z);ts=perf_now()-ts
   if(k>2)times(j)=times(j)+ts/6
   errors(j)=max(errors(j),norm2(y-z)/max(norm2(y),tiny(1._real64)))
   if(.not.all(ieee_is_finite(z)))errors(j)=1
  enddo
 enddo
 call comm_max(times);call comm_max(errors)
 best=1
 do j=2,3
  if(ieee_is_finite(times(j)).and.ieee_is_finite(errors(j)).and.errors(j)<=1.e-9_real64.and.times(j)<.95_real64*times(best))best=j
 enddo
 ! U5 controls the coarse policy across every candidate, removing U4 confounding.
 if(errors(2)>1.e-9_real64.or..not.ieee_is_finite(errors(2)))error stop 'U5 root coarse audit'
 best=2
 bk%cf%cache_mode=best-1
 if(best/=3.and.allocated(bk%cf%cache))deallocate(bk%cf%cache)
 if(rank==0)print *, 'U4_COARSE_POLICY',best-1,times,errors
end subroutine

! U10R: algebraic conforming-space map in *physical unscaled coordinates*.
! This enforces pre-existing DOF identification, NOT no-slip or cage forcing.
subroutine u10r_canonical_trial(x)
 real(real64),intent(inout)::x(:)
 real(real64)::a(nuL),b(npL)
 if(size(x)/=nt)error stop 'U10R trial size'
 a=cs(nx+1:nx+nuL)*x(nx+1:nx+nuL)
 b=cs(nx+nuL+1:)*x(nx+nuL+1:)
 call sum_outer_gs(C%out%hu,a,nuL)
 call sum_outer_gs(C%out%hp,b,npL)
 x(nx+1:nx+nuL)=a*C%out%invu*C%out%mu/cs(nx+1:nx+nuL)
 x(nx+nuL+1:)=b*C%out%invp*C%out%mp/cs(nx+nuL+1:)
end subroutine
subroutine u10r_metadata_audit()
 real(real64)::a(nuL),b(npL),e(5)
 e=0
 if(any(.not.ieee_is_finite(cs)).or.any(cs==0))e(1)=1
 if(any(C%out%mu/=0.and.C%out%mu/=1).or.any(C%out%mp/=0.and.C%out%mp/=1))e(1)=1
 if(any(lu<=0).or.any(lp<=0))e(1)=1
 a=C%out%mu;b=C%out%mp
 call sum_outer_gs(C%out%hu,a,nuL);call sum_outer_gs(C%out%hp,b,npL)
 e(2)=maxval(abs(a*C%out%invu-C%out%mu))
 e(3)=maxval(abs(b*C%out%invp-C%out%mp))
 a=cs(nx+1:nx+nuL);b=cs(nx+nuL+1:)
 call sum_outer_gs(C%out%hu,a,nuL);call sum_outer_gs(C%out%hp,b,npL)
 e(4)=maxval(abs(a*C%out%invu-cs(nx+1:nx+nuL)))/max(1._real64,maxval(abs(cs(nx+1:nx+nuL))))
 e(5)=maxval(abs(b*C%out%invp-cs(nx+nuL+1:)))/max(1._real64,maxval(abs(cs(nx+nuL+1:))))
 call comm_max(e)
 if(rank==0)write(*,'(a,5(1x,es24.16))')'U10R_METADATA',e
 if(e(1)>0.or.maxval(e(2:3))>1.e-14_real64.or..not.all(ieee_is_finite(e))) &
  error stop 'U10R invalid conforming mask or scaling metadata'
end subroutine
subroutine u10r_check_trial(x,k,checkpoint)
 real(real64),intent(in)::x(:)
 integer,intent(in)::k
 logical,optional,intent(in)::checkpoint
 real(real64)::a(nuL),b(npL),e(5),scale
 e=0
 if(any(.not.ieee_is_finite(x)))e(5)=1
 a=x(nx+1:nx+nuL);b=x(nx+nuL+1:)
 scale=max(1._real64,maxval(abs(x(nx+1:))))
 call sum_outer_gs(C%out%hu,a,nuL);call sum_outer_gs(C%out%hp,b,npL)
 e(1)=maxval(abs(a*C%out%invu-x(nx+1:nx+nuL)))/scale
 e(2)=maxval(abs(b*C%out%invp-x(nx+nuL+1:)))/scale
 e(3)=maxval(abs(x(nx+1:nx+nuL)*(1-C%out%mu)))
 e(4)=maxval(abs(x(nx+nuL+1:)*(1-C%out%mp)))
 call comm_max(e)
 if(rank==0)then
  write(*,'(a,1x,i0,5(1x,es24.16))')'U10R_TRIAL_AUDIT',k,e
  flush(6)
 endif
 if(e(5)>0.or.maxval(e(:4))>1.e-12_real64.or..not.all(ieee_is_finite(e))) &
  error stop 'U10R original shared/masked coordinate gate failed'
 if(present(checkpoint))then
  if(checkpoint.and.rank==0)print *, 'CHECKPOINT_STATE_PASS',k,maxval(e(:4))
 endif
end subroutine
end module
