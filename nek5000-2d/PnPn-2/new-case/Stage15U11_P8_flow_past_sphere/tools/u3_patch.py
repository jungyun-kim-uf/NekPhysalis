"""Overlay after pinned U2 generation. Fail on missing or nonunique anchors."""
from pathlib import Path
from base_tools import replace

MODES=('reference','partition','cached','recycle','combined')

def coupled_patch(s):
 s=replace(s,'use iso_fortran_env, only: real64','use iso_fortran_env, only: real64,int64')
 s=replace(s,'implicit none\ntype coupled_context','''implicit none
logical :: u3_split_j=.false.
integer :: u3_jlo=1,u3_jhi=0,u3_j_calls=0
real(real64) :: u3_j_seconds=0
 type coupled_context''')
 s=replace(s,'integer::i,j\nallocate(uu','real(real64)::rj(C%ni+C%nx),wj(C%ni+C%nx),t0\ninteger::i,j\nallocate(uu')
 s=replace(s,"call gop(r,work,'+  ',C%ni)\ny=matmul(C%J,x)+matmul(transpose(C%S),r)",'''t0=u3_j_now()
if(u3_split_j)then
 ! Sum disjoint columns of the unchanged J with the same interface reduction.
 ! S and T remain distinct. Patch equations and free exterior rows unchanged.
 rj(:C%ni)=r
 rj(C%ni+1:)=matmul(C%J(:,u3_jlo:u3_jhi),x(u3_jlo:u3_jhi))
 call gop(rj,wj,'+  ',size(rj))
 y=rj(C%ni+1:)+matmul(transpose(C%S),rj(:C%ni))
else
 call gop(r,work,'+  ',C%ni)
 y=matmul(C%J,x)+matmul(transpose(C%S),r)
endif
u3_j_calls=u3_j_calls+1
u3_j_seconds=u3_j_seconds+u3_j_now()-t0''')
 return replace(s,'end module\n','''real(real64) function u3_j_now()
 integer(int64)::c,r
 call system_clock(c,r);u3_j_now=real(c,real64)/real(r,real64)
end function
end module
''')

def fgmres_patch(s):
 s=replace(s,'use iso_fortran_env,only:real64','use iso_fortran_env,only:real64,int64')
 s=replace(s,'implicit none\nabstract interface','implicit none\nreal(real64)::u3_projection_seconds=0\nabstract interface')
 s=replace(s,'subroutine fgmres(A,M,dot,b,x,restart,maxit,rtol,atol,it,res,status,dots)','subroutine fgmres(A,M,dot,b,x,restart,maxit,rtol,atol,it,res,status,dots,recycle_u,recycle_c)')
 s=replace(s,'procedure(dots_action),optional::dots','''procedure(dots_action),optional::dots
real(real64),intent(in),optional::recycle_u(:,:),recycle_c(:,:)''')
 s=replace(s,'logical::breakdown\nn=size(b)','''logical::breakdown,augment
real(real64),allocatable::hproj(:)
real(real64)::tp
integer::nr
n=size(b)''')
 s=replace(s,'allocate(V(n,restart+1)', '''augment=.false.;nr=0
if(present(recycle_u).neqv.present(recycle_c))error stop 'U3 inconsistent recycle arguments'
if(present(recycle_u))then
 if(.not.present(dots))error stop 'U3 recycling requires global batched dot'
 nr=size(recycle_u,2)
 if(size(recycle_u,1)/=n.or.any(shape(recycle_u)/=shape(recycle_c)))error stop 'U3 recycle shape'
 augment=nr>0
endif
allocate(hproj(nr))
allocate(V(n,restart+1)''')
 s=replace(s,'if(it>=maxit)return\n H=0;', '''if(it>=maxit)return
 if(augment)then
  ! C=A*U, C^T_W C=I. Correct the iterate and residual together.
  ! Keep the original true-residual tolerance; do not use projected norm for acceptance.
  tp=u3_fgmres_now()
  do pass=1,2
   call dots(recycle_c,r,hproj)
   x=x+matmul(recycle_u,hproj)
   r=r-matmul(recycle_c,hproj)
  enddo
  beta=sqrt(max(0._real64,dot(r,r)))
  u3_projection_seconds=u3_projection_seconds+u3_fgmres_now()-tp
  if(beta<=tol)then
   call A(x,w);r=b-w;beta=sqrt(max(0._real64,dot(r,r)));res=beta
   if(beta<=tol)then
    status=0;return
   endif
   ! Loss of image relation: continue ordinary FGMRES within the SAME budget.
   augment=.false.
  endif
 endif
 H=0;''')
 s=replace(s,'call M(V(:,j),Z(:,j));call A(Z(:,j),w)\n  hn=', '''call M(V(:,j),Z(:,j));call A(Z(:,j),w)
  if(augment)then
   tp=u3_fgmres_now()
   do pass=1,2
    call dots(recycle_c,w,hproj)
    ! Project BOTH the image and solution direction: A*Z' = w'.
    w=w-matmul(recycle_c,hproj)
    Z(:,j)=Z(:,j)-matmul(recycle_u,hproj)
   enddo
   u3_projection_seconds=u3_projection_seconds+u3_fgmres_now()-tp
  endif
  hn=''')
 return replace(s,'end module\n','''real(real64) function u3_fgmres_now()
 integer(int64)::c,r
 call system_clock(c,r);u3_fgmres_now=real(c,real64)/real(r,real64)
end function
end module
''')

def session_patch(s):
 s=replace(s,'use stage14_fgmres, only: fgmres','use stage14_fgmres, only: fgmres,u3_projection_seconds\nuse stage15u3_patch, only: u3_patch_init,u3_patch_apply,u3_patch_mode,u3_patch_seconds,u3_patch_calls,u3_inverse_seconds')
 s=replace(s,"character(32)::u2mode='reference'",'''character(32)::u2mode='reference'
character(32)::u3mode='reference'
logical::u3augment=.false.
integer::u3pmode=0''')
 s=replace(s,"if(info/=0)u2mode='reference'\nselect case(trim(u2mode))",'''if(info/=0)u2mode='reference'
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
select case(trim(u2mode))''')
 s=replace(s,'if(resume_step==100)call activate_localized()\nsession_next=i','''if(resume_step==100)call activate_localized()
! Startup is already at the audited accepted restart step. Never audit an uninitialized step.
call initialize_u3()
session_next=i''')
 s=replace(s,'call scaled_action(state/cs,tmp)\n tmp=tmp-bvec','call scaled_action_reference(state/cs,tmp)\n tmp=tmp-bvec')
 s=replace(s,' block_times=0;block_counts=0;inverse_counts=0;u2cross=0;u2port=0',''' block_times=0;block_counts=0;inverse_counts=0;u2cross=0;u2port=0
 u3_patch_seconds=0;u3_patch_calls=0;u3_j_seconds=0;u3_j_calls=0;u3_projection_seconds=0''')
 s=replace(s,'call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag,wdots)', '''if(u3augment.and.recycle_n>0)then
    call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag,wdots, &
      recycle_x(:,:recycle_n),recycle_ax(:,:recycle_n))
   else
    call fgmres(scaled_action,precondition,wdot,inc_rhs,inc_sol,restart,160,tol,0._real64,it,res,flag,wdots)
   endif''')
 s=replace(s,'call scaled_action(inc_sol,tmp)\n  tmp=tmp-inc_rhs','call scaled_action_reference(inc_sol,tmp)\n  tmp=tmp-inc_rhs')
 s=replace(s,'call scaled_action(sol,tmp)\n tmp=tmp-bvec','call scaled_action_reference(sol,tmp)\n tmp=tmp-bvec')
 s=replace(s,"dx=row*rv\nperf_patch=perf_patch+2\ncall patch_lu_solve(LUpatch,piv,dx,f)\nif(f/=0)error stop 'patch solve'\ndx=col*dx\ndelta=row*(rv-matmul(K,dx))\ncall patch_lu_solve(LUpatch,piv,delta,f)\nif(f/=0)error stop 'patch refinement solve'\ndx=dx+col*delta",'''! Keep original logical two inverse applications in PERF_ADVANCE for compatibility.
! U3_PROFILE identifies actual implementation and calls.
perf_patch=perf_patch+2
call u3_patch_apply(K,LUpatch,piv,row,col,rv,dx)''')
 s=replace(s,' session_next=step+1', ''' block_values=0;block_values(1:3)=[u3_patch_seconds,u3_j_seconds,u3_projection_seconds]
 call comm_max(block_values)
 if(rank==0)write(*,'(a,1x,i0,3(1x,es16.8),2(1x,i0))') 'U3_PROFILE',step,block_values(1:3),u3_patch_calls,u3_j_calls
 session_next=step+1''')
 return replace(s,'end module\n', '''! Original replicated operator independently verifies all accepted residuals.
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
''')

def patch_sources(src):
 for name,func in [('solver_session.f90',session_patch),('stage14_fgmres.f90',fgmres_patch),('stage14_coupled_gs.f90',coupled_patch)]:
  p=src/name;p.write_text(func(p.read_text()))
