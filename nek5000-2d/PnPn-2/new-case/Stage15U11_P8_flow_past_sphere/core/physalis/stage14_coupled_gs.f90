! Coupled linear action on distributed conforming replicas, patch replicated.
! Patch contribution is counted once, interface reactions globally summed.
! No native PLAN4 replacement; no change to trial/test matrices T/S.
module stage14_coupled_gs
use iso_fortran_env, only: real64,int64
use stage14_tensor_gs, only: outer_context,outer_apply
use stage14_tensor, only: element
use stage14_dist_assembly, only: sum_outer_gs
implicit none
logical :: u8_trace_active=.false.,u8_reaction_active=.false.
integer :: u8_trace_calls=0,u8_reaction_calls=0
real(real64) :: u8_trace_s=0,u8_reaction_s=0
logical :: u3_split_j=.false.
integer :: u3_jlo=1,u3_jhi=0,u3_j_calls=0
real(real64) :: u3_j_seconds=0
 type coupled_context
 type(outer_context)::out
 integer::nx,ni,rank
 real(real64),allocatable::J(:,:),T(:,:),S(:,:)
 integer,allocatable::pu(:),pp(:),port_elements(:),u8_ids(:)
 real(real64),allocatable::u8_T(:,:),u8_ST(:,:)
end type
contains
subroutine coupled_apply(C,x,u,p,y,fu,fp,alpha)
type(coupled_context),intent(in)::C
real(real64),intent(in)::x(C%nx),u(size(C%pu)),p(size(C%pp)),alpha
real(real64),intent(out)::y(C%nx),fu(size(C%pu)),fp(size(C%pp))
real(real64),allocatable::uu(:),pv(:),r(:),work(:),trace(:)
real(real64)::rj(C%ni+C%nx),wj(C%ni+C%nx),t0
integer::i,j
allocate(uu(size(u)),pv(size(p)),r(C%ni),work(C%ni),trace(C%ni))
call u8_trace(C,x,trace);uu=u*C%out%mu;pv=p*C%out%mp
do i=1,size(uu)
 j=C%pu(i)
 if(j>0)uu(i)=trace(j)
enddo
do i=1,size(pv)
 j=C%pp(i)
 if(j>0)pv(i)=trace(j)
enddo
call outer_apply(C%out,uu,pv,fu,fp,.02_real64,1._real64,alpha,0,.false.)
r=0
do i=1,size(fu)
 j=C%pu(i)
 if(j>0)r(j)=r(j)+C%out%invu(i)*fu(i)
enddo
do i=1,size(fp)
 j=C%pp(i)
 if(j>0)r(j)=r(j)+C%out%invp(i)*fp(i)
enddo
t0=u3_j_now()
if(u8_reaction_active.and.u3_split_j)then
 call u8_local_reaction(C,r,y)
 y=y+matmul(C%J(:,u3_jlo:u3_jhi),x(u3_jlo:u3_jhi))
 call gop(y,wj,'+  ',C%nx)
else if(u3_split_j)then
 ! Sum disjoint columns of the unchanged J with the same interface reduction.
 ! S and T remain distinct. Patch equations and free exterior rows unchanged.
 rj(:C%ni)=r
 rj(C%ni+1:)=matmul(C%J(:,u3_jlo:u3_jhi),x(u3_jlo:u3_jhi))
 call gop(rj,wj,'+  ',size(rj))
 call u8_full_reaction(C,rj(:C%ni),y)
 y=rj(C%ni+1:)+y
else
 call u8_reduce_reaction(C,r,y)
 y=y+matmul(C%J,x)
endif
u3_j_calls=u3_j_calls+1
u3_j_seconds=u3_j_seconds+u3_j_now()-t0
fu=fu*C%out%mu;fp=fp*C%out%mp
end subroutine
! Setup once: only elements with a nonzero trace injection can contribute.
subroutine setup_port_elements(C)
type(coupled_context),intent(inout)::C
integer::e,nu,np,n
integer::tmp(C%out%ne)
nu=2*C%out%nv**2;np=C%out%np**2;n=0
do e=1,C%out%ne
 if(any(C%pu((e-1)*nu+1:e*nu)>0).or.any(C%pp((e-1)*np+1:e*np)>0))then
  n=n+1;tmp(n)=e
 endif
enddo
C%port_elements=tmp(:n)
end subroutine
! A_ep x: exactly the free exterior rows of coupled_apply(x,0,0).
! No patch rows needed, no dense J*x, zero elements skipped; GS unchanged.
subroutine patch_to_outer(C,x,fu,fp)
type(coupled_context),intent(in)::C
real(real64),intent(in)::x(C%nx)
real(real64),intent(out)::fu(size(C%pu)),fp(size(C%pp))
real(real64)::trace(C%ni),u(C%out%nv,C%out%nv,2),p(C%out%np,C%out%np)
real(real64)::f(C%out%nv,C%out%nv,2),q(C%out%np,C%out%np)
real(real64)::uv(2*C%out%nv**2),pv(C%out%np**2)
integer::e,k,j,l,nu,np,axis
nu=size(uv);np=size(pv)
call u8_trace(C,x,trace);fu=0;fp=0
do l=1,size(C%port_elements)
 e=C%port_elements(l);uv=0;pv=0
 do k=1,nu
  j=C%pu((e-1)*nu+k)
  if(j>0)uv(k)=trace(j)
 enddo
 do k=1,np
  j=C%pp((e-1)*np+k)
  if(j>0)pv(k)=trace(j)
 enddo
 u=reshape(uv,shape(u));p=reshape(pv,shape(p))
 axis=1;if(C%out%r0(e)==0)axis=2
 call element(C%out%nv,C%out%np,C%out%nq,C%out%V,C%out%D,C%out%R(:,:,axis),C%out%S(:,:,axis), &
 C%out%Pz,C%out%Q(:,:,axis),C%out%g,C%out%w,C%out%r0(e),.02_real64,1._real64,375._real64,0,u,p,f,q)
 fu((e-1)*nu+1:e*nu)=reshape(f,[nu])
 fp((e-1)*np+1:e*np)=reshape(q,[np])
enddo
call sum_outer_gs(C%out%hu,fu,size(fu))
call sum_outer_gs(C%out%hp,fp,size(fp))
fu=fu*C%out%mu;fp=fp*C%out%mp
end subroutine
function coupled_dot(C,x,u,p,y,v,q) result(d)
type(coupled_context),intent(in)::C
real(real64),intent(in)::x(C%nx),y(C%nx),u(size(C%pu)),v(size(C%pu)),p(size(C%pp)),q(size(C%pp))
real(real64)::d,a(1),work(1)
a(1)=sum(C%out%invu*C%out%mu*u*v)+sum(C%out%invp*C%out%mp*p*q)
if(C%rank==0)a(1)=a(1)+dot_product(x,y)
call gop(a,work,'+  ',1)
d=a(1)
end function
! If every copy of a global label has the same port ID (including zero),
! sum_i inv_mult_i * assembled(row_i) = sum_i raw(row_i).
! Check this contract collectively before using the sparse reaction action.
subroutine audit_port_labels(C,ok)
 type(coupled_context),intent(in)::C
 logical,intent(out)::ok
 real(real64)::u(size(C%pu)),p(size(C%pp)),bad(1),work(1)
 u=real(max(C%pu,0),real64);p=real(max(C%pp,0),real64)
 call sum_outer_gs(C%out%hu,u,size(u));call sum_outer_gs(C%out%hp,p,size(p))
 bad=0
 if(maxval(abs(u*C%out%invu-real(max(C%pu,0),real64)))>1.e-10_real64)bad=1
 if(maxval(abs(p*C%out%invp-real(max(C%pp,0),real64)))>1.e-10_real64)bad=1
 if(any(C%pu>C%ni).or.any(C%pp>C%ni))bad=1
 call gop(bad,work,'+  ',1);ok=bad(1)==0
end subroutine
subroutine exterior_to_patch(C,u,p,y)
 type(coupled_context),intent(in)::C
 real(real64),intent(in)::u(:),p(:)
 real(real64),intent(out)::y(C%nx)
 real(real64)::ue(C%out%nv,C%out%nv,2),pe(C%out%np,C%out%np),f(C%out%nv,C%out%nv,2),q(C%out%np,C%out%np)
 real(real64)::r(C%ni),work(C%ni),uv(2*C%out%nv**2),pv(C%out%np**2),fu(2*C%out%nv**2),fp(C%out%np**2)
 integer::e,l,k,j,nu,np,axis,iu,ip
 nu=size(uv);np=size(pv);r=0
 do l=1,size(C%port_elements)
  e=C%port_elements(l);iu=(e-1)*nu;ip=(e-1)*np
  uv=u(iu+1:iu+nu)*C%out%mu(iu+1:iu+nu);pv=p(ip+1:ip+np)*C%out%mp(ip+1:ip+np)
  where(C%pu(iu+1:iu+nu)>0)uv=0
  where(C%pp(ip+1:ip+np)>0)pv=0
  ue=reshape(uv,shape(ue));pe=reshape(pv,shape(pe))
  axis=1;if(C%out%r0(e)==0)axis=2
  call element(C%out%nv,C%out%np,C%out%nq,C%out%V,C%out%D,C%out%R(:,:,axis),C%out%S(:,:,axis), &
   C%out%Pz,C%out%Q(:,:,axis),C%out%g,C%out%w,C%out%r0(e),.02_real64,1._real64,375._real64,0,ue,pe,f,q)
  fu=reshape(f,[nu]);fp=reshape(q,[np])
  do k=1,nu
   j=C%pu(iu+k);if(j>0)r(j)=r(j)+fu(k)
  enddo
  do k=1,np
   j=C%pp(ip+k);if(j>0)r(j)=r(j)+fp(k)
  enddo
 enddo
 call u8_reduce_reaction(C,r,y)
end subroutine
real(real64) function u3_j_now()
 integer(int64)::c,r
 call system_clock(c,r);u3_j_now=real(c,real64)/real(r,real64)
end function
! Store only interface IDs actually read/written on this rank. T and S remain distinct.
subroutine u8_init(C)
 type(coupled_context),intent(inout)::C
 logical::used(C%ni)
 integer::i,j,n
 used=.false.
 do i=1,size(C%pu)
  j=C%pu(i);if(j>0)used(j)=.true.
 enddo
 do i=1,size(C%pp)
  j=C%pp(i);if(j>0)used(j)=.true.
 enddo
 n=count(used)
 C%u8_ids=pack([(i,i=1,C%ni)],used)
 allocate(C%u8_T(n,C%nx),C%u8_ST(C%nx,n))
 do i=1,n
  j=C%u8_ids(i);C%u8_T(i,:)=C%T(j,:);C%u8_ST(:,i)=C%S(j,:)
 enddo
end subroutine
subroutine u8_trace(C,x,trace)
 type(coupled_context),intent(in)::C
 real(real64),intent(in)::x(C%nx)
 real(real64),intent(out)::trace(C%ni)
 real(real64)::t
 t=u3_j_now()
 if(u8_trace_active)then
  trace=0
  if(size(C%u8_ids)>0)trace(C%u8_ids)=matmul(C%u8_T,x)
  u8_trace_calls=u8_trace_calls+1
 else
  trace=matmul(C%T,x)
 endif
 u8_trace_s=u8_trace_s+u3_j_now()-t
end subroutine
subroutine u8_local_reaction(C,r,y)
 type(coupled_context),intent(in)::C
 real(real64),intent(in)::r(C%ni)
 real(real64),intent(out)::y(C%nx)
 real(real64)::t
 t=u3_j_now();y=0
 if(size(C%u8_ids)>0)y=matmul(C%u8_ST,r(C%u8_ids))
 u8_reaction_calls=u8_reaction_calls+1;u8_reaction_s=u8_reaction_s+u3_j_now()-t
end subroutine
subroutine u8_full_reaction(C,r,y)
 type(coupled_context),intent(in)::C
 real(real64),intent(in)::r(C%ni)
 real(real64),intent(out)::y(C%nx)
 real(real64)::t
 t=u3_j_now();y=matmul(transpose(C%S),r)
 u8_reaction_s=u8_reaction_s+u3_j_now()-t
end subroutine
subroutine u8_reduce_reaction(C,r,y)
 type(coupled_context),intent(in)::C
 real(real64),intent(inout)::r(C%ni)
 real(real64),intent(out)::y(C%nx)
 real(real64)::w(C%ni),wx(C%nx)
 if(u8_reaction_active)then
  call u8_local_reaction(C,r,y)
  call gop(y,wx,'+  ',C%nx)
 else
  call gop(r,w,'+  ',C%ni)
  call u8_full_reaction(C,r,y)
 endif
end subroutine
end module
