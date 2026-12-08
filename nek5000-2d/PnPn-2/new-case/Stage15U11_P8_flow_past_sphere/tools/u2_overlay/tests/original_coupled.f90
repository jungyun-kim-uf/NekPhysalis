! Coupled linear action on distributed conforming replicas, patch replicated.
! Patch contribution is counted once, interface reactions globally summed.
! No native PLAN4 replacement; no change to trial/test matrices T/S.
module stage14_coupled_gs
use iso_fortran_env, only: real64
use stage14_tensor_gs, only: outer_context,outer_apply
use stage14_tensor, only: element
use stage14_dist_assembly, only: sum_outer_gs
implicit none
type coupled_context
 type(outer_context)::out
 integer::nx,ni,rank
 real(real64),allocatable::J(:,:),T(:,:),S(:,:)
 integer,allocatable::pu(:),pp(:),port_elements(:)
end type
contains
subroutine coupled_apply(C,x,u,p,y,fu,fp,alpha)
type(coupled_context),intent(in)::C
real(real64),intent(in)::x(C%nx),u(size(C%pu)),p(size(C%pp)),alpha
real(real64),intent(out)::y(C%nx),fu(size(C%pu)),fp(size(C%pp))
real(real64),allocatable::uu(:),pv(:),r(:),work(:),trace(:)
integer::i,j
allocate(uu(size(u)),pv(size(p)),r(C%ni),work(C%ni),trace(C%ni))
trace=matmul(C%T,x);uu=u*C%out%mu;pv=p*C%out%mp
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
call gop(r,work,'+  ',C%ni)
y=matmul(C%J,x)+matmul(transpose(C%S),r)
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
trace=matmul(C%T,x);fu=0;fp=0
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
end module
