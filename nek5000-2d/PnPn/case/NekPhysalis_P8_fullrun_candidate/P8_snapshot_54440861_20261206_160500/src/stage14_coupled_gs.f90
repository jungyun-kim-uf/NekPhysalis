! Coupled linear action on distributed conforming replicas, patch replicated.
! Patch contribution is counted once, interface reactions globally summed.
! No native PLAN4 replacement; no change to trial/test matrices T/S.
module stage14_coupled_gs
use iso_fortran_env, only: real64
use stage14_tensor_gs, only: outer_context,outer_apply
implicit none
type coupled_context
 type(outer_context)::out
 integer::nx,ni,rank
 real(real64),allocatable::J(:,:),T(:,:),S(:,:)
 integer,allocatable::pu(:),pp(:)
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
