! Rank-local flexible GMRES. DOT callback must provide the *global* weighted
! inner product (patch counted once, shared nodal replicas counted once).
! No assumption of symmetric A or constant linear preconditioner.
module stage14_fgmres
use iso_fortran_env,only:real64,int64
implicit none
real(real64)::u3_projection_seconds=0
abstract interface
 subroutine vec_action(x,y)
 import real64
 real(real64),intent(in)::x(:)
 real(real64),intent(out)::y(:)
 end subroutine
 function dot_action(x,y) result(v)
 import real64
 real(real64),intent(in)::x(:),y(:)
 real(real64)::v
 end function
 subroutine dots_action(v,w,h)
 import real64
 real(real64),intent(in)::v(:,:),w(:)
 real(real64),intent(out)::h(:)
 end subroutine
end interface
contains
subroutine fgmres(A,M,dot,b,x,restart,maxit,rtol,atol,it,res,status,dots,recycle_u,recycle_c)
procedure(vec_action)::A,M
procedure(dot_action)::dot
procedure(dots_action),optional::dots
real(real64),intent(in),optional::recycle_u(:,:),recycle_c(:,:)
real(real64),intent(in)::b(:),rtol,atol
real(real64),intent(inout)::x(:)
integer,intent(in)::restart,maxit
integer,intent(out)::it,status
real(real64),intent(out)::res
real(real64),allocatable::V(:,:),Z(:,:),H(:,:),c(:),s(:),g(:),y(:),w(:),r(:),hc(:)
real(real64)::bn,tol,beta,t,hj,scale,hn
integer::n,i,j,k,pass
logical::breakdown,augment
real(real64),allocatable::hproj(:)
real(real64)::tp
integer::nr
n=size(b);it=0;status=1;res=huge(1._real64)
if(size(x)/=n.or.restart<1.or.maxit<1)then
 status=3;return
endif
augment=.false.;nr=0
if(present(recycle_u).neqv.present(recycle_c))error stop 'U3 inconsistent recycle arguments'
if(present(recycle_u))then
 if(.not.present(dots))error stop 'U3 recycling requires global batched dot'
 nr=size(recycle_u,2)
 if(size(recycle_u,1)/=n.or.any(shape(recycle_u)/=shape(recycle_c)))error stop 'U3 recycle shape'
 augment=nr>0
endif
allocate(hproj(nr))
allocate(V(n,restart+1),Z(n,restart),H(restart+1,restart),c(restart),s(restart),g(restart+1),y(restart),w(n),r(n),hc(restart))
bn=sqrt(max(0._real64,dot(b,b)));tol=max(atol,rtol*bn)
do
 call A(x,w);r=b-w;beta=sqrt(max(0._real64,dot(r,r)));res=beta
 if(beta<=tol)then
 status=0;return
 endif
 if(it>=maxit)return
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
 H=0;g=0;g(1)=beta;V(:,1)=r/beta
 k=min(restart,maxit-it);breakdown=.false.
 do j=1,k
  call M(V(:,j),Z(:,j));call A(Z(:,j),w)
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
  hn=sqrt(max(0._real64,dot(w,w)))
  do pass=1,2
   if(present(dots))then
    ! Two-pass classical GS: batch the same weighted products in one reduction.
    call dots(V(:,:j),w,hc(:j))
    H(:j,j)=H(:j,j)+hc(:j)
    w=w-matmul(V(:,:j),hc(:j))
   else
    do i=1,j
     hj=dot(V(:,i),w);H(i,j)=H(i,j)+hj;w=w-hj*V(:,i)
    enddo
   endif
  enddo
  H(j+1,j)=sqrt(max(0._real64,dot(w,w)))
  breakdown=H(j+1,j)<=epsilon(1._real64)*max(hn,tiny(1._real64))*10
  if(.not.breakdown)V(:,j+1)=w/H(j+1,j)
  do i=1,j-1
   t=c(i)*H(i,j)+s(i)*H(i+1,j)
   H(i+1,j)=-s(i)*H(i,j)+c(i)*H(i+1,j);H(i,j)=t
  enddo
  scale=hypot(H(j,j),H(j+1,j))
  if(scale<=tiny(1._real64))then
   status=2;return
  endif
  c(j)=H(j,j)/scale;s(j)=H(j+1,j)/scale
  H(j,j)=scale;H(j+1,j)=0
  g(j+1)=-s(j)*g(j);g(j)=c(j)*g(j)
  it=it+1
  if(abs(g(j+1))<=tol.or.breakdown.or.j==k)exit
 enddo
 do i=j,1,-1
  if(abs(H(i,i))<=tiny(1._real64))then
   status=2;return
  endif
  y(i)=(g(i)-dot_product(H(i,i+1:j),y(i+1:j)))/H(i,i)
 enddo
 x=x+matmul(Z(:,:j),y(:j))
 ! Only true residual, not the recursive estimate, can declare convergence.
 call A(x,w);r=b-w;res=sqrt(max(0._real64,dot(r,r)))
 if(res<=tol)then
 status=0;return
 endif
 if(breakdown)then
 status=2;return
 endif
 if(it>=maxit)return
enddo
end subroutine
real(real64) function u3_fgmres_now()
 integer(int64)::c,r
 call system_clock(c,r);u3_fgmres_now=real(c,real64)/real(r,real64)
end function
end module
