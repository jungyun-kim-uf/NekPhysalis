program test_u5
use iso_fortran_env,only:real64
use stage14_fgmres
implicit none
integer,parameter::n=80
real(real64)::a(n,n),b(n),x(n),exact(n),w(n),err,rel,saved(n),r(n),beta,old
integer::i,j,k,it,flag,first,second
real(real64)::res,vbad(n,2),zbad(n,1),rbad(1,1),cbad(1),sbad(1)
! Nonnormal tridiagonal + smooth slowly changing RHS.
a=0
 do i=1,n
  a(i,i)=2.2_real64+.01_real64*i
  if(i>1)a(i,i-1)=-1.3_real64
  if(i<n)a(i,i+1)=-.9_real64
 enddo
w=[(1._real64+.005_real64*i,i=1,n)]
call u5_reset();u5_reuse=.true.
exact=[(sin(.31_real64*i)+cos(.15_real64*i),i=1,n)]
b=matmul(a,exact);x=0
call fgmres(action,pre,dot,b,x,40,160,1.e-10_real64,0._real64,it,res,flag,dots)
if(flag/=0.or.u5_n<=0)error stop 'initial solve/save failed'
first=it;saved=x
! RHS exactly proportional to previous solve, hence in saved space if no restart;
! more generally projection should strictly improve and final true residual passes.
b=matmul(a,1.001_real64*exact);x=0
u5_attempt=0;u5_accept=0;u5_cycles=0
call fgmres(action,pre,dot,b,x,40,160,1.e-10_real64,0._real64,it,res,flag,dots)
second=it;rel=sqrt(dot(b-matmul(a,x),b-matmul(a,x))/dot(b,b))
if(flag/=0.or.rel>1.e-10_real64.or.u5_attempt/=1.or.u5_accept/=1)error stop 'saved projection test'
print *, 'U5_ARNOLDI_PROJECTION_PASS',first,second,rel,u5_ratio
! New unrelated RHS, never accept an increased true residual. 
b=[(sin(2.44_real64*i),i=1,n)];x=0;r=b;beta=sqrt(dot(r,r));old=beta
u5_attempt=0;u5_accept=0
call u5_project(action,dot,dots,b,x,r,beta)
if(beta>old.or.(u5_accept==1.and.beta>=.95_real64*old))error stop 'projection acceptance'
if(maxval(abs(r-(b-matmul(a,x))))>1.e-12_real64)error stop 'projection residual inconsistency'
print *, 'U5_TRUE_RESIDUAL_SAFEGUARD_PASS',u5_accept,beta/old
call u5_reset()
! Deliberately inconsistent saved image relation, e.g. stale operator.
vbad=0;vbad(1,1)=1/sqrt(w(1));vbad(2,2)=1/sqrt(w(2));zbad=-vbad(:,:1)*10
rbad=1;cbad=1;sbad=0
call u5_save(vbad,zbad,rbad,cbad,sbad)
b=vbad(:,1);x=0;r=b;beta=sqrt(dot(r,r));old=beta;u5_accept=0
call u5_project(action,dot,dots,b,x,r,beta)
if(u5_accept/=0.or.beta/=old.or.any(x/=0))error stop 'incorrect image accepted'
print *, 'U5_STALE_IMAGE_REJECTION_PASS'
call u5_reset();if(u5_n/=0)error stop 'reset'
contains
subroutine action(x,y)
real(real64),intent(in)::x(:);real(real64),intent(out)::y(:)
y=matmul(a,x)
end subroutine
subroutine pre(x,y)
real(real64),intent(in)::x(:);real(real64),intent(out)::y(:)
y=x
end subroutine
function dot(x,y)result(v)
real(real64),intent(in)::x(:),y(:);real(real64)::v
v=sum(w*x*y)
end function
subroutine dots(v,x,h)
real(real64),intent(in)::v(:,:),x(:);real(real64),intent(out)::h(:)
integer k
do k=1,size(h)
 h(k)=dot(v(:,k),x)
enddo
end subroutine
end program
