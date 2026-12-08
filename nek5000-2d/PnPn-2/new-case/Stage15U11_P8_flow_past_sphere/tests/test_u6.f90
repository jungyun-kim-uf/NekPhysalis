program test_u6
use iso_fortran_env,only:real64
use stage15u6_predict
implicit none
integer,parameter::n=80
real(real64)::a(n,n),x(n),b(n),g(n),r(n),w(n),best,old,v(n),p(n),t(n),ax(n),truth(n),ratio
integer::i,k,accept,ord
 type(predict_history)::h,ha,hbad
 a=0
 do i=1,n
  a(i,i)=2.2_real64+.01_real64*i
  if(i>1)a(i,i-1)=-1.3_real64
  if(i<n)a(i,i+1)=-.9_real64
 enddo
 w=[(1._real64+.005_real64*i,i=1,n)]
 v=[(sin(.31_real64*i),i=1,n)];p=[(cos(.15_real64*i),i=1,n)];t=[(sin(.053_real64*i),i=1,n)]
 do k=1,5
  x=v+.01_real64*k*p+.0001_real64*k*k*t
  call action(x,ax);call history_push(h,x,ax)
 enddo
 truth=v+.06_real64*p+.0036_real64*t;call action(truth,b)
 g=x;call action(g,r);r=b-r;best=dot(r,r);old=best
 call history_guess(h,action,dot,dots,b,g,r,best,.false.,accept,ord)
 if(accept/=1.or.sqrt(best/old)>1.e-11_real64.or.ord<3)error stop 'U6 polynomial failure'
 print *, 'U6_POLYNOMIAL_PASS',ord,sqrt(best/old),maxval(abs(g-truth))
 ! Irregular time sequence in the same affine span: projection, not extrapolation.
 do k=1,5
  x=v+sin(real(k,real64))*.02_real64*p+cos(real(k,real64))*.02_real64*t
  call action(x,ax);call history_push(ha,x,ax)
 enddo
 truth=v+.013_real64*p+.012_real64*t;call action(truth,b)
 g=x;call action(g,r);r=b-r;best=dot(r,r);old=best
 call history_guess(ha,action,dot,dots,b,g,r,best,.true.,accept,ord)
 if(accept/=1.or.ord<11.or.sqrt(best/old)>1.e-11_real64)error stop 'U6 affine failure'
 print *, 'U6_AFFINE_PASS',ord,sqrt(best/old),maxval(abs(g-truth))
 ! Stale image is deliberately deceptive: predicted exact, actual wrong.
 call history_push(hbad,-truth,b);call history_push(hbad,-truth,b)
 g=0;r=b;best=dot(r,r);old=best
 call history_guess(hbad,action,dot,dots,b,g,r,best,.false.,accept,ord)
 if(accept/=0.or.any(g/=0).or.best/=old)error stop 'U6 stale image incorrectly accepted'
 print *, 'U6_STALE_IMAGE_REJECT_PASS'
contains
 subroutine action(x,y)
 real(real64),intent(in)::x(:)
 real(real64),intent(out)::y(:)
 y=matmul(a,x)
 end subroutine
 function dot(x,y)result(d)
 real(real64),intent(in)::x(:),y(:)
 real(real64)::d
 d=sum(w*x*y)
 end function
 subroutine dots(v,x,h)
 real(real64),intent(in)::v(:,:),x(:)
 real(real64),intent(out)::h(:)
 integer::j
 do j=1,size(h)
 h(j)=dot(v(:,j),x)
 enddo
 end subroutine
end program
