program test
 use iso_fortran_env,only:real64
 use stage15u3_patch
 use stage14_fgmres,only:fgmres,u3_projection_seconds
 implicit none
 integer,parameter::n=96, nr=6
 real(real64)::A(n,n),K(n,n),F(n,n),row(n),col(n),b(n),dx(n),ref(n),r(n),work(n),wt(n),U(n,nr),C(n,nr),x(n),y(n),h(nr),res,err,worst
 integer::piv(n),i,j,kk,m,flag,it,itbase
 ! Deterministic nonsymmetric, pivoted factor with row/column scaling.
 do i=1,n
  row(i)=0.2_real64+real(i,real64)/n
  col(i)=0.5_real64+real(n-i,real64)/n
  do j=1,n
   K(i,j)=0.01_real64*sin(real(2*i+3*j,real64))
  enddo
  K(i,i)=K(i,i)+2._real64
 enddo
 r=K(1,:);K(1,:)=K(2,:);K(2,:)=r
 do j=1,n
  F(:,j)=row*K(:,j)*col(j)
 enddo
 call dgetrf(n,n,F,n,piv,flag)
 if(flag/=0)error stop 'test LU factor'
 worst=0
 do m=0,2
  call u3_patch_init(F,piv,0,1,m)
  do kk=1,10
   b=[(sin(real(i*kk,real64)),i=1,n)]
   call u3_patch_apply(K,F,piv,row,col,b,dx)
   err=norm2(matmul(K,dx)-b)/norm2(b);worst=max(worst,err)
   if(err>1.e-12_real64)error stop 'U3 patch residual'
  enddo
 enddo
 print '(a,es12.4)','PATCH_SERIAL_REFINED_ALL_MODES_PASS max_res=',worst
 ! Nonsymmetric linear system with slow spectral directions (weighted dot).
 ! The basis represents exact image-space directions as stored by U2.
 A=0
 do i=1,n
  A(i,i)=0.6_real64+0.8_real64*i/n
  wt(i)=0.4_real64+real(i,real64)/n
  if(i<n)A(i,i+1)=0.05_real64
 enddo
 do i=1,nr
  A(i,i)=0.04_real64+0.02_real64*i
 enddo
 U=0;C=0
 do i=1,nr
  U(i,i)=1
  C(:,i)=matmul(A,U(:,i))
  do kk=1,2
   do j=1,i-1
    h(j)=wdot(C(:,j),C(:,i))
    C(:,i)=C(:,i)-C(:,j)*h(j);U(:,i)=U(:,i)-U(:,j)*h(j)
   enddo
  enddo
  err=sqrt(wdot(C(:,i),C(:,i)));C(:,i)=C(:,i)/err;U(:,i)=U(:,i)/err
 enddo
 if(maxval(abs(matmul(A,U)-C))>1.e-13_real64)error stop 'image basis relation'
 worst=0
 do kk=1,8
  y=[(sin(real(i*kk,real64))+cos(real(i+kk,real64)),i=1,n)]
  b=matmul(A,y);x=0
  call fgmres(action,pre,wdot,b,x,20,160,1.e-10_real64,0._real64,itbase,res,flag,wdots)
  if(flag/=0)error stop 'reference FGMRES'
  ref=x;x=0
  call fgmres(action,pre,wdot,b,x,20,160,1.e-10_real64,0._real64,it,res,flag,wdots,U,C)
  if(flag/=0)error stop 'augmented FGMRES'
  r=matmul(A,x)-b;err=sqrt(wdot(r,r)/wdot(b,b));worst=max(worst,err)
  if(err>1.e-10_real64.or.norm2(x-ref)/norm2(ref)>2.e-8_real64)error stop 'augmented true residual / regression'
  print '(a,i0,a,i0,a,i0,a,es12.4)','RECYCLE_TEST ',kk,' baseline_it=',itbase,' augmented_it=',it,' true_rel=',err
 enddo
 b=0;x=0
 call fgmres(action,pre,wdot,b,x,20,160,1.e-10_real64,0._real64,it,res,flag,wdots,U,C)
 if(flag/=0.or.it/=0.or.res/=0)error stop 'zero rhs handling'
 print '(a,es12.4)','FGMRES_WEIGHTED_TRUE_RESIDUAL_PASS max_rel=',worst
contains
 subroutine action(v,w)
  real(real64),intent(in)::v(:)
  real(real64),intent(out)::w(:)
  w=matmul(A,v)
 end subroutine
 subroutine pre(v,w)
  real(real64),intent(in)::v(:)
  real(real64),intent(out)::w(:)
  w=v
 end subroutine
 function wdot(v,w) result(d)
  real(real64),intent(in)::v(:),w(:)
  real(real64)::d
  d=sum(wt*v*w)
 end function
 subroutine wdots(V,w,h)
  real(real64),intent(in)::V(:,:),w(:)
  real(real64),intent(out)::h(:)
  integer::i
  do i=1,size(h)
   h(i)=wdot(V(:,i),w)
  enddo
 end subroutine
end program
! One-rank reduction stub only; not an MPI test.
subroutine gop(x,w,op,n)
use iso_fortran_env,only:real64
integer,intent(in)::n
real(real64),intent(inout)::x(n),w(n)
character(*)::op
end subroutine
