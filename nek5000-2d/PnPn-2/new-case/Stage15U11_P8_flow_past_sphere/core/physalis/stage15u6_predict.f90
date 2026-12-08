! U6: fixed-operator initial guesses only. Never accepts a timestep.
module stage15u6_predict
 use iso_fortran_env,only:real64
 use, intrinsic::ieee_arithmetic,only:ieee_is_finite
 use stage14_fgmres,only:vec_action,dot_action,dots_action
 implicit none
 private
 public::predict_history,history_push,history_guess
 integer,parameter::cap=5
 type predict_history
  integer::n=0
  real(real64),allocatable::x(:,:),ax(:,:)
 end type
contains
 subroutine history_push(h,x,ax)
  type(predict_history),intent(inout)::h
  real(real64),intent(in)::x(:),ax(:)
  if(size(x)/=size(ax))error stop 'U6 history shape'
  if(.not.allocated(h%x))allocate(h%x(size(x),cap),h%ax(size(x),cap))
  if(size(h%x,1)/=size(x))error stop 'U6 history changed size'
  if(h%n==cap)then
   h%x(:,1:cap-1)=h%x(:,2:cap);h%ax(:,1:cap-1)=h%ax(:,2:cap)
  else
   h%n=h%n+1
  endif
  h%x(:,h%n)=x;h%ax(:,h%n)=ax
 end subroutine
 subroutine history_guess(h,A,dot,dots,b,guess,r,best,affine,accepted,order)
  type(predict_history),intent(in)::h
  procedure(vec_action)::A
  procedure(dot_action)::dot
  procedure(dots_action)::dots
  real(real64),intent(in)::b(:)
  real(real64),intent(inout)::guess(:),r(:),best ! best is squared true residual
  logical,intent(in)::affine
  integer,intent(out)::accepted,order
  real(real64)::trial(size(b)),img(size(b)),work(size(b)),candidate(size(b))
  real(real64)::coeff(cap),estimate,err,score,coef,scale,nrm,base_norm
  real(real64),allocatable::q(:,:),z(:,:)
  integer::k,j,i,m,pass,nq,which
  accepted=0;order=0
  m=h%n
  if(m<2.or.best<=tiny(best))return
  ! Polynomial extrapolation of consecutive increments, orders 1..4.
  ! Image is extrapolated by the SAME coefficients, since A is fixed.
  score=best;which=0
  do k=2,m
   coef=1
   do j=1,k
    coef=coef*real(k-j+1,real64)/real(j,real64)
    coeff(j)=coef*(-1._real64)**(j+1)
   enddo
   trial=0;img=0
   do j=1,k
    trial=trial+coeff(j)*h%x(:,m-j+1)
    img=img+coeff(j)*h%ax(:,m-j+1)
   enddo
   work=b-img;estimate=dot(work,work)
   if(ieee_is_finite(estimate).and.estimate<score)then
    score=estimate;candidate=trial;which=k
   endif
  enddo
  ! Optional residual minimization in image space of recent increment
  ! differences. Twice orthogonalize; skip almost dependent differences.
  ! Use the CURRENT true residual, not an unverified polynomial residual.
  if(affine)then
   allocate(q(size(b),m-1),z(size(b),m-1));nq=0
   base_norm=sqrt(max(0._real64,dot(b,b)))
   do k=m-1,1,-1
    img=h%ax(:,k)-h%ax(:,k+1);trial=h%x(:,k)-h%x(:,k+1)
    scale=sqrt(max(0._real64,dot(img,img)))
    if(.not.ieee_is_finite(scale).or.scale<=max(tiny(scale),1.e-12_real64*base_norm))cycle
    if(nq>0)then
     do pass=1,2
      call dots(q(:,:nq),img,coeff(:nq))
      img=img-matmul(q(:,:nq),coeff(:nq));trial=trial-matmul(z(:,:nq),coeff(:nq))
     enddo
    endif
    nrm=sqrt(max(0._real64,dot(img,img)))
    if(.not.ieee_is_finite(nrm).or.nrm<=1.e-5_real64*scale)cycle
    nq=nq+1;q(:,nq)=img/nrm;z(:,nq)=trial/nrm
   enddo
   if(nq>0)then
    call dots(q(:,:nq),r,coeff(:nq))
    work=r-matmul(q(:,:nq),coeff(:nq));estimate=dot(work,work)
    if(ieee_is_finite(estimate).and.estimate<score)then
     score=estimate;candidate=guess+matmul(z(:,:nq),coeff(:nq));which=10+nq
    endif
   endif
  endif
  ! Only a true residual can accept the candidate. Failed predictions do
  ! not change the existing guess. No change to the outer solver tolerance.
  if(which==0.or.score>=.95_real64**2*best)return
  call A(candidate,work);work=b-work;err=dot(work,work)
  if(ieee_is_finite(err).and.err<.95_real64**2*best)then
   guess=candidate;r=work;best=err;accepted=1;order=which
  endif
 end subroutine
end module
