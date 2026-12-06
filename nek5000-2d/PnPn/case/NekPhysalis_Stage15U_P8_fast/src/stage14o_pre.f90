module stage14o_pre
use iso_fortran_env,only:real64,int64
use stage14_dist_assembly,only:sum_outer_gs
use stage14p_coarse,only:coarse_factor,read_coarse,coarse_solve
implicit none
! Mutually exclusive block timing buckets (rank-local walltime):
! apply local, apply GS, Schwarz local, coarse reduction, coarse LU,
! Schwarz GS, weighted inner reductions (including local dot).
real(real64)::block_times(7)=0
integer::block_counts(3)=0 ! apply, Schwarz pre, inner
type group_plan
 integer,allocatable::idx(:),start(:)
end type
type block
 logical::fast=.false.
 type(group_plan)::ga,gi,gp
 real(real64),allocatable::sqrtmult(:,:),multmask(:,:),sqrtmask(:,:)
 integer::n,nc,ng,ne,handle
 real(real64),allocatable::a(:,:,:),inv(:,:,:),pr(:,:,:),mult(:,:),mask(:,:)
 integer,allocatable::ids(:,:),ia(:),iv(:),ip(:)
 type(coarse_factor)::cf
end type
contains
real(real64) function block_now()
 integer(int64)::n,r
 call system_clock(n,r)
 block_now=real(n,real64)/real(r,real64)
end function
subroutine init_groups(g,id,nmat)
 type(group_plan),intent(out)::g
 integer,intent(in)::id(:),nmat
 integer::counts(nmat),next(nmat),i,k
 if(any(id<1).or.any(id>nmat))error stop 'invalid matrix bank index'
 counts=0
 do i=1,size(id)
  counts(id(i))=counts(id(i))+1
 enddo
 allocate(g%idx(size(id)),g%start(nmat+1))
 g%start(1)=1
 do k=1,nmat
  g%start(k+1)=g%start(k)+counts(k)
 enddo
 next=g%start(:nmat)
 do i=1,size(id)
  k=id(i);g%idx(next(k))=i;next(k)=next(k)+1
 enddo
end subroutine
subroutine enable_fast_block(b)
 type(block),intent(inout)::b
 call init_groups(b%ga,b%ia,size(b%a,3))
 call init_groups(b%gi,b%iv,size(b%inv,3))
 call init_groups(b%gp,b%ip,size(b%pr,3))
 b%sqrtmult=sqrt(b%mult)
 b%multmask=b%mult*b%mask
 b%sqrtmask=b%sqrtmult*b%mask
 b%fast=.true.
end subroutine
! Multiple element RHS for the same local matrix. Retains original element
! order on output, and leaves all coarse reductions/GS/masks untouched.
subroutine grouped_matmul(a,g,x,y,trans)
 real(real64),intent(in)::a(:,:,:),x(:,:)
 type(group_plan),intent(in)::g
 real(real64),intent(out)::y(:,:)
 logical,intent(in)::trans
 integer::k,l,r,i,j
 real(real64)::xx(size(x,1),size(x,2)),yy(size(y,1),size(y,2))
 do k=1,size(a,3)
  l=g%start(k);r=g%start(k+1)-1
  if(r<l)cycle
  do i=l,r
   xx(:,i-l+1)=x(:,g%idx(i))
  enddo
  if(trans)then
   yy(:,:r-l+1)=matmul(transpose(a(:,:,k)),xx(:,:r-l+1))
  else
   yy(:,:r-l+1)=matmul(a(:,:,k),xx(:,:r-l+1))
  endif
  do i=l,r
   y(:,g%idx(i))=yy(:,i-l+1)
  enddo
 enddo
end subroutine
subroutine read_block(b,unit,ne,lo,hi,handle,mult,mask)
type(block),intent(out)::b
integer::unit,ne,lo,hi,handle,n,c,g,na,ni,npr
real(real64)::mult(:),mask(:)
integer,allocatable::ii(:,:),idx(:,:)
read(unit)n,c,g,na,ni,npr
b%n=n;b%nc=c;b%ng=g;b%ne=hi-lo+1;b%handle=handle
allocate(idx(ne,3))
read(unit)idx
b%ia=idx(lo:hi,1);b%iv=idx(lo:hi,2);b%ip=idx(lo:hi,3)
allocate(b%a(n,n,na),b%inv(n,n,ni),b%pr(n,c,npr))
read(unit)b%a,b%inv,b%pr
allocate(ii(c,ne));read(unit)ii;b%ids=ii(:,lo:hi)
call read_coarse(b%cf,unit,g)
b%mult=reshape(mult,[n,b%ne]);b%mask=reshape(mask,[n,b%ne])
end subroutine
subroutine apply(b,x,y)
type(block)::b
real(real64)::x(b%n,b%ne),y(b%n,b%ne)
integer e
real(real64)::t0
block_counts(1)=block_counts(1)+1;t0=block_now()
if(b%fast)then
 call grouped_matmul(b%a,b%ga,x*b%mask,y,.false.)
else
 do e=1,b%ne
  y(:,e)=matmul(b%a(:,:,b%ia(e)),x(:,e)*b%mask(:,e))
 enddo
endif
block_times(1)=block_times(1)+block_now()-t0;t0=block_now()
call sum_outer_gs(b%handle,y,size(y))
block_times(2)=block_times(2)+block_now()-t0
y=y*b%mask
end subroutine
subroutine pre(b,r,z)
type(block)::b
real(real64)::r(b%n,b%ne),z(b%n,b%ne)
real(real64)::c(b%ng),w(b%ng),v(b%nc),a(b%n,b%ne),co(b%nc,b%ne)
integer e,j,k
real(real64)::t0
block_counts(2)=block_counts(2)+1;t0=block_now()
c=0
if(b%fast)then
 call grouped_matmul(b%inv,b%gi,b%sqrtmask*r,z,.false.)
 z=b%sqrtmult*z
 call grouped_matmul(b%pr,b%gp,b%multmask*r,co,.true.)
endif
do e=1,b%ne
 if(b%fast)then
  v=co(:,e)
 else
  a(:,e)=sqrt(b%mult(:,e))*b%mask(:,e)*r(:,e)
  z(:,e)=sqrt(b%mult(:,e))*matmul(b%inv(:,:,b%iv(e)),a(:,e))
  v=matmul(transpose(b%pr(:,:,b%ip(e))),r(:,e)*b%mult(:,e)*b%mask(:,e))
 endif
 do j=1,b%nc
 k=b%ids(j,e)
 if(k>0)c(k)=c(k)+v(j)
 enddo
enddo
block_times(3)=block_times(3)+block_now()-t0;t0=block_now()
call gop(c,w,'+  ',b%ng)
block_times(4)=block_times(4)+block_now()-t0;t0=block_now()
call coarse_solve(b%cf,c)
block_times(5)=block_times(5)+block_now()-t0;t0=block_now()
do e=1,b%ne
 v=0
 do j=1,b%nc
 k=b%ids(j,e)
 if(k>0)v(j)=c(k)
 enddo
 if(b%fast)then
  co(:,e)=v
 else
  a(:,e)=matmul(b%pr(:,:,b%ip(e)),v)
 endif
enddo
if(b%fast)call grouped_matmul(b%pr,b%gp,co,a,.false.)
block_times(3)=block_times(3)+block_now()-t0;t0=block_now()
call sum_outer_gs(b%handle,z,size(z))
call sum_outer_gs(b%handle,a,size(a))
block_times(6)=block_times(6)+block_now()-t0
z=(z+a*b%mult)*b%mask
end subroutine
function inner(b,x,y) result(d)
type(block)::b
real(real64)::x(b%n,b%ne),y(b%n,b%ne),d,a(1),w(1),t0
block_counts(3)=block_counts(3)+1;t0=block_now()
a(1)=sum(x*y*b%mult*b%mask)
call gop(a,w,'+  ',1);d=a(1)
block_times(7)=block_times(7)+block_now()-t0
end function
subroutine solve(b,f,x,flag)
type(block)::b
real(real64)::f(b%n,b%ne),x(b%n,b%ne)
integer::flag,i
real(real64)::r(b%n,b%ne),z(b%n,b%ne),p(b%n,b%ne),q(b%n,b%ne),rho,rnew,den,tol,a
x=0;r=f*b%mask;tol=1.e-4_real64*inner(b,r,r);flag=0
if(tol==0)return
call pre(b,r,z);p=z;rho=inner(b,r,z)
do i=1,250
 call apply(b,p,q);den=inner(b,p,q)
 if(den<=0.or.rho<=0)exit
 a=rho/den;x=x+a*p;r=r-a*q
 if(inner(b,r,r)<=tol)return
 call pre(b,r,z);rnew=inner(b,r,z)
 p=z+(rnew/rho)*p;rho=rnew
enddo
flag=1
end subroutine
end module
