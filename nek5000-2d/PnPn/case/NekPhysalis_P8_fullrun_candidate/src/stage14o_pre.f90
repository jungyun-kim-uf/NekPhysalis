module stage14o_pre
use iso_fortran_env,only:real64
use stage14_dist_assembly,only:sum_outer_gs
use stage14p_coarse,only:coarse_factor,read_coarse,coarse_solve
implicit none
type block
 integer::n,nc,ng,ne,handle
 real(real64),allocatable::a(:,:,:),inv(:,:,:),pr(:,:,:),mult(:,:),mask(:,:)
 integer,allocatable::ids(:,:),ia(:),iv(:),ip(:)
 type(coarse_factor)::cf
end type
contains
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
do e=1,b%ne
 y(:,e)=matmul(b%a(:,:,b%ia(e)),x(:,e)*b%mask(:,e))
enddo
call sum_outer_gs(b%handle,y,size(y))
y=y*b%mask
end subroutine
subroutine pre(b,r,z)
type(block)::b
real(real64)::r(b%n,b%ne),z(b%n,b%ne)
real(real64)::c(b%ng),w(b%ng),v(b%nc),a(b%n,b%ne)
integer e,j,k
c=0
do e=1,b%ne
 a(:,e)=sqrt(b%mult(:,e))*b%mask(:,e)*r(:,e)
 z(:,e)=sqrt(b%mult(:,e))*matmul(b%inv(:,:,b%iv(e)),a(:,e))
 v=matmul(transpose(b%pr(:,:,b%ip(e))),r(:,e)*b%mult(:,e)*b%mask(:,e))
 do j=1,b%nc
 k=b%ids(j,e)
 if(k>0)c(k)=c(k)+v(j)
 enddo
enddo
call gop(c,w,'+  ',b%ng)
call coarse_solve(b%cf,c)
do e=1,b%ne
 v=0
 do j=1,b%nc
 k=b%ids(j,e)
 if(k>0)v(j)=c(k)
 enddo
 a(:,e)=matmul(b%pr(:,:,b%ip(e)),v)
enddo
call sum_outer_gs(b%handle,z,size(z))
call sum_outer_gs(b%handle,a,size(a))
z=(z+a*b%mult)*b%mask
end subroutine
function inner(b,x,y) result(d)
type(block)::b
real(real64)::x(b%n,b%ne),y(b%n,b%ne),d,a(1),w(1)
a(1)=sum(x*y*b%mult*b%mask)
call gop(a,w,'+  ',1);d=a(1)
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
