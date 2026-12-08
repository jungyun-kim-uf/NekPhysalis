module mock_crs
use iso_fortran_env,only:real64,int64
implicit none
real(real64),allocatable::a(:,:)
integer(int64),allocatable::labels(:)
end module
subroutine crs_setup(h,sid,comm,np,n,id,nz,ai,aj,av,nullspace,par,fname,ierr)
use mock_crs
integer::h,sid,comm,np,n,nz,ai(nz),aj(nz),nullspace,ierr,k,i,j
integer(int64)::id(n)
real(real64)::av(nz),par(*)
character(*)::fname
if(np/=1.or.sid/=0.or.nullspace/=0)error stop 'mock CRS contract'
labels=id;allocate(a(maxval(id),maxval(id)));a=0
 do k=1,nz
  if(min(ai(k),aj(k))<0.or.max(ai(k),aj(k))>=n)error stop 'mock CRS triplet index'
  i=int(id(ai(k)+1));j=int(id(aj(k)+1));if(i>0.and.j>0)a(i,j)=a(i,j)+av(k)
 enddo
h=0;ierr=0
end subroutine
subroutine crs_solve(h,x,b)
use mock_crs
integer::h,i,n,p(size(a,1)),info
real(real64)::x(size(labels)),b(size(labels)),ac(size(a,1),size(a,2)),rhs(size(a,1),1)
n=size(a,1);ac=a;rhs=0
 do i=1,size(labels)
  if(labels(i)>0)rhs(labels(i),1)=rhs(labels(i),1)+b(i)
 enddo
 call dgesv(n,1,ac,n,p,rhs,n,info)
 if(info/=0)error stop 'mock CRS singular'
 x=0
 do i=1,size(labels)
  if(labels(i)>0)x(i)=rhs(labels(i),1)
 enddo
end subroutine
subroutine crs_free(h)
use mock_crs
integer::h
deallocate(a,labels)
h=-1
end subroutine
