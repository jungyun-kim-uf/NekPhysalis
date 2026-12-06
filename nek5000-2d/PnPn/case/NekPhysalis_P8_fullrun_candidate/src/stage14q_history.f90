! Stage14Q: frozen patch time history and explicit convection.
! Only rank zero loads the patch quadrature; no independently rotated basis.
module stage14q_history
use iso_fortran_env,only:real64
implicit none
type quad
 integer::nb,nq
 integer,allocatable::ids(:)
 real(real64),allocatable::w(:),B(:,:),Z(:,:),D(:,:),L(:,:,:),Lz(:,:,:),Lr(:,:,:),E(:,:,:),Ez(:,:,:),Er(:,:,:)
end type
type patch_history
 integer::nx,n,nv,nc,ne,nels
 integer,allocatable::vr(:),ci(:),ei(:)
 real(real64),allocatable::H(:,:),R(:,:),Lo(:,:),m0(:),c0(:)
 type(quad),allocatable::Q(:)
end type
contains
subroutine load_history(P,path)
type(patch_history)::P
character(*)::path
integer::i,u,nb,nq
open(newunit=u,file=path,status='old',access='stream',form='unformatted',action='read',convert='little_endian')
read(u)P%nx,P%n,P%nv,P%nc,P%ne,P%nels
allocate(P%H(P%nx,P%nx),P%R(2*P%n,P%nv),P%Lo(2*P%n,P%nc),P%vr(P%nv),P%ci(P%nc),P%ei(P%ne),P%m0(P%nx),P%c0(P%nx),P%Q(P%nels))
read(u)P%H,P%R,P%Lo,P%vr,P%ci,P%ei,P%m0,P%c0
do i=1,P%nels
 associate(q=>P%Q(i))
 read(u)nb,nq
 q%nb=nb;q%nq=nq
 allocate(q%ids(nb),q%w(nq),q%B(nq,nb),q%Z(nq,nb),q%D(nq,nb),q%L(nq,2,P%nc),q%Lz(nq,2,P%nc),q%Lr(nq,2,P%nc),q%E(nq,2,P%ne),q%Ez(nq,2,P%ne),q%Er(nq,2,P%ne))
 read(u)q%ids,q%w,q%B,q%Z,q%D,q%L,q%Lz,q%Lr,q%E,q%Ez,q%Er
 end associate
enddo
close(u)
end subroutine
subroutine patch_mc(P,x,m,c,defect)
type(patch_history),intent(in)::P
real(real64),intent(in)::x(P%nx)
real(real64),intent(out)::m(P%nx),c(P%nx),defect
real(real64)::u(2*P%n),cc(P%nc),ee(P%ne),f(2*P%n),fe(P%ne),mf(2*P%n),me(P%ne),mc(P%nx)
real(real64),allocatable::v(:,:),vz(:,:),vr(:,:),a(:,:)
integer::i,k,nq
cc=x(P%ci);ee=x(P%ei);u=matmul(P%R,x(P%vr))-matmul(P%Lo,cc)
f=0;fe=0;mf=0;me=0
do i=1,P%nels
 associate(q=>P%Q(i))
 nq=q%nq
 allocate(v(nq,2),vz(nq,2),vr(nq,2),a(nq,2))
 do k=1,2
 v(:,k)=matmul(q%B,u(q%ids+(k-1)*P%n))+matmul(q%L(:,k,:),cc)+matmul(q%E(:,k,:),ee)
 vz(:,k)=matmul(q%Z,u(q%ids+(k-1)*P%n))+matmul(q%Lz(:,k,:),cc)+matmul(q%Ez(:,k,:),ee)
 vr(:,k)=matmul(q%D,u(q%ids+(k-1)*P%n))+matmul(q%Lr(:,k,:),cc)+matmul(q%Er(:,k,:),ee)
 enddo
 do k=1,2
 a(:,k)=v(:,1)*vz(:,k)+v(:,2)*vr(:,k)
 f(q%ids+(k-1)*P%n)=f(q%ids+(k-1)*P%n)+matmul(transpose(q%B),q%w*a(:,k))
 mf(q%ids+(k-1)*P%n)=mf(q%ids+(k-1)*P%n)+matmul(transpose(q%B),q%w*v(:,k))
 fe=fe+matmul(transpose(q%E(:,k,:)),q%w*a(:,k))
 me=me+matmul(transpose(q%E(:,k,:)),q%w*v(:,k))
 enddo
 deallocate(v,vz,vr,a)
 end associate
enddo
m=matmul(P%H,x);c=0;mc=0
c(P%vr)=matmul(transpose(P%R),f);c(P%ei)=fe
mc(P%vr)=matmul(transpose(P%R),mf);mc(P%ei)=me
defect=norm2(mc-m)/max(norm2(m),tiny(1._real64))
end subroutine
end module
