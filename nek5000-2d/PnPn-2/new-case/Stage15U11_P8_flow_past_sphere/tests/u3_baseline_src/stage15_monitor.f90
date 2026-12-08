! Exact physical monitor using factored original-basis evaluation maps.
! Independent of time advancement.  No forcing or state modifications.
module stage15_monitor
 use iso_fortran_env, only: real64,int64
 use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
 implicit none
 type csr
  integer,allocatable::ptr(:),col(:)
  real(real64),allocatable::val(:)
 end type
 type wall_monitor
  integer::nx=0,nf=0,nv=0,nw=0,nd=0,nc=0,ic=0
  real(real64),allocatable::T(:,:),w(:),un(:,:),ut(:,:),p(:,:),tz(:,:),tr(:,:),force(:,:),extract(:,:)
  type(csr)::du,dt
 end type
contains
 subroutine read_csr(iu,A,nd,nv,nnz)
 integer,intent(in)::iu,nd,nv,nnz
 type(csr),intent(out)::A
 allocate(A%ptr(nd+1),A%col(nnz),A%val(nnz))
 read(iu)A%ptr,A%col,A%val
 if(A%ptr(1)/=1.or.A%ptr(nd+1)/=nnz+1)error stop 'CSR endpoint'
 if(any(A%ptr(2:)<A%ptr(:nd)))error stop 'CSR pointer order'
 if(any(A%col<1).or.any(A%col>nv))error stop 'CSR column'
 if(.not.all(ieee_is_finite(A%val)))error stop 'CSR nonfinite'
 end subroutine
 subroutine load_monitor(C,path,nx)
 type(wall_monitor),intent(out)::C
 character(*),intent(in)::path
 integer,intent(in)::nx
 integer::iu,magic,ndu,ndt
 integer(int64)::nb,want,nf,nw,nd
 open(newunit=iu,file=trim(path),access='stream',form='unformatted',status='old',action='read',convert='little_endian')
 read(iu)magic,C%nx,C%nf,C%nv,C%nw,C%nd,C%nc,C%ic,ndu,ndt
 if(magic/=150153.or.C%nx/=nx.or.C%nw/=1024.or.C%nd/=20001.or.C%nc/=16)error stop 'exact monitor header'
 if(C%nf<1.or.C%nf>4000.or.C%nv<1.or.C%nv>C%nf.or.C%ic<1.or.C%ic+C%nc-1>C%nv)error stop 'exact map dimensions'
 if(ndu<1.or.ndt<1.or.int(ndu,int64)>int(C%nd,int64)*C%nv.or.int(ndt,int64)>int(C%nd,int64)*C%nv)error stop 'exact map nnz'
 nf=C%nf;nw=C%nw;nd=C%nd
 want=40_int64+8*(nf*nx+nw+5*nw*nf+4*nf+C%nc*nf)+8*(nd+1)+12*(int(ndu,int64)+ndt)
 inquire(unit=iu,size=nb)
 if(nb/=want)error stop 'exact map bytes'
 allocate(C%T(C%nf,nx),C%w(C%nw),C%un(C%nw,C%nf),C%ut(C%nw,C%nf),C%p(C%nw,C%nf),C%tz(C%nw,C%nf),C%tr(C%nw,C%nf))
 allocate(C%force(4,C%nf),C%extract(C%nc,C%nf))
 read(iu)C%T,C%w,C%un,C%ut,C%p,C%tz,C%tr,C%force,C%extract
 call read_csr(iu,C%du,C%nd,C%nv,ndu);call read_csr(iu,C%dt,C%nd,C%nv,ndt)
 close(iu)
 if(any(C%w<=0).or.abs(sum(C%w)-1._real64)>1.e-12_real64)error stop 'exact weights'
 if(.not.all(ieee_is_finite(C%T)).or..not.all(ieee_is_finite(C%w)).or..not.all(ieee_is_finite(C%un)).or. &
    .not.all(ieee_is_finite(C%ut)).or..not.all(ieee_is_finite(C%p)).or..not.all(ieee_is_finite(C%tz)).or. &
    .not.all(ieee_is_finite(C%tr)).or..not.all(ieee_is_finite(C%force)).or..not.all(ieee_is_finite(C%extract)))error stop 'exact map nonfinite'
 end subroutine
 function csr_max(A,z,nd) result(m)
 type(csr),intent(in)::A
 real(real64),intent(in)::z(:)
 integer,intent(in)::nd
 integer::i,j
 real(real64)::m,s
 m=0
 do i=1,nd
  s=0
  do j=A%ptr(i),A%ptr(i+1)-1
   s=s+A%val(j)*z(A%col(j))
  enddo
  m=max(m,abs(s))
 enddo
 end function
 subroutine monitor_values(C,x,y)
 type(wall_monitor),intent(in)::C
 real(real64),intent(in)::x(C%nx)
 real(real64),intent(out)::y(12)
 real(real64)::z(C%nf),un(C%nw),ut(C%nw),p(C%nw),tz(C%nw),tr(C%nw),f(4),d(C%nc),c0(C%nc)
 z=matmul(C%T,x)
 un=matmul(C%un,z);ut=matmul(C%ut,z);p=matmul(C%p,z)
 tz=matmul(C%tz,z);tr=matmul(C%tr,z)
 f=matmul(C%force,z)
 c0=100*z(C%ic:C%ic+C%nc-1)
 d=matmul(C%extract,z)-c0
 y=[sqrt(sum(C%w*un**2)),sqrt(sum(C%w*ut**2)),csr_max(C%du,z,C%nd),csr_max(C%dt,z,C%nd), &
    4*acos(-1._real64)*.005_real64**2*sum(C%w*abs(un)),f, &
    norm2(d)/max(norm2(c0),tiny(1._real64)),sqrt(sum(C%w*p**2)),sqrt(sum(C%w*(tz**2+tr**2)))]
 if(.not.all(ieee_is_finite(y)))error stop 'exact monitor output nonfinite'
 end subroutine
 subroutine report_monitor(C,x,step)
 type(wall_monitor),intent(in)::C
 real(real64),intent(in)::x(C%nx)
 integer,intent(in)::step
 real(real64)::y(12)
 call monitor_values(C,x,y)
 write(*,'(a,1x,i0,12(1x,es24.16))') 'EXACT_WALL_FORCE_CLOSURE',step,y
 flush(6)
 if(maxval(y(1:2))>1.e-4_real64.or.maxval(y(3:4))>1.e-3_real64.or.y(10)>1.e-8_real64)error stop 'exact physical acceptance'
 end subroutine
end module
