program test_u7
use iso_fortran_env,only:real64,int64
use stage14o_pre
use stage15u3_patch
use stage14_dist_assembly,only:setup_outer_gs
implicit none
type(block)::b
integer,parameter::n=4,ne=3,nc=2,ng=3,m=53
integer::e,j,k,piv(m),info,pr(ng),pc(ng),z,ii,jj,li(ng+1),ui(ng+1),lj(6),uj(6)
real(real64)::mat(n,n),prj(n,nc),ac(nc,nc,ne),a(ng,ng),lu(ng,ng),lv(6),uv(6),rhs(n,ne),v0(n,ne),v1(n,ne),mult(n*ne),err,ew
real(real64)::Kp(m,m),Lp(m,m),row(m),col(m),r(m),x(m),y(m),ref(m),normr
integer(int64)::labels(n*ne)
character(20)::arg
call get_command_argument(1,arg)
b%n=n;b%nc=nc;b%ng=ng;b%ne=ne
allocate(b%a(n,n,1),b%inv(n,n,1),b%pr(n,nc,1),b%ids(nc,ne),b%ia(ne),b%iv(ne),b%ip(ne),b%mask(n,ne),b%mult(n,ne))
b%a=0;b%inv=0
 do j=1,n
 b%a(j,j,1)=2+j;b%inv(j,j,1)=1/b%a(j,j,1)
 enddo
b%a(2,3,1)=-.15;b%a(3,2,1)=-.15
b%pr(:,:,1)=reshape([1._real64,.6_real64,.2_real64,0._real64,0._real64,.4_real64,.8_real64,1._real64],[n,nc]);b%ia=1;b%iv=1;b%ip=1
b%ids=reshape([1,2,2,3,3,0],[nc,ne]);b%mask=1;b%mask(4,3)=0
labels=[1_int64,2_int64,3_int64,4_int64,4_int64,5_int64,6_int64,7_int64,7_int64,8_int64,9_int64,10_int64]
call setup_outer_gs(b%handle,labels,n*ne,0,1,mult);b%mult=reshape(mult,[n,ne]);call enable_fast_block(b)
call u7_galerkin(b,ac);a=0
 do e=1,ne
 do j=1,nc
 do k=1,nc
 ii=b%ids(j,e);jj=b%ids(k,e);if(ii>0.and.jj>0)a(ii,jj)=a(ii,jj)+ac(j,k,e)
 enddo
 enddo
 enddo
if(trim(arg)=='bad')a(1,1)=a(1,1)*1.1_real64
lu=a;call dgetrf(ng,ng,lu,ng,pr,info);if(info/=0.or.any(pr/=[1,2,3]))error stop 'fixture factor'
b%cf%n=ng;b%cf%pr=[1,2,3];b%cf%pc=[1,2,3];b%cf%cache_mode=1;b%cf%cache_rank=0
z=0;li(1)=1
 do j=1,ng
 do k=1,j
 z=z+1;lj(z)=k;lv(z)=lu(j,k);if(j==k)lv(z)=1
 enddo
 li(j+1)=z+1
 enddo
z=0;ui(1)=1
 do j=1,ng
 do k=j,ng
 z=z+1;uj(z)=k;uv(z)=lu(j,k)
 enddo
 ui(j+1)=z+1
 enddo
b%cf%li=li;b%cf%lj=lj;b%cf%lv=lv;b%cf%ui=ui;b%cf%uj=uj;b%cf%uv=uv
call u7_xxt_init(b,0,0,1)
u4_use_cache=.true.;u4_fuse=.true.;err=0
 do k=1,12
 rhs=reshape([(sin(real(j*k,real64)),j=1,n*ne)],[n,ne]);u7_xxt_active=.false.;call pre(b,rhs,v0)
 u7_xxt_active=.true.;call pre(b,rhs,v1);err=max(err,norm2(v0-v1)/norm2(v0))
 enddo
if(err>1.e-12_real64)error stop 'mock CRS pre mismatch'
print *, 'SERIAL_MOCK_CRS_SHARED_IDS_AND_MASK_PASS',err
call u7_xxt_free(b)
! Actual fused patch cache implementation using the U3 factor, with row/column scales and nontrivial pivots.
 do j=1,m
 row(j)=.5_real64+.01_real64*j;col(j)=1.5_real64-.01_real64*j
 do k=1,m
 Kp(j,k)=.01_real64*sin(real(j*k,real64));if(j==k)Kp(j,k)=Kp(j,k)+2
 enddo
 enddo
r=Kp(1,:);Kp(1,:)=Kp(2,:);Kp(2,:)=r
 do j=1,m
 Lp(:,j)=row*Kp(:,j)*col(j)
 enddo
call dgetrf(m,m,Lp,m,piv,info);if(info/=0)error stop 'patch fixture factor'
call u3_patch_init(Lp,piv,0,1,2);call u7_patch_init(Kp,Lp,piv,row,col);err=0;ew=0
 do k=1,16
 r=[(sin(real(j*k,real64)),j=1,m)]
 u7_patch_fused=.false.;call u3_patch_apply(Kp,Lp,piv,row,col,r,x)
 u7_patch_fused=.true.;call u3_patch_apply(Kp,Lp,piv,row,col,r,y)
 err=max(err,norm2(x-y)/norm2(x));ew=max(ew,norm2(matmul(Kp,y)-r)/norm2(r))
 enddo
if(max(err,ew)>1.e-12_real64)error stop 'fused patch mismatch'
print *, 'FUSED_PATCH_ORIGINAL_REFINEMENT_PASS',err,ew
end program
