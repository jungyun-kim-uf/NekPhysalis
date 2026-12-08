module stage14o_pre
use iso_fortran_env,only:real64,int64
use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
use stage14_dist_assembly,only:sum_outer_gs
use stage14p_coarse,only:coarse_factor,read_coarse,coarse_solve,u4_coarse_apply
implicit none
! Mutually exclusive block timing buckets (rank-local walltime):
! apply local, apply GS, Schwarz local, coarse reduction, coarse LU,
! Schwarz GS, weighted inner reductions (including local dot).
real(real64)::block_times(7)=0
integer::block_counts(3)=0 ! apply, Schwarz pre, inner
logical::u4_fuse=.false.,u4_use_cache=.false.
integer::u4_fused_calls=0,u4_coarse_calls=0
logical::u7_xxt_active=.false.
integer::u7_xxt_calls=0
real(real64)::u7_xxt_seconds=0._real64
integer::inverse_counts(4)=0 ! converged PCG, diagonal inverse, one Schwarz/coarse cycle
type group_plan
 integer,allocatable::idx(:),start(:)
end type
type block
 logical::fast=.false.
 integer::inverse_mode=0
 real(real64),allocatable::dinv(:,:)
 type(group_plan)::ga,gi,gp
 real(real64),allocatable::sqrtmult(:,:),multmask(:,:),sqrtmask(:,:)
 integer::n,nc,ng,ne,handle
 real(real64),allocatable::a(:,:,:),inv(:,:,:),pr(:,:,:),mult(:,:),mask(:,:)
 integer,allocatable::ids(:,:),ia(:),iv(:),ip(:)
 type(coarse_factor)::cf
 integer::u7_xxt_handle=-1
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
real(real64)::c(b%ng),w(b%ng),v(b%nc),a(b%n,b%ne),co(b%nc,b%ne),co_out(b%nc,b%ne)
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
 if(.not.(u7_xxt_active.and.b%u7_xxt_handle>=0))then
 do j=1,b%nc
 k=b%ids(j,e)
 if(k>0)c(k)=c(k)+v(j)
 enddo
 endif
enddo
block_times(3)=block_times(3)+block_now()-t0;t0=block_now()
if(u7_xxt_active.and.b%u7_xxt_handle>=0)then
 ! co contains unassembled element-local coarse RHS, including original weights.
 ! Native XXT sums duplicates itself; no replicated coarse RHS or solution.
 if(.not.b%fast.or..not.u4_fuse.or..not.u4_use_cache)error stop 'U7 XXT mode contract'
 block_times(4)=block_times(4)+block_now()-t0;t0=block_now()
 call crs_solve(b%u7_xxt_handle,co_out,co)
 co=co_out
 u7_xxt_calls=u7_xxt_calls+1;u4_coarse_calls=u4_coarse_calls+1
 u7_xxt_seconds=u7_xxt_seconds+block_now()-t0
else
call gop(c,w,'+  ',b%ng)
block_times(4)=block_times(4)+block_now()-t0;t0=block_now()
if(u4_use_cache)then
 call u4_coarse_apply(b%cf,c)
 u4_coarse_calls=u4_coarse_calls+1
else
 call coarse_solve(b%cf,c)
endif
endif
block_times(5)=block_times(5)+block_now()-t0;t0=block_now()
if(.not.(u7_xxt_active.and.b%u7_xxt_handle>=0))then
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
endif
if(b%fast)call grouped_matmul(b%pr,b%gp,co,a,.false.)
block_times(3)=block_times(3)+block_now()-t0;t0=block_now()
if(u4_fuse)then
 ! Multiplicity is constant for every replica of a label (audited at startup).
 z=z+a*b%mult
 call sum_outer_gs(b%handle,z,size(z))
 z=z*b%mask
 u4_fused_calls=u4_fused_calls+1
else
 call sum_outer_gs(b%handle,z,size(z))
 call sum_outer_gs(b%handle,a,size(a))
 z=(z+a*b%mult)*b%mask
endif
block_times(6)=block_times(6)+block_now()-t0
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
! These are explicit alternative PRECONDITIONER actions, not new target operators.
! Exact PCG retains its original tolerance/iteration cap and failure reporting.
subroutine configure_inverse(b,mode)
 type(block),intent(inout)::b
 integer,intent(in)::mode
 integer::e,j
 real(real64)::d(b%n,b%ne),bad(1),work(1)
 b%inverse_mode=mode
 if(mode/=1)return
 ! For binary masks, the exact assembled diagonal of the existing block action.
 bad(1)=0
 if(any(b%mask/=0._real64.and.b%mask/=1._real64))bad(1)=1
 do e=1,b%ne
  do j=1,b%n
   d(j,e)=b%a(j,j,b%ia(e))*b%mask(j,e)
  enddo
 enddo
 call sum_outer_gs(b%handle,d,size(d))
 d=d*b%mask
 if(any((d<=0._real64.or..not.ieee_is_finite(d)).and.b%mask/=0._real64))bad(1)=1
 call gop(bad,work,'+  ',1)
 if(bad(1)/=0)error stop 'invalid assembled diagonal or nonbinary mask'
 allocate(b%dinv(b%n,b%ne));b%dinv=0
 where(b%mask/=0._real64)b%dinv=1._real64/d
end subroutine
subroutine apply_inverse(b,f,x,flag)
 type(block),intent(inout)::b
 real(real64),intent(in)::f(b%n,b%ne)
 real(real64),intent(out)::x(b%n,b%ne)
 integer,intent(out)::flag
 real(real64)::bad(1),work(1),r(b%n,b%ne)
 select case(b%inverse_mode)
 case(0)
  inverse_counts(1)=inverse_counts(1)+1
  call solve(b,f,x,flag)
  return
 case(1)
  inverse_counts(2)=inverse_counts(2)+1
  x=b%dinv*f
 case(2)
  inverse_counts(3)=inverse_counts(3)+1
  r=f*b%mask
  call pre(b,r,x)
 case(3)
  inverse_counts(4)=inverse_counts(4)+1
  call local_inverse(b,f,x)
 case default
  error stop 'unknown inverse mode' 
 end select
 ! Approximation paths are not PCG solves. Flag means invalid output, not
 ! failure to meet a changed inner tolerance; full FGMRES gates are unchanged.
 bad(1)=0
 if(any(.not.ieee_is_finite(x)))bad(1)=1
 call gop(bad,work,'+  ',1)
 flag=0
 if(bad(1)/=0)flag=1
end subroutine
! One-level weighted additive Schwarz without the coarse solve.
! This is an approximate inverse used ONLY inside outer FGMRES.
subroutine local_inverse(b,r,z)
 type(block),intent(in)::b
 real(real64),intent(in)::r(b%n,b%ne)
 real(real64),intent(out)::z(b%n,b%ne)
 real(real64)::t0
 t0=block_now()
 call grouped_matmul(b%inv,b%gi,b%sqrtmask*r,z,.false.)
 z=b%sqrtmult*z
 block_times(3)=block_times(3)+block_now()-t0;t0=block_now()
 call sum_outer_gs(b%handle,z,size(z))
 block_times(6)=block_times(6)+block_now()-t0
 z=z*b%mask
end subroutine

! Assemble the *existing* masked Galerkin coarse operator, not Nek PNPN-2 pressure.
! The actual offline LU is the authority: if A_c * LU^{-1} r != r, reject.
subroutine u7_galerkin(b,ac)
 type(block),intent(in)::b
 real(real64),intent(out)::ac(b%nc,b%nc,b%ne)
 real(real64)::p(b%n,b%nc)
 integer::e,j
 do e=1,b%ne
  p=b%pr(:,:,b%ip(e))
  do j=1,b%nc
   p(:,j)=p(:,j)*b%mask(:,e)
   if(b%ids(j,e)<=0)p(:,j)=0
  enddo
  ac(:,:,e)=matmul(transpose(p),matmul(b%a(:,:,b%ia(e)),p))
 enddo
end subroutine
subroutine u7_coarse_action(b,ac,x,y)
 type(block),intent(in)::b
 real(real64),intent(in)::ac(b%nc,b%nc,b%ne),x(b%ng)
 real(real64),intent(out)::y(b%ng)
 real(real64)::v(b%nc),w(b%nc),work(b%ng)
 integer::e,j,k
 y=0
 do e=1,b%ne
  v=0
  do j=1,b%nc
   k=b%ids(j,e);if(k>0)v(j)=x(k)
  enddo
  w=matmul(ac(:,:,e),v)
  do j=1,b%nc
   k=b%ids(j,e);if(k>0)y(k)=y(k)+w(j)
  enddo
 enddo
 call gop(y,work,'+  ',b%ng)
end subroutine
subroutine u7_xxt_init(b,comm,rank,nproc)
 type(block),intent(inout)::b
 integer,intent(in)::comm,rank,nproc
 real(real64),allocatable::ac(:,:,:),rhs(:),x(:),y(:),counts(:),work(:),localrhs(:,:),localx(:,:),ref(:,:)
 integer,allocatable::ai(:),aj(:)
 integer(int64),allocatable::ids(:)
 integer::e,i,j,k,l,n,nz,probe,ierr,handle
 real(real64)::err(2),ew(2),par(15),t0,elapsed(1),et(1),scale,bad(1),bw(1)
 character(1)::filename
 t0=block_now()
 if(b%u7_xxt_handle>=0)error stop 'U7 duplicate native handle'
 n=b%ne*b%nc;nz=n*b%nc
 allocate(ac(b%nc,b%nc,b%ne),rhs(b%ng),x(b%ng),y(b%ng),counts(b%ng),work(b%ng))
 allocate(localrhs(b%nc,b%ne),localx(b%nc,b%ne),ref(b%nc,b%ne),ai(nz),aj(nz),ids(n))
 bad=0
 if(any(b%ids>b%ng))bad=1
 if(any(b%mask/=0._real64.and.b%mask/=1._real64))bad=1
 call gop(bad,bw,'+  ',1)
 if(bad(1)/=0)error stop 'U7 invalid coarse IDs or mask'
 call u7_galerkin(b,ac)
 err=0;counts=0
 do e=1,b%ne
  scale=max(maxval(abs(ac(:,:,e))),tiny(1._real64))
  err(1)=max(err(1),maxval(abs(ac(:,:,e)-transpose(ac(:,:,e))))/scale)
  do j=1,b%nc
   k=b%ids(j,e);if(k>0)counts(k)=counts(k)+1
  enddo
 enddo
 if(.not.all(ieee_is_finite(ac)))err(1)=huge(1._real64)
 call gop(counts,work,'+  ',b%ng)
 if(any(counts<1))err(2)=1
 call gop(err,ew,'M  ',2)
 if(rank==0)print *, 'U7_COARSE_TOPOLOGY',b%ng,b%nc,err
 if(maxval(err)>1.e-12_real64)error stop 'U7 asymmetric or incomplete coarse matrix'
 ! Probe the actual original LU on three different full-support vectors.
 ! The factor may encode another mask/shift convention. Never silently change it.
 do probe=1,3
  do j=1,b%ng
   rhs(j)=sin(real(j*probe,real64)*.17_real64)+cos(real(j,real64)*.013_real64*probe)
  enddo
  x=rhs;call coarse_solve(b%cf,x)
  call u7_coarse_action(b,ac,x,y)
  err(1)=norm2(y-rhs)/max(norm2(rhs),tiny(1._real64))
  err(2)=dot_product(x,rhs)
  if(rank==0)print *, 'U7_COARSE_ASSEMBLY',probe,err
  if(.not.all(ieee_is_finite(err)).or.err(1)>1.e-9_real64.or.err(2)<=0)error stop 'U7 coarse Galerkin/LU mismatch; XXT rejected'
 enddo
 ! Actual native crs_setup accepts 64-bit IDs, zero-based local triplets,
 ! full symmetric matrix and unassembled RHS; ID 0 means excluded.
 ids=int(reshape(b%ids,[n]),int64);where(ids<0)ids=0
 l=0
 do e=1,b%ne
  do j=1,b%nc
   do i=1,b%nc
    l=l+1;ai(l)=(e-1)*b%nc+i-1;aj(l)=(e-1)*b%nc+j-1
   enddo
  enddo
 enddo
 par=0;filename=achar(0);ierr=0
 call crs_setup(handle,0,comm,nproc,n,ids,nz,ai,aj,ac,0,par,filename,ierr)
 bad=0;if(ierr/=0.or.handle<0)bad=1
 call gop(bad,bw,'+  ',1)
 if(bad(1)/=0)error stop 'U7 native XXT setup failure'
 b%u7_xxt_handle=handle
 do probe=1,3
  do j=1,b%ng
   rhs(j)=sin(real(j*probe,real64)*.17_real64)+cos(real(j,real64)*.013_real64*probe)
  enddo
  x=rhs;call coarse_solve(b%cf,x)
  localrhs=0;ref=0
  do e=1,b%ne
   do j=1,b%nc
    k=b%ids(j,e)
    if(k>0)then
     localrhs(j,e)=rhs(k)/counts(k);ref(j,e)=x(k)
    endif
   enddo
  enddo
  call crs_solve(handle,localx,localrhs)
  err(1)=norm2(localx-ref)/max(norm2(ref),tiny(1._real64))
  err(2)=maxval(abs(localx-ref))/max(maxval(abs(ref)),tiny(1._real64))
  if(.not.all(ieee_is_finite(err)))err=huge(1._real64)
  call gop(err,ew,'M  ',2)
  if(rank==0)print *, 'U7_XXT_AUDIT',probe,err
  if(maxval(err)>1.e-9_real64)error stop 'U7 native XXT action differs from original LU'
 enddo
 elapsed(1)=block_now()-t0;call gop(elapsed,et,'M  ',1)
 if(rank==0)print *, 'U7_XXT_SETUP_SECONDS',elapsed(1)
end subroutine
subroutine u7_xxt_free(b)
 type(block),intent(inout)::b
 if(b%u7_xxt_handle>=0)call crs_free(b%u7_xxt_handle)
 b%u7_xxt_handle=-1
end subroutine

end module
