program test_u4
use iso_fortran_env,only:real64,int64
use stage14_tensor_gs
use stage14o_pre
use stage14p_coarse
implicit none
integer,parameter::nv=9,np=7,nq=14,ne=5,nu=2*nv*nv,nn=np*np
integer(int64)::lu(nu*ne),lp(nn*ne)
real(real64)::V(nq,nv),D(nq,nv),R(nq,nv,2),S(nq,nv,2),Pz(nq,np),Q(nq,np,2),g(nq),w(nq),r0(ne),mu(nu*ne),mp(nn*ne)
real(real64)::u(nu*ne),p(nn*ne),f(nu*ne),fp(nn*ne),f2(nu*ne),fp2(nn*ne),dg(nu*ne),dv(nn*ne),err(3),worst(3)
real(real64)::x(4),y(4),z(4),e1,e2,rhs(2,2),a(2,2),b0(2,2)
type(outer_context)::C
type(coarse_factor)::cf
type(block)::blk
integer::i,j,k,nseed
integer,allocatable::seed(:)
call random_seed(size=nseed);allocate(seed(nseed));seed=1704;call random_seed(put=seed)
call random_number(V);call random_number(D);call random_number(R);call random_number(S);call random_number(Pz);call random_number(Q)
V=V-.5;D=D-.5;R=R-.5;S=S-.5;Pz=Pz-.5;Q=Q-.5
w=1._real64/nq;g=[(real(i,real64)/(nq+1),i=1,nq)];r0=[0._real64,1._real64,2._real64,1._real64,0._real64]
lu=[(int(i,int64),i=1,nu*ne)];lp=[(int(i,int64),i=1,nn*ne)]
lu(nu+1)=lu(2);lu(nu+2)=lu(3);lp(nn+1)=lp(2);lp(nn+2)=lp(3)
mu=1;mp=1;mu(2)=0;mu(nu+1)=0;mp(2)=0;mp(nn+1)=0
call outer_init(C,ne,nv,np,nq,V,D,R,S,Pz,Q,g,w,r0,lu,lp,mu,mp,0,1)
call u4_bank_init(C);if(size(C%bank,3)/=3)error stop 'radial grouping'
worst=0
 do k=1,40
  call random_number(u);call random_number(p);u=(u-.5_real64)*mu;p=(p-.5_real64)*mp
  u(nu+2)=u(3);p(nn+2)=p(3)
  u4_bank_active=.false.
  call outer_apply(C,u,p,f,fp,.02_real64,1._real64,375._real64,0,.false.)
  call outer_div_only(C,u,dv);call outer_grad_only(C,p,dg)
  u4_bank_active=.true.
  call outer_apply(C,u,p,f2,fp2,.02_real64,1._real64,375._real64,0,.false.)
  err(1)=max(maxval(abs(f-f2))/max(1._real64,maxval(abs(f))),maxval(abs(fp-fp2))/max(1._real64,maxval(abs(fp))))
  call outer_div_only(C,u,fp2);call outer_grad_only(C,p,f2)
  err(2)=maxval(abs(fp2-dv))/max(1._real64,maxval(abs(dv)))
  err(3)=maxval(abs(f2-dg))/max(1._real64,maxval(abs(dg)))
  worst=max(worst,err)
 enddo
if(maxval(worst)>5.e-12_real64)error stop 'bank mismatch'
print *, 'BANK_FULL_DIV_GRAD_40_PASS',worst
! Nonidentity row and column permutations and nontrivial sparse factors.
cf%n=4;cf%pr=[3,1,4,2];cf%pc=[2,4,1,3]
cf%li=[1,2,4,7,11];cf%lj=[1,1,2,1,2,3,1,2,3,4]
cf%lv=[1._real64,.2_real64,1._real64,-.1_real64,.3_real64,1._real64,.25_real64,-.2_real64,.1_real64,1._real64]
cf%ui=[1,5,8,10,11];cf%uj=[1,2,3,4,2,3,4,3,4,4]
cf%uv=[2._real64,.3_real64,-.2_real64,.1_real64,3._real64,.2_real64,-.2_real64,4._real64,.5_real64,5._real64]
e1=0;e2=0
 do k=1,20
  call random_number(x);y=x;call coarse_solve(cf,y);z=0
  do i=0,31
   call u4_coarse_init(cf,i,32)
   z=z+matmul(cf%cache,x(cf%cache_lo:cf%cache_hi))
   deallocate(cf%cache)
  enddo
  e1=max(e1,norm2(z-y)/norm2(y))
  call u4_coarse_init(cf,0,1);z=x;call u4_coarse_apply(cf,z);deallocate(cf%cache)
  e2=max(e2,norm2(z-y)/norm2(y))
 enddo
if(max(e1,e2)>1.e-12_real64)error stop 'coarse cache mismatch'
print *, 'COARSE_PERMUTED_32_PARTITION_AND_SERIAL_PASS',e1,e2
! Actual serial GS implementation on a shared label, unequal masks.
blk%n=2;blk%ne=2;blk%nc=1;blk%ng=1
call setup_test_gs()
allocate(blk%a(2,2,1),blk%inv(2,2,1),blk%pr(2,1,1),blk%mask(2,2))
blk%ia=[1,1];blk%iv=[1,1];blk%ip=[1,1];blk%ids=reshape([1,1],[1,2])
blk%a(:,:,1)=reshape([2._real64,.2_real64,.2_real64,3._real64],[2,2]);blk%inv(:,:,1)=reshape([3._real64,-.2_real64,-.2_real64,2._real64],[2,2])/5.96_real64
blk%pr=1;blk%mask=1;blk%mask(2,2)=0
blk%cf%n=1;blk%cf%pr=[1];blk%cf%pc=[1];blk%cf%li=[1,2];blk%cf%lj=[1];blk%cf%lv=[1._real64]
blk%cf%ui=[1,2];blk%cf%uj=[1];blk%cf%uv=[4._real64]
call enable_fast_block(blk);call u4_coarse_init(blk%cf,0,1)
e1=0
 do k=1,40
  call random_number(rhs);rhs=rhs*blk%mask;rhs(2,1)=rhs(1,2)
  u4_fuse=.false.;u4_use_cache=.false.;call pre(blk,rhs,a)
  u4_fuse=.true.;u4_use_cache=.true.;call pre(blk,rhs,b0)
  e1=max(e1,maxval(abs(a-b0)))
  if(b0(2,2)/=0.or.b0(2,1)/=b0(1,2))error stop 'mask or replica'
 enddo
if(e1>1.e-12_real64)error stop 'GS fusion mismatch'
print *, 'FUSED_SCHWARZ_40_PASS',e1
contains
subroutine setup_test_gs()
use stage14_dist_assembly,only:setup_outer_gs
real(real64)::inv(4)
call setup_outer_gs(blk%handle,[1_int64,2_int64,2_int64,3_int64],4,0,1,inv)
blk%mult=reshape(inv,[2,2])
end subroutine
end program
