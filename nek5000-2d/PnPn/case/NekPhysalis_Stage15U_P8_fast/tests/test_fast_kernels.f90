program test_fast_kernels
use solver_gate_context
use stage14_fgmres,only:fgmres
use stage14_dist_assembly,only:setup_outer_gs
use stage14o_pre,only: block,enable_fast_block,block_apply=>apply,block_pre=>pre,block_solve=>solve
implicit none
integer,parameter::nvel=9,nprs=7,nquad=14,nel=4,npatch=5,nport=4
integer::ii,jj,kk,nseed,iter,st,n,icase,flag0,flag1
type(block)::bl,fl
real(real64)::br(3,4),by(3,4),byf(3,4),bz(3,4),bzf(3,4),bx(3,4),bxf(3,4)
integer(int64)::labels(12)
integer,allocatable::seed(:)
integer(int64)::ulab(2*nvel*nvel*nel),plab(nprs*nprs*nel)
real(real64)::vv(nquad,nvel),dd(nquad,nvel),rr(nquad,nvel,2),ss(nquad,nvel,2),pz0(nquad,nprs),qq(nquad,nprs,2)
real(real64)::gg(nquad),ww(nquad),radii(nel),um(size(ulab)),pm(size(plab)),px(npatch),yy(npatch)
real(real64)::uf(size(ulab)),pf(size(plab)),u0(size(ulab)),p0(size(plab)),u1(size(ulab)),p1(size(plab))
real(real64)::err1,err2,resid,mat(12,12),rhs(12),sol0(12),sol1(12),target(12),weight(12),B(12,4),vec(12),h(4)
real(real64),allocatable::aa(:),bb(:),ggu(:),rh(:),trial(:),basis(:,:)
call random_seed(size=nseed);allocate(seed(nseed));seed=12345;call random_seed(put=seed)
call random_number(vv);call random_number(dd);call random_number(rr);call random_number(ss)
call random_number(pz0);call random_number(qq)
gg=[(real(ii,real64)/nquad,ii=1,nquad)]
ww=1._real64/nquad;radii=[0._real64,1._real64,2._real64,3._real64]
ulab=[(int(ii,int64),ii=1,size(ulab))]
plab=[(int(ii,int64),ii=1,size(plab))]
! Port-touched and untouched elements share a GS label; output from the
! touched element must reach the untouched element after skipped local work.
ulab(2*nvel*nvel+1)=ulab(3)
plab(nprs*nprs+1)=plab(3)
um=1;pm=1;um(1)=0;pm(1)=0
call comm_start(comm,rank,nproc)
call outer_init(C%out,nel,nvel,nprs,nquad,vv,dd,rr,ss,pz0,qq,gg,ww,radii,ulab,plab,um,pm,comm,nproc)
C%nx=npatch;C%ni=nport;C%rank=rank
allocate(C%J(npatch,npatch),C%T(nport,npatch),C%S(nport,npatch),C%pu(size(ulab)),C%pp(size(plab)))
call random_number(C%J);call random_number(C%T);call random_number(C%S)
C%pu=0;C%pp=0
C%pu(1)=1;C%pu(3)=2;C%pp(1)=3
C%pu(4*nvel*nvel+5)=4;C%pp(2*nprs*nprs+3)=2
call setup_port_elements(C)
if(size(C%port_elements)/=2)error stop 'wrong port element count'
u0=0;p0=0
do icase=1,20
 call random_number(px);px=2*px-1
 call coupled_apply(C,px,u0,p0,yy,uf,pf,375._real64)
 call patch_to_outer(C,px,u1,p1)
 err1=maxval(abs(uf-u1));err2=maxval(abs(pf-p1))
 if(err1>1.e-12_real64.or.err2>1.e-12_real64)error stop 'patch_to_outer mismatch'
enddo
print *, 'PATCH_TO_OUTER_20_CASES_PASS',err1,err2
! Test real weighted-dot implementation and fixed operator recycling.
nx=npatch;nuL=size(ulab);npL=size(plab);nt=nx+nuL+npL
allocate(rs(nt),cs(nt),aa(nt),bb(nt),ggu(nt),rh(nt),trial(nt),basis(nt,3))
rs=1;cs=1;startup=.false.;step=125
call random_number(basis);call random_number(aa)
call wdots(basis,aa,h(:3))
do ii=1,3
 if(abs(h(ii)-wdot(basis(:,ii),aa))>1.e-12_real64*max(1._real64,abs(h(ii))))error stop 'weighted dot mismatch'
enddo
print *, 'BATCH_WEIGHTED_DOT_PASS'
do ii=1,3
 call recycle_insert(basis(:,ii))
enddo
if(recycle_n/=3)error stop 'recycle rank'
aa=matmul(basis,[0.2_real64,-0.4_real64,0.8_real64])
call scaled_action(aa,rh)
trial=0
call initial_increment_guess(trial,rh,ggu)
call scaled_action(ggu,bb)
resid=sqrt(wdot(bb-rh,bb-rh)/wdot(rh,rh))
if(resid>1.e-11_real64)error stop 'recycled projection failed'
print *, 'FIXED_OPERATOR_RECYCLE_PASS',resid
! Nonsymmetric manufactured linear equation with nonuniform weights.
call random_number(mat);mat=.08_real64*(mat-.5_real64)
do ii=1,12
 mat(ii,ii)=1._real64+ii*.1_real64
enddo
call random_number(target);weight=[(real(ii,real64)/12,ii=1,12)]
rhs=matmul(mat,target);sol0=0;sol1=0
call fgmres(action,identity,winner,rhs,sol0,8,120,1.e-12_real64,0._real64,iter,resid,st)
if(st/=0)error stop 'legacy fgmres'
call fgmres(action,identity,winner,rhs,sol1,8,120,1.e-12_real64,0._real64,iter,resid,st,multi)
if(st/=0.or.maxval(abs(sol1-target))>1.e-10_real64.or.maxval(abs(sol1-sol0))>1.e-10_real64)error stop 'batched fgmres'
print *, 'BATCH_FGMRES_TRUE_RESIDUAL_PASS',iter,resid,maxval(abs(sol1-sol0))
! Manufactured repeated matrix-bank blocks, shared GS replicas, masks,
! nontrivial restriction/prolongation, and identity coarse LU.
bl%n=3;bl%nc=2;bl%ng=4;bl%ne=4
labels=[1_int64,2_int64,3_int64,3_int64,4_int64,5_int64,5_int64,6_int64,7_int64,7_int64,8_int64,9_int64]
allocate(bl%a(3,3,2),bl%inv(3,3,2),bl%pr(3,2,2),bl%mult(3,4),bl%mask(3,4),bl%ids(2,4))
bl%ia=[1,2,1,2];bl%iv=[2,1,2,1];bl%ip=[1,1,2,2]
bl%a=0;bl%inv=0
do jj=1,2
 do ii=1,3
  bl%a(ii,ii,jj)=2._real64+ii+jj
  bl%inv(ii,ii,jj)=1._real64/(3+ii+jj)
 enddo
enddo
call random_number(bl%pr);bl%pr=.04_real64*bl%pr
bl%ids=reshape([1,2,2,3,3,4,4,1],[2,4])
call setup_outer_gs(bl%handle,labels,12,comm,nproc,by)
bl%mult=by;bl%mask=1;bl%mask(1,1)=0
bl%cf%n=4
bl%cf%pr=[1,2,3,4];bl%cf%pc=[1,2,3,4]
bl%cf%li=[1,2,3,4,5];bl%cf%ui=[1,2,3,4,5]
bl%cf%lj=[1,2,3,4];bl%cf%uj=[1,2,3,4]
bl%cf%lv=[1._real64,1._real64,1._real64,1._real64]
bl%cf%uv=bl%cf%lv
fl=bl;call enable_fast_block(fl)
do icase=1,30
 call random_number(br)
 call sum_outer_gs(bl%handle,br,12);br=br*bl%mult*bl%mask
 call block_apply(bl,br,by);call block_apply(fl,br,byf)
 call block_pre(bl,br,bz);call block_pre(fl,br,bzf)
 if(maxval(abs(by-byf))>1.e-12_real64.or.maxval(abs(bz-bzf))>1.e-12_real64)error stop 'grouped block mismatch'
 call block_solve(bl,br,bx,flag0);call block_solve(fl,br,bxf,flag1)
 if(flag0/=0.or.flag1/=0.or.maxval(abs(bx-bxf))>1.e-10_real64)error stop 'grouped PCG mismatch'
enddo
print *, 'GROUPED_APPLY_PRE_PCG_30_CASES_PASS',maxval(abs(by-byf)),maxval(abs(bz-bzf)),maxval(abs(bx-bxf))
call comm_finish(.true.)
contains
subroutine action(a,b)
real(real64),intent(in)::a(:)
real(real64),intent(out)::b(:)
b=matmul(mat,a)
end subroutine
subroutine identity(a,b)
real(real64),intent(in)::a(:)
real(real64),intent(out)::b(:)
b=a
end subroutine
real(real64) function winner(a,b)
real(real64),intent(in)::a(:),b(:)
winner=sum(weight*a*b)
end function
subroutine multi(a,b,c)
real(real64),intent(in)::a(:,:),b(:)
real(real64),intent(out)::c(:)
c=matmul(transpose(a),weight*b)
end subroutine
end program
