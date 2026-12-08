! Stage14I: native-interface module for an enriched mixed SEM exterior.
! Calls the actual 9R GSLIB/gop signatures. Not hooked into PLAN4.
! The caller must supply rank-local element data, separate P8/P6 labels,
! replicated conforming trial vectors and the correct homogeneous masks.
module stage14_tensor_gs
use iso_fortran_env, only: real64,int64
use stage14_tensor, only: tensor_batch,element
use stage14_dist_assembly, only: setup_outer_gs,sum_outer_gs
implicit none
logical::u4_bank_active=.false.
integer::u4_bank_calls=0,u4_cross_calls=0
real(real64)::u4_bank_s=0,u4_outer_s=0,u4_outer_gs_s=0,u4_cross_s=0
 type outer_context
 integer::ne,nv,np,nq,hu,hp
 real(real64),allocatable::V(:,:),D(:,:),R(:,:,:),S(:,:,:),Pz(:,:),Q(:,:,:),g(:),w(:),r0(:)
 real(real64),allocatable::mu(:),mp(:),invu(:),invp(:)
 ! Exactly the fixed Q14 element action on the original velocity/pressure bases.
 integer,allocatable::bank_order(:),bank_start(:)
 real(real64),allocatable::bank(:,:,:),bank_d(:,:,:),bank_g(:,:,:)
end type
contains
subroutine outer_init(C,ne,nv,np,nq,V,D,R,S,Pz,Q,g,w,r0,lu,lp,mu,mp,comm,nproc)
type(outer_context),intent(out)::C
integer,intent(in)::ne,nv,np,nq,comm,nproc
integer(int64),intent(in)::lu(2*nv*nv*ne),lp(np*np*ne)
real(real64),intent(in)::V(nq,nv),D(nq,nv),R(nq,nv,2),S(nq,nv,2),Pz(nq,np),Q(nq,np,2),g(nq),w(nq),r0(ne)
real(real64),intent(in)::mu(2*nv*nv*ne),mp(np*np*ne)
C%ne=ne;C%nv=nv;C%np=np;C%nq=nq
C%V=V;C%D=D;C%R=R;C%S=S;C%Pz=Pz;C%Q=Q;C%g=g;C%w=w;C%r0=r0;C%mu=mu;C%mp=mp
allocate(C%invu(size(lu)),C%invp(size(lp)))
call setup_outer_gs(C%hu,lu,size(lu),comm,nproc,C%invu)
call setup_outer_gs(C%hp,lp,size(lp),comm,nproc,C%invp)
end subroutine
subroutine outer_apply(C,u,p,fu,fp,k,gamma,alpha,adv,mask_output)
type(outer_context),intent(in)::C
real(real64),intent(in)::u(C%nv,C%nv,2,C%ne),p(C%np,C%np,C%ne),k,gamma,alpha
real(real64),intent(out)::fu(C%nv,C%nv,2,C%ne),fp(C%np,C%np,C%ne)
integer,intent(in)::adv
logical,intent(in)::mask_output
real(real64)::t0
 t0=u4_now()
 if(u4_bank_active.and.adv==0.and.k==.02_real64.and.gamma==1._real64.and.alpha==375._real64)then
  call bank_apply(C,u,p,fu,fp)
  u4_bank_calls=u4_bank_calls+1
  u4_bank_s=u4_bank_s+u4_now()-t0
 else
  call tensor_batch(C%ne,C%nv,C%np,C%nq,C%V,C%D,C%R,C%S,C%Pz,C%Q,C%g,C%w,C%r0,k,gamma,alpha,adv,u,p,fu,fp)
 endif
 u4_outer_s=u4_outer_s+u4_now()-t0;t0=u4_now()
 call sum_outer_gs(C%hu,fu,size(fu))
 call sum_outer_gs(C%hp,fp,size(fp))
 u4_outer_gs_s=u4_outer_gs_s+u4_now()-t0
! Raw assembled rows (including port reactions) are required for S^T residual.
! Mask only the free-space action, not before extracting port reactions.
if(mask_output)then
 fu=fu*reshape(C%mu,shape(fu))
 fp=fp*reshape(C%mp,shape(fp))
endif
end subroutine
function outer_dot(C,u1,p1,u2,p2) result(ans)
type(outer_context),intent(in)::C
real(real64),intent(in)::u1(size(C%mu)),p1(size(C%mp)),u2(size(C%mu)),p2(size(C%mp))
real(real64)::ans,x(1),work(1)
x(1)=sum(C%invu*C%mu*u1*u2)+sum(C%invp*C%mp*p1*p2)
call gop(x,work,'+  ',1)
ans=x(1)
end function
! Preconditioner-only cross-block actions. The target coupled_apply is unchanged.
subroutine outer_div_only(C,u,fp)
 type(outer_context),intent(in)::C
 real(real64),intent(in)::u(:)
 real(real64),intent(out)::fp(:)
 real(real64)::ue(C%nv,C%nv,2),vz(C%nq,C%nq),vr(C%nq,C%nq),v0(C%nq,C%nq),weight(C%nq,C%nq),q(C%np,C%np)
 integer::e,j,k,nu,np
 real(real64)::t0
 nu=2*C%nv**2;np=C%np**2
 if(u4_bank_active)then
  t0=u4_now()
  call bank_cross(C,C%bank_d,u,fp)
  call sum_outer_gs(C%hp,fp,size(fp))
  fp=fp*C%mp
  u4_cross_calls=u4_cross_calls+1;u4_cross_s=u4_cross_s+u4_now()-t0
  return
 endif
 do e=1,C%ne
  k=1;if(C%r0(e)==0)k=2
  ue=reshape(u((e-1)*nu+1:e*nu),shape(ue))
  vz=matmul(matmul(C%D,ue(:,:,1)),transpose(C%R(:,:,k)))
  vr=matmul(matmul(C%V,ue(:,:,2)),transpose(C%S(:,:,k)))
  v0=matmul(matmul(C%V,ue(:,:,2)),transpose(C%R(:,:,k)))
  do j=1,C%nq
   weight(:,j)=C%w*C%w(j)*(C%r0(e)+C%g(j))
   v0(:,j)=v0(:,j)/(C%r0(e)+C%g(j))
  enddo
  q=-matmul(matmul(transpose(C%Pz),weight*(vz+vr+v0)),C%Q(:,:,k))
  fp((e-1)*np+1:e*np)=reshape(q,[np])
 enddo
 call sum_outer_gs(C%hp,fp,size(fp))
 fp=fp*C%mp
end subroutine
subroutine outer_grad_only(C,p,fu)
 type(outer_context),intent(in)::C
 real(real64),intent(in)::p(:)
 real(real64),intent(out)::fu(:)
 real(real64)::pe(C%np,C%np),ph(C%nq,C%nq),a(C%nq,C%nq),d(C%nq,C%nq),f(C%nv,C%nv,2)
 integer::e,j,k,nu,np
 real(real64)::t0
 nu=2*C%nv**2;np=C%np**2
 if(u4_bank_active)then
  t0=u4_now()
  call bank_cross(C,C%bank_g,p,fu)
  call sum_outer_gs(C%hu,fu,size(fu))
  fu=fu*C%mu
  u4_cross_calls=u4_cross_calls+1;u4_cross_s=u4_cross_s+u4_now()-t0
  return
 endif
 do e=1,C%ne
  k=1;if(C%r0(e)==0)k=2
  pe=reshape(p((e-1)*np+1:e*np),shape(pe))
  ph=matmul(matmul(C%Pz,pe),transpose(C%Q(:,:,k)))
  do j=1,C%nq
   a(:,j)=C%w*C%w(j)*(C%r0(e)+C%g(j))*(-ph(:,j))
   d(:,j)=a(:,j)/(C%r0(e)+C%g(j))
  enddo
  f(:,:,1)=matmul(matmul(transpose(C%D),a),C%R(:,:,k))
  f(:,:,2)=matmul(matmul(transpose(C%V),a),C%S(:,:,k))+matmul(matmul(transpose(C%V),d),C%R(:,:,k))
  if(C%r0(e)==0)f(:,1,2)=0
  fu((e-1)*nu+1:e*nu)=reshape(f,[nu])
 enddo
 call sum_outer_gs(C%hu,fu,size(fu))
 fu=fu*C%mu
end subroutine
! Fixed uniform-grid linear action: create each distinct local radial-row
! matrix by applying the ORIGINAL overintegrated tensor kernel to each basis
! vector. No approximation, collocated quadrature, or change to pressure space.
real(real64) function u4_now()
 integer(int64)::c,r
 call system_clock(c,r);u4_now=real(c,real64)/real(r,real64)
end function
subroutine u4_bank_init(C)
 type(outer_context),intent(inout)::C
 integer::nu,np,nt,nr,e,j,k,m,axis,slot,counts(C%ne),ids(C%ne),next(C%ne)
 real(real64)::radii(C%ne),u(C%nv,C%nv,2),p(C%np,C%np),f(C%nv,C%nv,2),q(C%np,C%np),v(2*C%nv**2+C%np**2)
 nu=2*C%nv**2;np=C%np**2;nt=nu+np
 nr=0;counts=0
 do e=1,C%ne
  slot=0
  do k=1,nr
   if(C%r0(e)==radii(k))then
    slot=k;exit
   endif
  enddo
  if(slot==0)then
   nr=nr+1;slot=nr;radii(slot)=C%r0(e)
  endif
  ids(e)=slot;counts(slot)=counts(slot)+1
 enddo
 if(int(nr,int64)*(int(nt,int64)**2+2_int64*nu*np)*8_int64>134217728_int64)error stop 'U4 element bank memory cap'
 allocate(C%bank(nt,nt,nr),C%bank_d(np,nu,nr),C%bank_g(nu,np,nr),C%bank_order(C%ne),C%bank_start(nr+1))
 C%bank_start(1)=1
 do k=1,nr
  C%bank_start(k+1)=C%bank_start(k)+counts(k)
 enddo
 next(:nr)=C%bank_start(:nr)
 do e=1,C%ne
  k=ids(e);C%bank_order(next(k))=e;next(k)=next(k)+1
 enddo
 do k=1,nr
  axis=1;if(radii(k)==0)axis=2
  do j=1,nt
   v=0;v(j)=1;u=reshape(v(:nu),shape(u));p=reshape(v(nu+1:),shape(p))
   call element(C%nv,C%np,C%nq,C%V,C%D,C%R(:,:,axis),C%S(:,:,axis),C%Pz,C%Q(:,:,axis), &
    C%g,C%w,radii(k),.02_real64,1._real64,375._real64,0,u,p,f,q)
   C%bank(:,j,k)=[reshape(f,[nu]),reshape(q,[np])]
  enddo
  C%bank_d(:,:,k)=C%bank(nu+1:,:nu,k)
  C%bank_g(:,:,k)=C%bank(:nu,nu+1:,k)
 enddo
end subroutine
subroutine bank_apply(C,u,p,fu,fp)
 type(outer_context),intent(in)::C
 real(real64),intent(in)::u(C%nv,C%nv,2,C%ne),p(C%np,C%np,C%ne)
 real(real64),intent(out)::fu(C%nv,C%nv,2,C%ne),fp(C%np,C%np,C%ne)
 integer::nu,np,nt,k,l,r,j,e,m
 real(real64)::xx(2*C%nv**2+C%np**2,C%ne),yy(2*C%nv**2+C%np**2,C%ne)
 nu=2*C%nv**2;np=C%np**2;nt=nu+np
 do k=1,size(C%bank,3)
  l=C%bank_start(k);r=C%bank_start(k+1)-1;m=r-l+1
  do j=1,m
   e=C%bank_order(l+j-1);xx(:nu,j)=reshape(u(:,:,:,e),[nu]);xx(nu+1:,j)=reshape(p(:,:,e),[np])
  enddo
  yy(:,:m)=matmul(C%bank(:,:,k),xx(:,:m))
  do j=1,m
   e=C%bank_order(l+j-1);fu(:,:,:,e)=reshape(yy(:nu,j),shape(fu(:,:,:,e)));fp(:,:,e)=reshape(yy(nu+1:,j),shape(fp(:,:,e)))
  enddo
 enddo
end subroutine
subroutine bank_cross(C,A,x,y)
 type(outer_context),intent(in)::C
 real(real64),intent(in)::A(:,:,:),x(:)
 real(real64),intent(out)::y(:)
 real(real64)::xx(size(A,2),C%ne),yy(size(A,1),C%ne)
 integer::n,m,k,l,r,j,e,nr
 n=size(A,2);m=size(A,1)
 do k=1,size(A,3)
  l=C%bank_start(k);r=C%bank_start(k+1)-1;nr=r-l+1
  do j=1,nr
   e=C%bank_order(l+j-1);xx(:,j)=x((e-1)*n+1:e*n)
  enddo
  yy(:,:nr)=matmul(A(:,:,k),xx(:,:nr))
  do j=1,nr
   e=C%bank_order(l+j-1);y((e-1)*m+1:e*m)=yy(:,j)
  enddo
 enddo
end subroutine

end module
