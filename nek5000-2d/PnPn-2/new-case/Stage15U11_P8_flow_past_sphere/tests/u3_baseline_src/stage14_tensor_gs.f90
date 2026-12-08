! Stage14I: native-interface module for an enriched mixed SEM exterior.
! Calls the actual 9R GSLIB/gop signatures. Not hooked into PLAN4.
! The caller must supply rank-local element data, separate P8/P6 labels,
! replicated conforming trial vectors and the correct homogeneous masks.
module stage14_tensor_gs
use iso_fortran_env, only: real64,int64
use stage14_tensor, only: tensor_batch
use stage14_dist_assembly, only: setup_outer_gs,sum_outer_gs
implicit none
type outer_context
 integer::ne,nv,np,nq,hu,hp
 real(real64),allocatable::V(:,:),D(:,:),R(:,:,:),S(:,:,:),Pz(:,:),Q(:,:,:),g(:),w(:),r0(:)
 real(real64),allocatable::mu(:),mp(:),invu(:),invp(:)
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
call tensor_batch(C%ne,C%nv,C%np,C%nq,C%V,C%D,C%R,C%S,C%Pz,C%Q,C%g,C%w,C%r0,k,gamma,alpha,adv,u,p,fu,fp)
call sum_outer_gs(C%hu,fu,size(fu))
call sum_outer_gs(C%hp,fp,size(fp))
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
 nu=2*C%nv**2;np=C%np**2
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
 nu=2*C%nv**2;np=C%np**2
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
end module
