module stage14_tensor
use iso_c_binding
implicit none
contains
! native velocity coordinates, independent P6 pressure. Q14 exact/overintegrated
! weak form, NOT Nek5000 axhelm's collocated quadrature. z-index fastest.
subroutine element(nv,np,nq,V,D,R,S,Pz,Q,g,w,r0,k,gamma,alpha,adv,u,p,fu,fp)
integer,intent(in)::nv,np,nq,adv
real(c_double),intent(in)::V(nq,nv),D(nq,nv),R(nq,nv),S(nq,nv),Pz(nq,np),Q(nq,np),g(nq),w(nq)
real(c_double),intent(in)::r0,k,gamma,alpha,u(nv,nv,2),p(np,np)
real(c_double),intent(out)::fu(nv,nv,2),fp(np,np)
real(c_double)::v0(nq,nq,2),vz(nq,nq,2),vr(nq,nq,2),ph(nq,nq)
real(c_double)::div(nq,nq),hoop(nq,nq),sh(nq,nq),weight(nq,nq),a(nq,nq),b(nq,nq),c(nq,nq),d1(nq,nq),h1(nq,nq),h2(nq,nq)
integer::j,l
do l=1,2
  v0(:,:,l)=matmul(matmul(V,u(:,:,l)),transpose(R))
  vz(:,:,l)=matmul(matmul(D,u(:,:,l)),transpose(R))
  vr(:,:,l)=matmul(matmul(V,u(:,:,l)),transpose(S))
enddo
ph=matmul(matmul(Pz,p),transpose(Q))
do j=1,nq
  weight(:,j)=w*w(j)*(r0+g(j))
  hoop(:,j)=v0(:,j,2)/(r0+g(j))
enddo
div=vz(:,:,1)+vr(:,:,2)+hoop
sh=vr(:,:,1)+vz(:,:,2)
a=weight*(2*k*vz(:,:,1)+gamma*div-ph)
b=weight*k*sh
c=weight*(2*k*vr(:,:,2)+gamma*div-ph)
d1=weight*(2*k*hoop+gamma*div-ph)
do j=1,nq
 d1(:,j)=d1(:,j)/(r0+g(j))
enddo
h1=alpha*v0(:,:,1);h2=alpha*v0(:,:,2)
if(adv/=0)then
 h1=h1+v0(:,:,1)*vz(:,:,1)+v0(:,:,2)*vr(:,:,1)
 h2=h2+v0(:,:,1)*vz(:,:,2)+v0(:,:,2)*vr(:,:,2)
endif
fu(:,:,1)=matmul(matmul(transpose(D),a),R)+matmul(matmul(transpose(V),b),S) &
        +matmul(matmul(transpose(V),weight*h1),R)
fu(:,:,2)=matmul(matmul(transpose(D),b),R)+matmul(matmul(transpose(V),c),S) &
        +matmul(matmul(transpose(V),d1+weight*h2),R)
fp=-matmul(matmul(transpose(Pz),weight*div),Q)
if(r0==0)fu(:,1,2)=0
end subroutine

! The caller can give a rank-local contiguous list of elements. No dense or sparse
! global matrix is required. Output is unassembled element residual.
subroutine tensor_batch(ne,nv,np,nq,V,D,R,S,Pz,Q,g,w,r0,k,gamma,alpha,adv,u,p,fu,fp) bind(C)
integer(c_int),value::ne,nv,np,nq,adv
real(c_double),value::k,gamma,alpha
real(c_double),intent(in)::V(nq,nv),D(nq,nv),R(nq,nv,2),S(nq,nv,2),Pz(nq,np),Q(nq,np,2),g(nq),w(nq),r0(ne)
real(c_double),intent(in)::u(nv,nv,2,ne),p(np,np,ne)
real(c_double),intent(out)::fu(nv,nv,2,ne),fp(np,np,ne)
integer::e,j
do e=1,ne
 j=1;if(r0(e)==0)j=2
 call element(nv,np,nq,V,D,R(:,:,j),S(:,:,j),Pz,Q(:,:,j),g,w,r0(e),k,gamma,alpha,adv,u(:,:,:,e),p(:,:,e),fu(:,:,:,e),fp(:,:,e))
enddo
end subroutine
end module
