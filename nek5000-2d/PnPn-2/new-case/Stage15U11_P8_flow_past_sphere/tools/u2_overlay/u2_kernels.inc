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
