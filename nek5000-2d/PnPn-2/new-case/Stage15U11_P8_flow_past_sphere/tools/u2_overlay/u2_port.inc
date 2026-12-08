! If every copy of a global label has the same port ID (including zero),
! sum_i inv_mult_i * assembled(row_i) = sum_i raw(row_i).
! Check this contract collectively before using the sparse reaction action.
subroutine audit_port_labels(C,ok)
 type(coupled_context),intent(in)::C
 logical,intent(out)::ok
 real(real64)::u(size(C%pu)),p(size(C%pp)),bad(1),work(1)
 u=real(max(C%pu,0),real64);p=real(max(C%pp,0),real64)
 call sum_outer_gs(C%out%hu,u,size(u));call sum_outer_gs(C%out%hp,p,size(p))
 bad=0
 if(maxval(abs(u*C%out%invu-real(max(C%pu,0),real64)))>1.e-10_real64)bad=1
 if(maxval(abs(p*C%out%invp-real(max(C%pp,0),real64)))>1.e-10_real64)bad=1
 if(any(C%pu>C%ni).or.any(C%pp>C%ni))bad=1
 call gop(bad,work,'+  ',1);ok=bad(1)==0
end subroutine
subroutine exterior_to_patch(C,u,p,y)
 type(coupled_context),intent(in)::C
 real(real64),intent(in)::u(:),p(:)
 real(real64),intent(out)::y(C%nx)
 real(real64)::ue(C%out%nv,C%out%nv,2),pe(C%out%np,C%out%np),f(C%out%nv,C%out%nv,2),q(C%out%np,C%out%np)
 real(real64)::r(C%ni),work(C%ni),uv(2*C%out%nv**2),pv(C%out%np**2),fu(2*C%out%nv**2),fp(C%out%np**2)
 integer::e,l,k,j,nu,np,axis,iu,ip
 nu=size(uv);np=size(pv);r=0
 do l=1,size(C%port_elements)
  e=C%port_elements(l);iu=(e-1)*nu;ip=(e-1)*np
  uv=u(iu+1:iu+nu)*C%out%mu(iu+1:iu+nu);pv=p(ip+1:ip+np)*C%out%mp(ip+1:ip+np)
  where(C%pu(iu+1:iu+nu)>0)uv=0
  where(C%pp(ip+1:ip+np)>0)pv=0
  ue=reshape(uv,shape(ue));pe=reshape(pv,shape(pe))
  axis=1;if(C%out%r0(e)==0)axis=2
  call element(C%out%nv,C%out%np,C%out%nq,C%out%V,C%out%D,C%out%R(:,:,axis),C%out%S(:,:,axis), &
   C%out%Pz,C%out%Q(:,:,axis),C%out%g,C%out%w,C%out%r0(e),.02_real64,1._real64,375._real64,0,ue,pe,f,q)
  fu=reshape(f,[nu]);fp=reshape(q,[np])
  do k=1,nu
   j=C%pu(iu+k);if(j>0)r(j)=r(j)+fu(k)
  enddo
  do k=1,np
   j=C%pp(ip+k);if(j>0)r(j)=r(j)+fp(k)
  enddo
 enddo
 call gop(r,work,'+  ',C%ni)
 y=matmul(transpose(C%S),r)
end subroutine
