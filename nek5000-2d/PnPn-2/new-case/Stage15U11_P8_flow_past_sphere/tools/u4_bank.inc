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
