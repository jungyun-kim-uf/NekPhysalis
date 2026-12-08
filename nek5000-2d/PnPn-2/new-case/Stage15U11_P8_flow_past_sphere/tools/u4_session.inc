subroutine initialize_u4()
 use stage14p_coarse,only:coarse_solve
 real(real64)::a(nt),b(nt),d(nt),v(nuL),v2(nuL),p0(npL),p1(npL),p2(npL),x0(nx),x1(nx),e(7),t(2),t0
 real(real64)::c0(bk%ng),c1(bk%ng),rhs(bk%n,bk%ne),z0(bk%n,bk%ne),z1(bk%n,bk%ne),multcheck(bk%n,bk%ne)
 integer::probe,l,stat
 call get_environment_variable('PHYSALIS_U4_MODE',u4mode,status=stat)
 if(stat/=0)u4mode='reference'
 if(trim(u3mode)/='cached')error stop 'U4 requires verified U3 cached baseline'
 select case(trim(u4mode))
 case('reference')
 case('bank')
  u4_bank=.true.
 case('coarse')
  u4_cache=.true.
 case('combined','block')
  u4_bank=.true.;u4_cache=.true.
 case default
  error stop 'unknown U4 mode'
 end select
 u4_upper=trim(u4mode)=='block'
 ! GS fusion is an exact algebraic change, only for bank/combined/block.
 if(rank==0)write(*,'(a,1x,a,3(1x,l1),1x,i0)') 'U4_MODE',trim(u4mode),u4_bank,u4_cache,u4_upper,bk%ng
 t=0
 if(u4_bank)then
  t0=perf_now();call u4_bank_init(C%out);t(1)=perf_now()-t0
 endif
 if(u4_cache)then
  t0=perf_now();call choose_u4_coarse();t(2)=perf_now()-t0
 endif
 call comm_max(t)
 if(rank==0)print *, 'U4_SETUP_SECONDS',t
 ! Confirm multiplicity is exactly the inverse of GS replica count.
 ! No assumptions about a mask being constant across replicas are needed.
 multcheck=1;call sum_outer_gs(bk%handle,multcheck,size(multcheck))
 do probe=1,3
  a=known/cs
  if(probe>1)then
   a(:nx)=[(sin(real(l*probe,real64)),l=1,nx)]
   a(nx+1:nx+nuL)=sin(real(reshape(lu(:,lo:hi),[nuL]),real64)*probe)*C%out%mu
   a(nx+nuL+1:)=cos(real(reshape(lp(:,lo:hi),[npL]),real64)*probe)*C%out%mp
  endif
  u4_bank_active=.false.;call scaled_action(a,b)
  call outer_div_only(C%out,a(nx+1:nx+nuL),p1)
  call outer_grad_only(C%out,a(nx+nuL+1:),v)
  u4_bank_active=u4_bank;call scaled_action(a,d)
  call outer_div_only(C%out,a(nx+1:nx+nuL),p2)
  call outer_grad_only(C%out,a(nx+nuL+1:),v2)
  e(1)=maxval(abs(b-d))/max(1._real64,maxval(abs(b)))
  e(2)=norm2(b(:nx)-d(:nx))/max(1._real64,norm2(b(:nx)))
  e(3)=max(maxval(abs(p1-p2))/max(1._real64,maxval(abs(p1))),maxval(abs(v-v2))/max(1._real64,maxval(abs(v))))
  c0=[(sin(real(l*probe,real64)),l=1,bk%ng)];c1=c0
  call coarse_solve(bk%cf,c0)
  if(u4_cache)then
   call u4_coarse_apply(bk%cf,c1)
  else
   call coarse_solve(bk%cf,c1)
  endif
  e(4)=norm2(c0-c1)/max(norm2(c0),tiny(1._real64))
  rhs=reshape(a(nx+nuL+1:),shape(rhs))*bk%mask
  u4_use_cache=.false.;u4_fuse=.false.;call pre(bk,rhs,z0)
  u4_use_cache=u4_cache;u4_fuse=u4_bank;call pre(bk,rhs,z1)
  e(5)=norm2(z0-z1)/max(norm2(z0),tiny(1._real64))
  e(6)=maxval(abs(bk%mult*multcheck-1._real64))
  ! Independently audit the exact patch-to-exterior map used by the upper correction.
  u4_bank_active=.false.;v=0;p0=0
  call coupled_apply(C,a(:nx)*cs(:nx),v,p0,x0,v2,p1,375._real64)
  call patch_to_outer(C,a(:nx)*cs(:nx),v,p2)
  e(7)=max(maxval(abs(v-v2))/max(1._real64,maxval(abs(v2))), &
   maxval(abs(p2-p1))/max(1._real64,maxval(abs(p1))))
  call comm_max(e)
  if(rank==0)print *, 'U4_STARTUP_AUDIT',probe,e
  if(any(.not.ieee_is_finite(e)).or.maxval(e(:3))>5.e-12_real64.or.maxval(e(4:5))>1.e-9_real64.or.e(6)>1.e-13_real64.or.e(7)>5.e-12_real64) &
   error stop 'U4 startup equivalence failure'
 enddo
 u4_bank_active=u4_bank;u4_fuse=u4_bank;u4_use_cache=u4_cache
end subroutine

! Compare original sparse LU, one-owner sparse LU, distributed inverse on
! the actual pressure-coarse factor. Select only equivalent, measured actions.
! Large factors skip dense cache before allocation on every rank.
subroutine choose_u4_coarse()
 use stage14p_coarse,only:coarse_solve
 real(real64)::x(bk%ng),y(bk%ng),z(bk%ng),times(3),errors(3),ts
 integer::j,k,l,best,n
 logical::can_cache
 n=bk%ng;bk%cf%cache_rank=rank
 can_cache=int(n,int64)*int((n+nproc-1)/nproc,int64)*8_int64<=134217728_int64
 if(can_cache)call u4_coarse_init(bk%cf,rank,nproc)
 times=0;errors=0
 do j=1,3
  if(j==3.and..not.can_cache)then
   times(j)=1.e30_real64;errors(j)=1;cycle
  endif
  bk%cf%cache_mode=j-1
  do k=1,8
   x=[(sin(real(l,real64)*real(k,real64)*.123_real64),l=1,n)]
   y=x;call coarse_solve(bk%cf,y)
   z=x
   ts=perf_now();call u4_coarse_apply(bk%cf,z);ts=perf_now()-ts
   if(k>2)times(j)=times(j)+ts/6
   errors(j)=max(errors(j),norm2(y-z)/max(norm2(y),tiny(1._real64)))
   if(.not.all(ieee_is_finite(z)))errors(j)=1
  enddo
 enddo
 call comm_max(times);call comm_max(errors)
 best=1
 do j=2,3
  if(ieee_is_finite(times(j)).and.ieee_is_finite(errors(j)).and.errors(j)<=1.e-9_real64.and.times(j)<.95_real64*times(best))best=j
 enddo
 bk%cf%cache_mode=best-1
 if(best/=3.and.allocated(bk%cf%cache))deallocate(bk%cf%cache)
 if(rank==0)print *, 'U4_COARSE_POLICY',best-1,times,errors
end subroutine
