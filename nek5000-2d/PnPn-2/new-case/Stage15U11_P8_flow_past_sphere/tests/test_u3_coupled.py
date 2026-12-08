#!/usr/bin/env python3
from pathlib import Path
import subprocess,tempfile,hashlib,sys
case=Path(__file__).resolve().parent.parent
here=case/"tools/u2_overlay/tests";root=here.parent
sys.path[:0]=[str(case/"tools"),str(root)]
from u3_patch import coupled_patch
expected={'tensor':'e3fa1578faa4281140986f03ace734980a52bec04aaf0f18da2d1769710d0a4a','outer':'cd440d29e5a776bc8bbe35f957f7a6dc2737cb7a643206bd24aac992f9074a8b','coupled':'127d7cd1c168898f320db4175d9ea1bb62008b0c9b1567709ab5e916c389cdf3'}
for k,v in expected.items():assert hashlib.sha256((here/f'original_{k}.f90').read_bytes()).hexdigest()==v
stub='''module stage14_dist_assembly
use iso_fortran_env,only:real64,int64
implicit none
integer,allocatable::labels_u(:),labels_p(:)
contains
subroutine setup_outer_gs(handle,labels,n,comm,nproc,inv_mult)
integer,intent(out)::handle
integer,intent(in)::n,comm,nproc
integer(int64),intent(in)::labels(n)
real(real64),intent(out)::inv_mult(n)
integer i
handle=1
if(allocated(labels_u))then
 handle=2;labels_p=int(labels)
else
 labels_u=int(labels)
endif
 do i=1,n
 inv_mult(i)=1._real64/count(labels==labels(i))
 enddo
end subroutine
subroutine sum_outer_gs(handle,x,n)
integer,intent(in)::handle,n
real(real64),intent(inout)::x(n)
real(real64)::y(n)
integer i
if(handle==1)then
 do i=1,n
 y(i)=sum(x,mask=labels_u==labels_u(i))
 enddo
else
 do i=1,n
 y(i)=sum(x,mask=labels_p==labels_p(i))
 enddo
endif
x=y
end subroutine
end module
subroutine gop(x,w,op,n)
use iso_fortran_env,only:real64
integer n
real(real64)::x(n),w(n)
character(*)::op
end subroutine
'''
program='''program test
use iso_fortran_env,only:real64,int64
use stage14_tensor_gs
use stage14_coupled_gs
implicit none
integer,parameter::nv=9,np=7,nq=14,ne=3,nu=2*nv*nv,nn=np*np,nx=4,ni=5
integer(int64)::lu(nu*ne),lp(nn*ne)
real(real64)::V(nq,nv),D(nq,nv),R(nq,nv,2),S(nq,nv,2),Pz(nq,np),Q(nq,np,2),g(nq),w(nq),r0(ne),mu(nu*ne),mp(nn*ne)
real(real64)::u(nu*ne),p(nn*ne),f(nu*ne),fp(nn*ne),f2(nu*ne),fp2(nn*ne),x(nx),y(nx),y2(nx),z(nu*ne),zp(nn*ne),err(4),worst(4)
type(coupled_context)::C
integer i,j
logical ok
call random_number(V);call random_number(D);call random_number(R);call random_number(S);call random_number(Pz);call random_number(Q)
V=V-.5;D=D-.5;R=R-.5;S=S-.5;Pz=Pz-.5;Q=Q-.5
w=1._real64/nq;g=[(real(i,real64)/(nq+1),i=1,nq)];r0=[0._real64,1._real64,2._real64]
lu=[(int(i,int64),i=1,nu*ne)];lp=[(int(i,int64),i=1,nn*ne)]
! Shared velocity and pressure labels, including both shared port and shared free labels.
lu(nu+1)=lu(2);lu(nu+2)=lu(3);lp(nn+1)=lp(2);lp(nn+2)=lp(3)
mu=1;mp=1;mu(2)=0;mu(nu+1)=0;mp(2)=0;mp(nn+1)=0
mu(10)=0;mp(10)=0
call outer_init(C%out,ne,nv,np,nq,V,D,R,S,Pz,Q,g,w,r0,lu,lp,mu,mp,0,1)
C%nx=nx;C%ni=ni;C%rank=0
allocate(C%J(nx,nx),C%T(ni,nx),C%S(ni,nx),C%pu(nu*ne),C%pp(nn*ne))
call random_number(C%J);call random_number(C%T);call random_number(C%S)
C%pu=0;C%pp=0;C%pu(2)=1;C%pu(nu+1)=1;C%pp(2)=2;C%pp(nn+1)=2
C%pu(10)=3;C%pp(10)=4
call setup_port_elements(C)
call audit_port_labels(C,ok)
if(.not.ok.or.size(C%port_elements)/=2)error stop 'port label contract'
z=0;zp=0;x=0;worst=0
 do j=1,30
 call random_number(u);call random_number(p);u=(u-.5)*mu;p=(p-.5)*mp
 u(nu+2)=u(3);p(nn+2)=p(3)
 call outer_apply(C%out,u,zp,f,fp,.02_real64,1._real64,375._real64,0,.true.)
 call outer_div_only(C%out,u,fp2)
 err(1)=maxval(abs(fp-fp2))/max(1._real64,maxval(abs(fp)))
 call outer_apply(C%out,z,p,f,fp,.02_real64,1._real64,375._real64,0,.true.)
 call outer_grad_only(C%out,p,f2)
 err(2)=maxval(abs(f-f2))/max(1._real64,maxval(abs(f)))
 x=0
 call coupled_apply(C,x,u,p,y,f,fp,375._real64)
 call exterior_to_patch(C,u,p,y2)
 err(3)=maxval(abs(y-y2))/max(1._real64,maxval(abs(y)))
 call random_number(x)
 u3_split_j=.false.;call coupled_apply(C,x,u,p,y,f,fp,375._real64)
 u3_split_j=.true.;u3_jlo=1;u3_jhi=nx
 call coupled_apply(C,x,u,p,y2,f2,fp2,375._real64)
 err(4)=max(maxval(abs(y-y2))/max(1._real64,maxval(abs(y))), &
 maxval(abs(f-f2))/max(1._real64,maxval(abs(f))),maxval(abs(fp-fp2))/max(1._real64,maxval(abs(fp))))
 u3_split_j=.false.
 worst=max(worst,err)
 if(maxval(err)>5e-12_real64)error stop 'new action mismatch'
 enddo
C%pu(nu+1)=0
call audit_port_labels(C,ok)
if(ok)error stop 'inconsistent port labels accepted'
print *, 'U3_COUPLED_AND_U2_KERNELS_30_CASES_PASS max scaled differences',worst
print *, 'U2_INCONSISTENT_PORT_LABEL_REJECT_PASS'
end program
'''
with tempfile.TemporaryDirectory() as d:
 d=Path(d)
 for k,inc in [('tensor',None),('outer','u2_kernels.inc'),('coupled','u2_port.inc')]:
  s=(here/f'original_{k}.f90').read_text()
  if inc:s=s.replace('end module\n',(root/inc).read_text()+'end module\n')
  if k=='coupled':s=coupled_patch(s)
  (d/f'{k}.f90').write_text(s)
 (d/'stub.f90').write_text(stub);(d/'test.f90').write_text(program)
 subprocess.run(['gfortran','-O2','-fcheck=all','-ffpe-trap=invalid,zero,overflow','-ffree-line-length-none','stub.f90','tensor.f90','outer.f90','coupled.f90','test.f90','-o','test'],cwd=d,check=True)
 subprocess.run([str(d/'test')],cwd=d,check=True)
