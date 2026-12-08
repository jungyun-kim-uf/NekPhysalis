program test_u8
use iso_fortran_env,only:real64,int64
use stage14_coupled_gs
use stage14_tensor_gs,only:outer_init
implicit none
type(coupled_context)::C
integer,parameter::nv=3,np=2,nq=4,ne=3,nx=17,ni=11,nu=2*nv*nv*ne,nn=np*np*ne
real(real64)::V(nq,nv),D(nq,nv),R(nq,nv,2),S(nq,nv,2),Pz(nq,np),Q(nq,np,2),g(nq),w(nq),r0(ne),mu(nu),mp(nn)
real(real64)::x(nx),u(nu),p(nn),y0(nx),y1(nx),f0(nu),f1(nu),q0(nn),q1(nn),v0(nx),v1(nx),t0(ni),t1(ni),err
integer(int64)::lu(nu),lp(nn)
integer::i,j,k,m
! Nontrivial independent trial and test matrices, subset of local port IDs, axis and off-axis.
C%nx=nx;C%ni=ni;C%rank=0
allocate(C%T(ni,nx),C%S(ni,nx),C%J(nx,nx),C%pu(nu),C%pp(nn))
C%pu=0;C%pp=0;C%pu(2)=2;C%pu(3)=7;C%pp(4)=2;C%pp(5)=11
mu=1;mp=1;where(C%pu>0)mu=0;where(C%pp>0)mp=0
lu=[(int(i,int64),i=1,nu)];lp=[(int(i,int64),i=1,nn)]
V=reshape([(sin(real(i,real64))*.4_real64,i=1,size(V))],shape(V));D=V*.3_real64
R(:,:,1)=V;R(:,:,2)=V*.9_real64;S=R*.25_real64;Pz=V(:,:np);Q(:,:,1)=Pz;Q(:,:,2)=Pz*.7_real64
g=[.1_real64,.3_real64,.6_real64,.9_real64];w=.25_real64;r0=[0._real64,1._real64,2._real64]
call outer_init(C%out,ne,nv,np,nq,V,D,R,S,Pz,Q,g,w,r0,lu,lp,mu,mp,0,1)
call setup_port_elements(C)
C%T=reshape([(sin(real(i,real64)),i=1,ni*nx)],shape(C%T));C%S=reshape([(cos(real(i,real64)*.71_real64),i=1,ni*nx)],shape(C%S))
C%J=reshape([(sin(real(i,real64)*.23_real64),i=1,nx*nx)],shape(C%J));u3_jlo=1;u3_jhi=nx;u3_split_j=.true.
call u8_init(C);if(any(C%u8_ids/=[2,7,11]))error stop 'wrong compact ids'
err=0
 do k=1,20
 x=[(sin(real(i*k,real64)),i=1,nx)];u=[(cos(real(i*k,real64)),i=1,nu)];p=[(sin(real(i*k,real64)*.31_real64),i=1,nn)]
 u8_trace_active=.false.;u8_reaction_active=.false.
 call coupled_apply(C,x,u,p,y0,f0,q0,375._real64);call exterior_to_patch(C,u,p,v0);call u8_trace(C,x,t0)
 do m=1,3
 u8_trace_active=btest(m,0);u8_reaction_active=btest(m,1)
 call coupled_apply(C,x,u,p,y1,f1,q1,375._real64);call exterior_to_patch(C,u,p,v1);call u8_trace(C,x,t1)
 err=max(err,norm2(y0-y1)/max(1._real64,norm2(y0)),norm2(f0-f1)/max(1._real64,norm2(f0)),norm2(q0-q1)/max(1._real64,norm2(q0)),norm2(v0-v1)/max(1._real64,norm2(v0)),norm2(t0(C%u8_ids)-t1(C%u8_ids))/max(1._real64,norm2(t0(C%u8_ids))))
 enddo
 enddo
if(err>5e-12_real64)error stop 'compact port mismatch'
print *, 'COMPACT_PORT_ACTION_PASS',err
! Empty port rank: must contribute zero reaction and never evaluate trace rows.
deallocate(C%u8_ids,C%u8_T,C%u8_ST);C%pu=0;C%pp=0;call u8_init(C);u8_trace_active=.true.;u8_reaction_active=.true.
call u8_trace(C,x,t1);call u8_local_reaction(C,t1,y1)
if(size(C%u8_ids)/=0.or.any(t1/=0).or.any(y1/=0))error stop 'empty port map'
print *, 'EMPTY_PORT_RANK_PASS'
end program
