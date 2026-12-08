#!/usr/bin/env python3
"""Two cut elements, native node locations, exact weak Stokes integration.
Frozen mathematical Lamb target, outer element faces fixed; not native Nek or CFD.
Pressure core variants preserve original exterior and Pin S1 values.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1'; os.environ['OMP_NUM_THREADS']='1'
import numpy as np, csv,json
from pathlib import Path
from scipy.special import roots_jacobi,binom,eval_legendre
from scipy.linalg import cho_factor,cho_solve
from numpy.polynomial.legendre import leggauss,legvander
from local_gate import nodes,DEGREES,lamb,P_COEF,F_COEF
from screen004 import mode
from continuation_gate import bases
HERE=Path(__file__).resolve().parent
maps=json.loads((HERE/'maps.json').read_text());hist=json.loads((HERE/'actual_coefficients.json').read_text())
def core_pressure(z,r,co,rc,jet):
 s=np.hypot(z,r); x=np.divide(z,s,out=np.ones_like(s),where=s>0); out=np.zeros_like(s); inside=s<rc
 for n in range(1,4):
  pc,fc=co[2*n-2:2*n]; b=-.5*n*(2*n-1)/(n+1)*pc-n*(2*n-1)*(2*n+1)/(n+1)*fc
  f=np.empty_like(s); f[~inside]=pc*s[~inside]**n+b*s[~inside]**(-n-1)
  t=(s[inside]/rc)**2-1; pol=sum(binom(-n-.5,j)*t**j for j in range(jet+1))
  f[inside]=s[inside]**n*(pc+b*rc**(-2*n-1)*pol)
  out+=.0004*f*np.sqrt((2*n+1)/(4*np.pi))*eval_legendre(n,x)
 return out

def shell(mask,side):
 cross=np.zeros_like(mask);d=mask[1:,:]!=mask[:-1,:];cross[1:,:]|=d;cross[:-1,:]|=d;d=mask[:,1:]!=mask[:,:-1];cross[:,1:]|=d;cross[:,:-1]|=d
 return cross & (mask if side=='in' else ~mask)
def tensor(a,b): return (a[:,:,None]*b[:,None,:]).reshape(len(a),-1)
def setup(P,native=False):
 x=nodes(P,False);y=nodes(P,True);ix=np.linalg.inv(legvander(x,P));iy=np.linalg.inv(legvander(y,P));xp,wp=leggauss(P-1);yp,wyp=roots_jacobi(P-1,0,1)
 q,w=leggauss(P+3);Q,R=np.meshgrid(q,q);W=(w[:,None]*w[None,:]*(R+1)/8).ravel();R=(R.ravel()+1)/2;Q=Q.ravel()
 bx,dx=bases(Q,P,ix);by,dy=bases(2*R-1,P,iy);V=tensor(by,bx);X=2*tensor(by,dx);Y=2*tensor(dy,bx)
 K=X.T@(W[:,None]*X)+Y.T@(W[:,None]*Y);Kr=K+V.T@((W/R**2)[:,None]*V);M=V.T@(W[:,None]*V)
 # exact weak pressure gradient; pressure polynomial degree P-2.
 pp=legvander(Q,P-2)@np.linalg.inv(legvander(xp,P-2));pr=legvander(2*R-1,P-2)@np.linalg.inv(legvander(yp,P-2));B=tensor(pr,pp)
 Gz=X.T@(W[:,None]*B);Gr=(Y+V/R[:,None]).T@(W[:,None]*B)
 if native:
  # Collocated M1 quadrature and native M2 weak-divergence quadrature.
  # The hoop term at r=0 is evaluated using the regular u_r/r limit.
  # This is still a local surrogate, not the actual Nek AXHELM code.
  wz=(w@(legvander(q,P)@ix))/2
  wr=((w*(q+1))@(legvander(q,P)@iy))/4
  Q1,R1=np.meshgrid(x,y); rr1=(R1.ravel()+1)/2
  V1=np.eye((P+1)**2); bx1,dx1=bases(Q1.ravel(),P,ix);by1,dy1=bases(R1.ravel(),P,iy)
  X1=2*tensor(by1,dx1);Y1=2*tensor(dy1,bx1);W1=(wr[:,None]*wz[None,:]).ravel()
  assert min(W1)>0
  K=X1.T@(W1[:,None]*X1)+Y1.T@(W1[:,None]*Y1)
  hoop=np.zeros_like(V1);nz=rr1>1e-14;hoop[nz]=V1[nz]/rr1[nz,None];hoop[~nz]=Y1[~nz]
  Kr=K+hoop.T@(W1[:,None]*hoop);M=np.diag(W1)
  Q2,R2=np.meshgrid(xp,yp);rr2=(R2.ravel()+1)/2;W2=(wyp[:,None]*wp[None,:]/8).ravel()
  bx2,dx2=bases(Q2.ravel(),P,ix);by2,dy2=bases(R2.ravel(),P,iy);V2=tensor(by2,bx2);X2=2*tensor(by2,dx2);Y2=2*tensor(dy2,bx2)
  Gz=X2.T*W2;Gr=(Y2+V2/rr2[:,None]).T*W2

 # global continuous velocity IDs, two adjacent cut elements; pressure discontinuous.
 N=(2*P+1)*(P+1);ids=np.arange(N).reshape(P+1,2*P+1);I=[ids[:,:P+1].ravel(),ids[:,P:].ravel()];zz,rr=np.meshgrid(np.r_[(x-1)/2,(x[1:]+1)/2],(y+1)/2);z=zz.ravel();r=rr.ravel();s=np.hypot(z,r);inside=s<1-1e-13
 # actual strict less-than mask near exact sphere: use stable ideal geometry, counts compared to executed log.
 cage=np.zeros(N,bool);pzs=[];prs=[];pcages=[]
 H=np.zeros((N,N));Hr=np.zeros_like(H);mass=np.zeros_like(H);G=np.zeros((N,2*(P-1)**2));GR=np.zeros_like(G)
 for e,j in enumerate(I):
  a=shell(inside[j].reshape(P+1,P+1),'out').ravel();cage[j[a]]=True
  Z,R=np.meshgrid((xp+1)/2+e-1,(yp+1)/2);pzs.extend(Z.ravel());prs.extend(R.ravel());pcages.extend(shell(np.hypot(Z,R)<1,'in').ravel())
  H[np.ix_(j,j)]+=K;Hr[np.ix_(j,j)]+=Kr;mass[np.ix_(j,j)]+=M
  G[j,e*(P-1)**2:(e+1)*(P-1)**2]+=Gz;GR[j,e*(P-1)**2:(e+1)*(P-1)**2]+=Gr
 pz=np.array(pzs);pr=np.array(prs);pcage=np.array(pcages);pins=np.hypot(pz,pr)<1;deep=pins&~pcage
 rc=min(np.hypot(pz[pcage],pr[pcage])) if pcage.any() else 1.
 outer=(abs(z)>=1-1e-13)|(r>=1-1e-13);free=~(inside|cage|outer);freer=free&(r>1e-13)
 mu,wm=leggauss(768);rw=np.sqrt(1-mu*mu);T=np.zeros((len(mu),N))
 for e,j in enumerate(I):
  k=(mu<0) if e==0 else (mu>=0); bx=legvander(2*(mu[k]-e+1)-1,P)@ix;by=legvander(2*rw[k]-1,P)@iy;T[np.ix_(np.flatnonzero(k),j)]=tensor(by,bx)
 def wall(u):
  a=T@u;un=a[:,0]*mu+a[:,1]*rw;ut=-a[:,0]*rw+a[:,1]*mu
  return np.sqrt(wm@(un*un)/2),np.sqrt(wm@(ut*ut)/2)
 # constant pressure weak gradient vanishes at free nodes away from physical boundary; radial axis excluded.
 assert np.max(abs(G[free]@np.ones(len(pz))),initial=0)<1e-11
 assert np.max(abs(GR[freer]@np.ones(len(pz))),initial=0)<1e-11
 return locals()

def main():
 import argparse
 ap=argparse.ArgumentParser();ap.add_argument("--native",action="store_true");args=ap.parse_args()
 rows=[]
 for P in DEGREES:
  d=setup(P,args.native);z,r,s,pz,pr,deep,rc,free,freer=[d[k] for k in ('z','r','s','pz','pr','deep','rc','free','freer')];H,Hr,G,GR,M,wall=[d[k] for k in ('H','Hr','G','GR','mass','wall')];outer=s>=1-1e-13
  for label in ('P08_new_step1000','U20_P8_t08'):
   co=np.array(hist[label]);P_COEF[:]=co[::2];F_COEF[:]=co[1::2];p=core_pressure(pz,pr,co,rc,0);p0=p.copy();p0[deep]=0 # idealized stale deep pressure (not actual pressure dump)
   u=np.zeros((len(z),2));u[outer]=lamb(z[outer],r[outer])[:,:2];u[~outer]=sum(co[k]*mode(z[~outer],r[~outer],k//2+1,a) for k,a in enumerate(maps['stage002']));rep=wall(u)
   for masscoef in (0., 1.5/(2e-5/0.005)):
    A=.02*H+masscoef*M;Ar=.02*Hr+masscoef*M
    f1=cho_factor(A[np.ix_(free,free)]) if free.any() else None;f2=cho_factor(Ar[np.ix_(freer,freer)]) if freer.any() else None
    for jet in (-1,0,1,2,3):
     pp=p0 if jet==-1 else core_pressure(pz,pr,co,rc,jet);assert np.max(abs(pp[~deep]-p0[~deep]),initial=0)<1e-12
     rz=G@pp-.02*H@u[:,0];rr=GR@pp-.02*Hr@u[:,1];du=np.zeros_like(u);delta=np.zeros_like(u)
     if f1:du[free,0]=cho_solve(f1,rz[free]);delta[free,0]=cho_solve(f1,(G@(pp-p0))[free])
     if f2:du[freer,1]=cho_solve(f2,rr[freer]);delta[freer,1]=cho_solve(f2,(GR@(pp-p0))[freer])
     w=wall(u+du);dw=wall(delta);dr=wall(du);rows.append(dict(P=P,history=label,jet=jet,masscoef=masscoef,rc=rc,deep=int(deep.sum()),cage=int(d['pcage'].sum()),free=int(free.sum()),rep_un=rep[0],rep_ut=rep[1],response_un=dr[0],response_ut=dr[1],pressure_delta_un=dw[0],pressure_delta_ut=dw[1],wall_un=w[0],wall_ut=w[1],free_residual=float(np.linalg.norm(np.r_[rz[free],rr[freer]])),p_max=float(max(abs(pp))),p_core_max=float(np.max(abs(pp[deep]),initial=0))))
  print(P,'done',flush=True)
 with open(HERE/('local006_native.csv' if args.native else 'local006.csv'),'w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
 print('rows',len(rows))
if __name__=='__main__':main()
