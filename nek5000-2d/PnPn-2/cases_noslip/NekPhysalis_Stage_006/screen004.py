#!/usr/bin/env python3
"""Unit-mode solenoidal radial extension: fit exterior shell, no wall samples.
Actual histories are held out of fitting. No CFD response or wall constraint.
"""
import os
os.environ['OPENBLAS_NUM_THREADS']='1';os.environ['OMP_NUM_THREADS']='1'
import numpy as np, json,csv
from pathlib import Path
from scipy.special import binom, eval_legendre
from scipy.linalg import lstsq
from numpy.polynomial import Polynomial,Legendre
from numpy.polynomial.legendre import leggauss
import local_gate as lg, continuation_gate as cg

def base_basis(n,fam,m,k):
 pc,fc=(1.,0.) if fam==0 else (0.,1.)
 a=np.array([sum(v*binom((j-n-1)/2,i) for j,v in cg.terms(n,pc,fc)) for i in range(m+1)]+[0.]*k)
 B=np.zeros((m+k+1,k))
 for j in range(k):
  b=Legendre.basis(j).convert(kind=Polynomial)(Polynomial([1,2])).coef; B[m+1:m+1+len(b),j]=b
 return a,B

def mode(z,r,n,a):
 s=np.hypot(z,r);x=np.divide(z,s,out=np.ones_like(s),where=s>0);st=np.divide(r,s,out=np.zeros_like(s),where=s>0)
 norm=np.sqrt((2*n+1)/(4*np.pi));Y=norm*eval_legendre(n,x);dY=np.divide(norm*n*(x*eval_legendre(n,x)-eval_legendre(n-1,x)),st,out=np.zeros_like(s),where=st>1e-13)
 q=s*s-1;g=np.polynomial.polynomial.polyval(q,a);gp=np.polynomial.polynomial.polyval(q,np.polynomial.polynomial.polyder(a));F=s**(n-1)*g;D=(n+1)*F+2*s**(n+1)*gp;u=n*(n+1)*F*Y;v=D*dY
 return np.c_[u*x-v*st,u*st+v*x]
def setmode(n,fam):
 lg.P_COEF[:]=0;lg.F_COEF[:]=0;(lg.P_COEF if fam==0 else lg.F_COEF)[n-1]=1

def field(z,r,n,fam,a,correction=False):
 s=np.hypot(z,r);inside=s<1.;u=np.zeros((len(s),2));u[inside]=mode(z[inside],r[inside],n,a)
 if not correction:
  setmode(n,fam);u[~inside]=lg.lamb(z[~inside],r[~inside])[:,:2]
 return u

def op(P,z,r):
 ij=np.floor(np.c_[z,r]).astype(int);items=[]
 for i,j in np.unique(ij,axis=0):
  ids=np.where((ij[:,0]==i)&(ij[:,1]==j))[0];x,y,ix,iy=cg.interp(P,j==0);Z,R=np.meshgrid(i+(x+1)/2,j+(y+1)/2);bx,dx=cg.bases(2*(z[ids]-i)-1,P,ix);by,dy=cg.bases(2*(r[ids]-j)-1,P,iy)
  A=(by[:,:,None]*bx[:,None,:]).reshape(len(ids),-1);X=2*(by[:,:,None]*dx[:,None,:]).reshape(len(ids),-1);Y=2*(dy[:,:,None]*bx[:,None,:]).reshape(len(ids),-1)
  items.append((ids,Z.ravel(),R.ravel(),A,X,Y))
 return items

def interp(items,r,n,fam,a,correction=False):
 v=np.empty((len(r),2));d=np.empty(len(r))
 for ids,z0,r0,A,X,Y in items:
  u=field(z0,r0,n,fam,a,correction);v[ids]=A@u;d[ids]=X@u[:,0]+Y@u[:,1]+v[ids,1]/r[ids]
 return v,d

def shell(nr,na,lo=1.,hi=1.14):
 s,sw=leggauss(nr);s=lo+(hi-lo)*(s+1)/2;mu,mw=leggauss(na);S,M=np.meshgrid(s,mu,indexing='ij');w=(S*S*sw[:,None]*mw[None,:]).ravel();return (S*M).ravel(),(S*np.sqrt(1-M*M)).ravel(),w/w.sum()

def main():
 hist=json.loads(Path('actual_coefficients.json').read_text());z,r,w=shell(12,64);zi,ri,wi=shell(30,64,0.,1.);mu,wm=leggauss(384);rs=np.sqrt(1-mu*mu);normal=np.c_[mu,rs];tan=np.c_[-rs,mu];zs,rr,ws=shell(24,128);orders=[5,6,8,12];train={P:op(P,z,r) for P in orders};test={P:(op(P,mu,rs),op(P,zs,rr)) for P in orders};rows=[];maps={}
 def evaluate(label,aa,group):
  for P in group:
   # six unit-mode responses once, combine actual histories afterwards
   V=[];Q=[];D=[];C=[];R=[]
   for j,a in enumerate(aa):
    n=j//2+1;fam=j%2;v,_=interp(test[P][0],rs,n,fam,a);q,d=interp(test[P][1],rr,n,fam,a);V.append(v);Q.append(q);D.append(d);C.append(mode(zi,ri,n,a));R.append(field(zs,rr,n,fam,a))
   for name,co in hist.items():
    val=np.tensordot(co,V,axes=1);vv=np.tensordot(co,Q,axes=1);dd=np.tensordot(co,D,axes=1);core=np.tensordot(co,C,axes=1);ref=np.tensordot(co,R,axes=1);un=np.sum(val*normal,1);ut=np.sum(val*tan,1)
    rows.append(dict(label=label,P=P,history=name,Un=float(np.sqrt(wm@(un*un)/2)),Ut=float(np.sqrt(wm@(ut*ut)/2)),Unmax=float(max(abs(un))),Utmax=float(max(abs(ut))),shell_rel=float(np.sqrt(np.sum(ws[:,None]*(vv-ref)**2)/np.sum(ws[:,None]*ref**2))),div=float(np.sqrt(ws@(dd*dd))),coremax=float(max(np.linalg.norm(core,axis=1)))))
 # Existing exact stage002 map from its minimum-energy construction.
 from minimum_energy_gate import coeff
 aa=[]
 for n in range(1,4):
  for fam in [0,1]:
   a,B=base_basis(n,fam,6,1);aa.append(a+B@coeff(n,float(fam==0),float(fam==1),6,1))
 maps['stage002']=np.stack(aa).tolist();evaluate('stage002',aa,orders)
 for p,label in [(6,'j2k4_P6_L1e-06'),(8,'j3k4_P8_L1e-06')]:
  aa=np.array(json.loads(Path('maps003.json').read_text())[label]);maps['stage003_P'+str(p)]=aa.tolist();evaluate('stage003_P'+str(p),aa,(p,))
 for m,k in [(2,4),(3,4),(4,3)]:
  for group in [(5,), (6,8), tuple(orders)]:
   for lam in [1e-6,1e-4,1e-2]:
    aa=[]
    for n in range(1,4):
     for fam in [0,1]:
      base,B=base_basis(n,fam,m,k);setmode(n,fam);ref=lg.lamb(z,r)[:,:2];scale=np.sqrt(np.sum(w[:,None]*ref*ref));M=[];b=[]
      for P in group:
       v,d=interp(train[P],r,n,fam,base);cols=[interp(train[P],r,n,fam,B[:,j],True) for j in range(k)]
       M.append(np.vstack([np.stack([(x[0]*np.sqrt(w[:,None])).ravel() for x in cols],1),.03*np.stack([x[1]*np.sqrt(w) for x in cols],1)])/scale);b.append(np.r_[((ref-v)*np.sqrt(w[:,None])).ravel(),-.03*d*np.sqrt(w)]/scale)
      v=mode(zi,ri,n,base);Q=np.stack([(mode(zi,ri,n,B[:,j])*np.sqrt(wi[:,None])).ravel() for j in range(k)],1);M.append(np.sqrt(lam)*Q/scale);b.append(-np.sqrt(lam)*(v*np.sqrt(wi[:,None])).ravel()/scale)
      c=lstsq(np.vstack(M),np.concatenate(b),cond=1e-12)[0];aa.append(base+B@c)
    label=f'j{m}k{k}_P{"-".join(map(str,group))}_L{lam:g}';maps[label]=np.stack(aa).tolist();evaluate(label,aa,group)
 with open('screen.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
 Path('maps.json').write_text(json.dumps(maps));print('screen completed',len(rows),'held-out evaluations',len(maps),'maps')
if __name__=='__main__':main()
