import sys, numpy as np
from pathlib import Path
from scipy.special import roots_legendre
sys.path.insert(0,str(Path(__file__).resolve().parent/'A3'))
from field_tools import gll,glj,basis
for h in [1.,.5,.25,.125]:
 n=7; xx=gll(n); pp=roots_legendre(n-2)[0]; I=basis(xx,pp); Dx=basis(xx,pp,1)*2/h
 els=[]; cage=set()
 for x in np.arange(-1.5,1.5,h) if h<1 else np.arange(-2,2,h):
  # ensure grid anchored at 0
  for y in np.arange(0,1.5,h):
   yy=glj(n) if y==0 else xx
   z,r=np.meshgrid(x+h*(xx+1)/2,y+h*(yy+1)/2)
   mask=np.hypot(z,r)<1-1e-12
   cross=np.zeros_like(mask);cross[:,1:]|=mask[:,1:]!=mask[:,:-1];cross[:,:-1]|=mask[:,1:]!=mask[:,:-1];cross[1:,:]|=mask[1:,:]!=mask[:-1,:];cross[:-1,:]|=mask[1:,:]!=mask[:-1,:]
   keys=list(zip(z.round(10).ravel(),r.round(10).ravel()))
   cage.update(k for k,b in zip(keys,(cross&~mask).ravel()) if b)
   els.append((x,y,yy,mask,keys,r))
 bad=[]; near=[]
 for x,y,yy,mask,keys,r in els:
  zp,rp=np.meshgrid(x+h*(pp+1)/2,y+h*(pp+1)/2); freep=(np.hypot(zp,rp)>=1).ravel()
  if not freep.any() or freep.all():continue
  free=~mask.ravel() & np.array([k not in cage for k in keys])
  J=basis(yy,pp); Dy=basis(yy,pp,1)*2/h
  D1=np.kron(J,Dx); D2=np.kron(Dy,I)+np.kron(J,I)/rp.ravel()[:,None]
  D=np.column_stack((D1[:,free],D2[:,free&(r.ravel()>1e-12)]))[freep]
  s=np.linalg.svd(D,compute_uv=False); rank=np.linalg.matrix_rank(D) if D.size else 0
  if rank<freep.sum(): bad.append((x,y,int(freep.sum()),int(free.sum()),rank))
  elif s[-1]/s[0]<1e-5: near.append((x,y,s[-1]/s[0]))
 print(h,'cage',len(cage),'bad rank',bad,'near',near)
