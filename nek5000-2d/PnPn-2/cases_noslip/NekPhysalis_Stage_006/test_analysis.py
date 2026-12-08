#!/usr/bin/env python3
import tempfile,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from replay004 import products
from analyze005 import coeff,sampling,wall,A,Q
with tempfile.TemporaryDirectory() as td:
 c=Path(td);(c/'CASE_META.json').write_text(json.dumps(dict(P=8,sampling='native',dt=1e-5,numSteps=1)))
 m,w=leggauss(48);r=np.sqrt(1-m*m);xy=A*Q*np.c_[m,r];old=np.c_[.1*m,.04*r,m*m];new=old+np.c_[.005*m*m,.001*r*m,.03*m];pr=products(m,w,new);co=coeff(pr)
 rows=[];log=[]
 for st in [0,1]:
  rows.extend(np.c_[np.full(48,st),np.arange(1,49),np.ones(48),np.full(48,st*1e-5),xy,old,new]);
  for j in range(3):log.append(' '.join(map(str,[st,j+1,st*1e-5,1e-5,0,0,*co[j],*pr[j],.01])))
 np.savetxt(c/'stage005_sampling.dat',rows);(c/'stage004_coeff_phase.dat').write_text('\n'.join(log)+'\n');s,missing=sampling(c);assert not missing and max(x['coeff_replay_rel'] for x in s)<1e-13 and len(s)==6
 theta=np.pi*(np.arange(192)+.5)/192;n=np.c_[np.cos(theta),np.sin(theta)];xy=A*n;v0=.003*n;v1=.001*n;a=[]
 for ph,v in [(0,v0),(1,v1)]:a.extend(np.c_[np.ones(192),np.full(192,ph),np.arange(1,193),np.full(192,1e-5),xy,v])
 np.savetxt(c/'stage005_wall_phase.dat',a);r=wall(c)[0];assert abs(r['normal_delta_RMS']-.002)<1e-15 and abs(r['normal_balance'])<1e-18
 print('Manufactured sampling/phase analysis: PASS, correct active extraction, correction cross term and exact paired wall delta.')
 a=np.array(rows);a[0,4]+=1e-4;np.savetxt(c/'stage005_sampling.dat',a)
 try:sampling(c);raise RuntimeError('coordinate fault not rejected')
 except AssertionError:pass
 print('Fault injection: wrong sampling coordinate rejected.')
