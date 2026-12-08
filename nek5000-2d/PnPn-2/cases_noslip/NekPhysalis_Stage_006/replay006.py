#!/usr/bin/env python3
"""Replay Stage005 wall samples with coefficients used by the same PLAN3.
Analytic interpolant assumes affine U6400 geometry, verified by Stage005
native sample setup and mesh metadata. No field change; actual wall traces.
"""
import argparse,json,csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import legvander
from local_gate import nodes,lamb,P_COEF,F_COEF
from screen004 import mode
HERE=Path(__file__).resolve().parent
maps=json.loads((HERE/'maps.json').read_text())

def analytical_nodes(z,r,co,variant):
 P_COEF[:]=co[::2];F_COEF[:]=co[1::2]
 s=np.hypot(z,r);outside=s>=1-1e-13;u=np.zeros((len(z),2));u[outside]=lamb(z[outside],r[outside])[:,:2]
 if variant!='rigid':
  u[~outside]=sum(co[k]*mode(z[~outside],r[~outside],k//2+1,c) for k,c in enumerate(maps[variant]))
 return u

def ideal_interp(P,z,r,co,variant):
 v=np.empty((len(z),2));ij=np.floor(np.c_[z,r]).astype(int)
 for i,j in np.unique(ij,axis=0):
  ix=np.flatnonzero(np.all(ij==[i,j],axis=1));x=nodes(P,False);y=nodes(P,j==0);Z,R=np.meshgrid(i+(x+1)/2,j+(y+1)/2);u=analytical_nodes(Z.ravel(),R.ravel(),co,variant).reshape(P+1,P+1,2)
  bx=legvander(2*(z[ix]-i)-1,P)@np.linalg.inv(legvander(x,P));by=legvander(2*(r[ix]-j)-1,P)@np.linalg.inv(legvander(y,P));v[ix]=np.einsum('ia,ib,abk->ik',by,bx,u,optimize=True)
 return v

def metrics(u,v,w):
 t=np.sum(u*v,axis=1);return np.sqrt(w@(t*t))

def run(root):
 rows=[]
 for name in ('P05_rigid_native','P06_new_native','P08_new_native'):
  c=root/name;meta=json.loads((c/'CASE_META.json').read_text());P=meta['P'];variant=meta['map'];phase={}
  for l in (c/'stage004_coeff_phase.dat').read_text().splitlines():
   a=list(map(float,l.split()));
   if len(a)==11 and a[1]>0:phase.setdefault(int(a[0]),[]).append(a)
  a=np.loadtxt(c/'stage005_wall_phase.dat').reshape(-1,192,8)
  for b in a:
   st,ph=map(int,b[0,:2]);assert st in phase and len(phase[st])==3 and np.array_equal(np.array(phase[st])[:,1],[1,2,3]);co=np.array(phase[st])[:,4:6].ravel();z,r=b[:,4:6].T/.005;normal=np.c_[z,r];tan=np.c_[-r,z];w=r/r.sum();u=b[:,6:8];rep=ideal_interp(P,z,r,co,variant);d=u-rep
   row=dict(case=name,P=P,step=st,phase=ph,time=b[0,3]);
   for k,v in [('Un',normal),('Ut',tan)]:
    for lab,val in [('actual',u),('representation',rep),('discrepancy',d)]:row[f'{k}_{lab}_RMS']=metrics(val,v,w)
    row[k+'_cross']=float(2*w@(np.sum(rep*v,axis=1)*np.sum(d*v,axis=1)))
    assert abs(row[k+'_actual_RMS']**2-row[k+'_representation_RMS']**2-row[k+'_discrepancy_RMS']**2-row[k+'_cross'])<1e-9
   rows.append(row)
 return rows
if __name__=='__main__':
 ap=argparse.ArgumentParser();ap.add_argument('root',type=Path);a=ap.parse_args();rows=run(a.root)
 with open(HERE/'replay006.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
 print(len(rows),'phase records'); print(*[r for r in rows if r['step']==(2000 if r['P']==8 else 1000) and r['phase']==1],sep='\n')
