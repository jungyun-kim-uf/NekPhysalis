#!/usr/bin/env python3
"""Actual Stage005 final coeff/gauge & startup support, two-element surrogate.
Deep pressure assumed initialized Stokes field; native snapshot needed to verify.
No claim this is actual global pressure or actual velocity solution.
"""
import argparse,json,csv
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve
from local006 import setup,core_pressure
from replay006 import analytical_nodes

def main():
 a=argparse.ArgumentParser();a.add_argument('root',type=Path);a=a.parse_args();rows=[]
 for name in ['P05_rigid_native','P06_new_native','P08_new_native']:
  c=a.root/name;m=json.loads((c/'CASE_META.json').read_text());P=m['P'];step=m['numSteps'];d=setup(P);pco=[]
  for line in (c/'stage004_coeff_phase.dat').read_text().splitlines():
   x=list(map(float,line.split()));
   if len(x)==11 and int(x[0])==step:pco.extend(x[4:6])
  co=np.array(pco);assert len(co)==6
  q=np.loadtxt(c/'stage27_meanfree_diag.dat');assert int(q[-1,0])==step;g=q[-1,3];width=np.loadtxt(c/'stage33c_width_audit.dat',ndmin=2)[0,1];support=max(.25,1-2*width)
  pz,pr,deep,rc,free,freer=[d[k] for k in ('pz','pr','deep','rc','free','freer')];H,Hr,G,GR,M,wall=[d[k] for k in ('H','Hr','G','GR','mass','wall')];s=np.hypot(pz,pr);p=core_pressure(pz,pr,co,rc,2)-g;p0=p.copy();p0[deep]=0;use=deep&(s>=support);p0[use]=-.03*pz[use]/s[use]**3
  u=analytical_nodes(d['z'],d['r'],co,m['map']);rep=wall(u)
  for masscoef in (0.,1.5/(m['dt']/.005)):
   A=.02*H+masscoef*M;Ar=.02*Hr+masscoef*M;f1=cho_factor(A[np.ix_(free,free)]) if free.any() else None;f2=cho_factor(Ar[np.ix_(freer,freer)]) if freer.any() else None
   for lab,pp in [('startup_history_model',p0),('live_core',p)]:
    rz=G@pp-.02*H@u[:,0];rr=GR@pp-.02*Hr@u[:,1];du=np.zeros_like(u);delta=np.zeros_like(u)
    if f1:du[free,0]=cho_solve(f1,rz[free]);delta[free,0]=cho_solve(f1,(G@(pp-p0))[free])
    if f2:du[freer,1]=cho_solve(f2,rr[freer]);delta[freer,1]=cho_solve(f2,(GR@(pp-p0))[freer])
    w=wall(u+du);dw=wall(delta);rows.append(dict(P=P,kind=lab,masscoef=masscoef,rc=rc,init_support=support,gauge=g,rep_un=rep[0],rep_ut=rep[1],wall_un=w[0],wall_ut=w[1],pressure_delta_un=dw[0],pressure_delta_ut=dw[1],free_residual=float(np.linalg.norm(np.r_[rz[free],rr[freer]]))))
 with open('actual_core006.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
 print(*rows,sep='\n')
if __name__=='__main__':main()
