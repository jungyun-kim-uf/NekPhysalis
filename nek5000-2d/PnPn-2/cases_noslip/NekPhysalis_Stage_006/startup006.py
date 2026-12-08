#!/usr/bin/env python3
"""Replay magnitude of new regular pressure core over recorded coefficient phases.
Actual coefficients, model pressure at native nodes; no coupled prediction.
"""
import argparse,csv
from pathlib import Path
import numpy as np
from local006 import setup,core_pressure
p=argparse.ArgumentParser();p.add_argument('root',type=Path);a=p.parse_args();rows=[]
for P,name in [(5,'P05_rigid_native'),(6,'P06_new_native'),(8,'P08_new_native')]:
 d=setup(P);z,r,deep,cage,rc=[d[k] for k in ('pz','pr','deep','pcage','rc')];ph={}
 for line in (a.root/name/'stage004_coeff_phase.dat').read_text().splitlines():
  x=list(map(float,line.split()))
  if len(x)==11:ph.setdefault(int(x[0]),[]).append(x[4:6])
 for step,co in ph.items():
  assert len(co)==3
  co=np.array(co).ravel();v=core_pressure(z,r,co,rc,2);mx=float(np.max(abs(v[deep]),initial=0));mc=float(np.max(abs(v[cage]),initial=0));rows.append(dict(P=P,step=step,deep_pressure_max=mx,cage_pressure_max=mc,ratio=mx/max(mc,1e-30)))
for P in (5,6,8):
 r=[x for x in rows if x['P']==P];print(P,'max deep',max(x['deep_pressure_max'] for x in r),'max cage',max(x['cage_pressure_max'] for x in r),'max ratio',max(x['ratio'] for x in r))
with open('startup006.csv','w') as f:c=csv.DictWriter(f,fieldnames=rows[0]);c.writeheader();c.writerows(rows)
