#!/usr/bin/env python3
"""Plot native pre-step CFL, velocity and locations; include failed cases."""
from pathlib import Path
import argparse,json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
p=argparse.ArgumentParser()
p.add_argument('--root',type=Path,default=Path(__file__).resolve().parent)
a=p.parse_args(); root=a.root
out=root/'00Post_hP';out.mkdir(exist_ok=True)
regions={1:'Free exterior',2:'Cage band',3:'Free interior'}
colors={1:'tab:blue',2:'tab:orange',3:'tab:green'}
for case in json.loads((root/'PREPARED.json').read_text())['cases']:
 c=root/case['case']; f=c/'e4_regional_cfl.dat'
 if not f.exists():continue
 data=np.loadtxt(f,ndmin=2)
 if data.shape[1]!=11:raise ValueError(f'Invalid diagnostics {f}')
 fig,ax=plt.subplots(3,2,figsize=(12,10),layout='constrained',sharex=True)
 for reg,lab in regions.items():
  for metric,col in [(1,0),(2,1)]:
   vals=data[(data[:,1]==reg)&(data[:,2]==metric)]
   if not len(vals):continue
   vals=vals[np.argsort(vals[:,5])]
   ax[0,col].plot(vals[:,5],vals[:,7],label=lab,color=colors[reg])
   ax[1,col].plot(vals[:,5],vals[:,10],label=lab,color=colors[reg])
   ax[2,col].plot(vals[:,5],vals[:,8],label=lab+' z/a',color=colors[reg])
   ax[2,col].plot(vals[:,5],vals[:,9],label=lab+' r/a',color=colors[reg],ls='--')
 v=data[data[:,2]==3]
 if len(v):ax[0,1].plot(v[:,5],v[:,7],label='Prescribed Lamb target',color='black',ls=':')
 ax[0,0].axhline(.5,ls='--',color='gray',label='Target CFL')
 ax[0,0].set_ylabel('Maximum native CFL');ax[0,1].set_ylabel('Maximum speed / U∞')
 for col in range(2):
  ax[1,col].set_ylabel('Location s/a')
  ax[2,col].set_ylabel('Location z/a or r/a')
  ax[2,col].set_xlabel('Time (solver time, pre-step)')
  for rr in range(3):ax[rr,col].grid(alpha=.25);ax[rr,col].legend(fontsize=8)
 fig.suptitle(f"{c.name}: dt={case['dt']:.3g}")
 fig.savefig(out/(c.name+'_regional_CFL.png'),dpi=160)
 plt.close(fig)
 print(c.name,'last diagnostic time',data[:,5].max())
