#!/usr/bin/env python3
"""Separate regional native and strong diagnostics; no mixing of operators."""
from pathlib import Path
import csv
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
root=Path(__file__).resolve().parent
out=root/'00Post_hP'
with (out/'upcage_summary.csv').open() as f:
    summary=list(csv.DictReader(f))
gll=[]
if (out/'gll_momentum.csv').exists():
    with (out/'gll_momentum.csv').open() as f:gll=list(csv.DictReader(f))
regions=['exterior','near_1_1p3','shell_1p3_2','shell_2_5','cut_exterior','noncut_exterior','cage_elements','free_exterior','free_interior']
metrics=[
 ('Native GL divergence',r'$R_c$ ($U_\infty/a$)','Rc_discrete_RMS',False),
 ('Native unmasked momentum',r'$R_m$ ($\mu U_\infty/a^2$)','Rm_native_unmasked_RMS',False),
 ('Native free-component momentum',r'$R_m$ ($\mu U_\infty/a^2$)','Rm_native_free_RMS',False),
 ('Strong GLL momentum, BDF2',r'$R_m$ ($\mu U_\infty/a^2$)','Rm_GLL_valid_nodes_RMS',True),
 ('Strong GLL divergence',r'$R_c$ ($U_\infty/a$)','Rc_GLL_strong_valid_nodes_RMS',True)]
for study in ('h','p'):
    fig,axs=plt.subplots(2,3,figsize=(16,9),constrained_layout=True)
    for ax,(name,ylabel,key,isgll) in zip(axs.flat,metrics):
        for reg in regions:
            points=[]
            for r in (gll if isgll else summary):
                if r.get('variation')!='E' or (isgll and r.get('region')!=reg):continue
                h=float(r['h_over_a']);p=int(r['P'])
                if (study=='h' and p!=6) or (study=='p' and h!=.25):continue
                try:y=float(r[key if isgll else reg+'_'+key])
                except (KeyError,ValueError):continue
                if np.isfinite(y) and y>0:points.append((h if study=='h' else p,y))
            if points:
                x,y=np.array(sorted(points)).T;ax.plot(x,y,'o-',label=reg)
        ax.set_title(name);ax.set_ylabel(ylabel);ax.set_yscale('log')
        if study=='h':
            ax.set_xscale('log');ax.set_xticks([.125,.25,.5],labels=['0.125','0.25','0.5']);ax.invert_xaxis();ax.set_xlabel('h/a')
        else:ax.set_xticks([3,6,9,12,15]);ax.set_xlabel('Polynomial degree P')
        ax.grid(True,which='both',alpha=.22)
        if ax.has_data():ax.legend(fontsize=7,ncol=2)
    axs.flat[-1].axis('off')
    fig.suptitle('Case E — final-time regional diagnostics (verify steady state)')
    fig.savefig(out/f'{study}_regional_native_strong.png',dpi=180);plt.close(fig)
