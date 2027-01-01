#!/usr/bin/env python3
"""Plot fixed-domain final-time metrics, not proof of convergence against a reference."""
import csv,argparse
from pathlib import Path
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
root=Path(__file__).resolve().parent/'00Post_hP'
parser=argparse.ArgumentParser()
parser.add_argument('--baseline',type=Path,action='append',default=[],help='A2-D2 summaries for overlay')
parser.add_argument('--h-summary',type=Path,help='optional h-package upcage_summary.csv for the shared P6 h025 case')
args=parser.parse_args()
with (root/'upcage_summary.csv').open() as f: rows=list(csv.DictReader(f))
if args.h_summary:
    with args.h_summary.open() as f: shared=list(csv.DictReader(f))
    present={r['variation'] for r in rows if r['domain']=='small' and int(r['P'])==6 and float(r['h_over_a'])==.25}
    rows.extend(r for r in shared if r['domain']=='small' and int(r['P'])==6 and float(r['h_over_a'])==.25 and r['variation'] not in present)

for path in args.baseline:
    with path.open() as f:
        for r in csv.DictReader(f):
            if r['variation'] in ('A','B','C','D','A2','B2','C2','D2','A3','B3','C3','D3') and not any(x['variation']==r['variation'] and float(x['h_over_a'])==float(r['h_over_a']) and int(x['P'])==int(r['P']) for x in rows): rows.append(r)
metrics=[('En_rms',r'$E_n$ RMS ($U_\infty$)'),('Et_rms',r'$E_t$ RMS ($U_\infty$)'),('near_1_1p3_div_RMS',r'Strong $R_c$ RMS ($U_\infty/a$)'),('near_1_1p3_mom_full_mag_RMS',r'Strong $R_m$ RMS ($\mu U_\infty/a^2$)')]
colors=dict(zip('ABCDE',plt.get_cmap('tab10').colors[:5]))
for study in ['h','p']:
    fig,axs=plt.subplots(2,2,figsize=(11,8),constrained_layout=True)
    for ax,(key,label) in zip(axs.flat,metrics):
        for v in ('A','B','C','D','A2','B2','C2','D2','A3','B3','C3','D3','E'):
            data=[]
            for r in rows:
                if r['domain']!='small' or r['variation']!=v:continue
                if study=='h' and int(r['P'])!=6:continue
                if study=='p' and float(r['h_over_a'])!=.25:continue
                try:y=float(r[key]);x=float(r['h_over_a'] if study=='h' else r['P'])
                except (KeyError,ValueError):continue
                if np.isfinite(y) and y>0:data.append((x,y))
            if data:
                x,y=np.array(sorted(data)).T;ax.plot(x,y,'o-' if len(v)==1 else ('s--' if v.endswith('2') else 'o-'),color=colors[v[0]],label=v)
        ax.set_yscale('log')
        if study=='h':ax.set_xscale('log');ax.set_xticks([.125,.25,.5,1],labels=['0.125','0.25','0.5','1']);ax.invert_xaxis()
        else:ax.set_xticks([3,6,9,12,15])
        ax.set_xlabel('h/a' if study=='h' else 'Polynomial degree P');ax.set_ylabel(label);ax.grid(True,which='both',alpha=.25)
        if ax.has_data():ax.legend(ncol=2,fontsize=8)
    fig.suptitle('Fixed-domain refinement: '+('P = 6' if study=='h' else 'h/a = 0.25')+'; t = 1 (check steady state)')
    fig.savefig(root/(study+'_refinement.png'),dpi=180);plt.close(fig)

# Native pressure grid RMS in independent panels; do not substitute strong Rc.
fig,axs=plt.subplots(1,2,figsize=(11,4),constrained_layout=True)
for ax,study in zip(axs,['h','p']):
    for v in ('A','B','C','D','A2','B2','C2','D2','A3','B3','C3','D3','E'):
        pts=[]
        for r in rows:
            if r['variation']!=v: continue
            if study=='h' and int(r['P'])!=6: continue
            if study=='p' and float(r['h_over_a'])!=.25: continue
            try: y=float(r['near_1_1p3_Rc_discrete_RMS'])
            except (ValueError,KeyError): continue
            if y>0 and np.isfinite(y): pts.append((float(r['h_over_a'] if study=='h' else r['P']),y))
        if pts:
            x,y=np.array(sorted(pts)).T
            ax.plot(x,y,'s--' if v.endswith('2') else 'o-',color=colors[v[0]],label=v)
    ax.set_yscale('log')
    if study=='h':
        ax.set_xscale('log');ax.set_xticks([.125,.25,.5,1],labels=['0.125','0.25','0.5','1']);ax.invert_xaxis()
    else: ax.set_xticks([3,6,9,12,15])
    ax.set_xlabel('h/a' if study=='h' else 'Polynomial degree P')
    ax.set_ylabel(r'Native GL/GJ $R_c$ RMS ($U_\infty/a$)')
    ax.grid(True,which='both',alpha=.25)
    if ax.has_data(): ax.legend(ncol=2,fontsize=8)
fig.suptitle('Mass-inverted discrete divergence, 1 ≤ s/a < 1.3, t = 1')
fig.savefig(root/'native_divergence_refinement.png',dpi=180);plt.close(fig)
