#!/usr/bin/env python3
"""TrackD05 P8 r1 (NO pressure cage): native-node vector plots at t=1.
On HPC: python3 plot_cage_vectors_after.py --root . --out cage_vector_figs_after
The script also saves compact TD05_after_native_nodes.npz. Send that NPZ
instead of raw fields; replot it using --data FILE --out DIRECTORY.
Requires numpy, scipy, matplotlib. No solver run or input modification.
"""
import argparse, struct, hashlib, json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import legvander
from scipy.special import roots_jacobi, roots_legendre
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

A = 0.005  # particle radius in case coordinate units; Uinf=1.0
CASES = {  # velocity cage layers, interior treatment
    'A2': dict(uout=True,  uin=False, interior_constrained=True,
              title='A2: Uout-S1, interior constrained'),
    'B2': dict(uout=True,  uin=False, interior_constrained=False,
              title='B2: Uout-S1, interior free'),
    'C2': dict(uout=False, uin=True,  interior_constrained=False,
              title='C2: Uin-S1, interior free'),
    'D2': dict(uout=True,  uin=True,  interior_constrained=False,
              title='D2: Uout-S1 + Uin-S1, interior free'),
}

def gll(n): return np.r_[-1., roots_jacobi(n-2, 1, 1)[0], 1.]
def glj(n): return np.r_[-1., roots_jacobi(n-2, 1, 2)[0], 1.]
def lagrange(nodes, x):
    C = np.linalg.inv(legvander(nodes, len(nodes)-1))
    return legvander(np.atleast_1d(x), len(nodes)-1) @ C

def read_field(p):
    with open(p, 'rb') as f:
        h = f.read(132).decode('ascii').split(); marker = f.read(4)
        w, n, ny, nz, ne = map(int, h[1:6]); code = h[11]
        end = next(e for e in '<>' if abs(struct.unpack(e+'f', marker)[0]-6.54321) < 1e-4)
        ids = np.frombuffer(f.read(4*ne), end+'i4'); o = np.argsort(ids)
        dt = end+'f%d' % w
        rd = lambda c: np.frombuffer(f.read(w*ne*n*n*c), dt).reshape(ne, c, n, n)[o].astype(float)
        if (n,ny,nz,ne,w)!=(9,9,1,6400,8):
            raise ValueError(f'{p}: expected P8, 6400 elements and double precision: {h}')
        if int(h[8])!=100000 or abs(float(h[7])-1.0)>1e-8:
            raise ValueError(f'{p}: expected final step 100000, t=1')
        if 'X' not in code or 'U' not in code:
            raise ValueError(f'{p}: coordinates or velocity missing')
        if int(h[6])!=ne or int(h[9])!=0 or int(h[10])!=1:
            raise ValueError(f'{p}: expected one complete field file')
        if not np.array_equal(np.sort(ids), np.arange(1,ne+1)):
            raise ValueError(f'{p}: incomplete element list')
        xy = rd(2); uv = rd(2)
    return n, xy, uv          # arrays [e, comp, j(r), i(z)]

def cross_shell(inside, side):
    """Nodes with flag==side having an i/j neighbour of the opposite flag."""
    c = np.zeros_like(inside)
    c[1:, :] |= inside[1:, :] != inside[:-1, :]; c[:-1, :] |= inside[1:, :] != inside[:-1, :]
    c[:, 1:] |= inside[:, 1:] != inside[:, :-1]; c[:, :-1] |= inside[:, 1:] != inside[:, :-1]
    return c & (inside == side)

def element_data(n, xy, uv):
    xn = gll(n); pg = roots_legendre(n-2)[0]
    lo = xy.min(axis=(2, 3)) / A; hi = xy.max(axis=(2, 3)) / A
    sel = np.flatnonzero((lo[:, 0] > -2-1e-6) & (hi[:, 0] < 2+1e-6) & (hi[:, 1] < 2+1e-6))
    out = []
    for e in sel:
        ax = lo[e, 1] < 1e-8
        yn = glj(n) if ax else xn                       # native radial velocity nodes
        ypn = roots_jacobi(n-2, 0, 1)[0] if ax else pg  # native radial pressure nodes
        z0, z1, r0, r1 = lo[e, 0], hi[e, 0], lo[e, 1], hi[e, 1]
        Z, R = np.meshgrid(z0+(z1-z0)*(xn+1)/2, r0+(r1-r0)*(yn+1)/2)
        Ty = lagrange(xn, yn)                           # GLL export -> native radial nodes
        u = np.einsum('jk,ckl->cjl', Ty, uv[e])
        Zp, Rp = np.meshgrid(z0+(z1-z0)*(pg+1)/2, r0+(r1-r0)*(ypn+1)/2)
        out.append(dict(e=e, Z=Z, R=R, u=u, Zp=Zp, Rp=Rp))
    # velocity-node inside flags; cage shells are taken per element and then
    # unioned across shared nodes (dsop 'MXA' in the solver)
    keys = {}
    for d in out:
        ins = np.hypot(d['Z'], d['R']) < 1.0 - 1e-12  # exact surface nodes counted outside, audit checked
        d['inside'] = ins
        d['uout'] = cross_shell(ins, False); d['uin'] = cross_shell(ins, True)
        insp = np.hypot(d['Zp'], d['Rp']) < 1.0
        d['pin'] = cross_shell(insp, True)
        for name in ('uout', 'uin'):
            for z, r in zip(d['Z'][d[name]], d['R'][d[name]]):
                keys.setdefault(name, set()).add((round(z, 9), round(r, 9)))
    for d in out:
        for name in ('uout', 'uin'):
            k = keys.get(name, set())
            d[name] = np.array([[(round(z, 9), round(r, 9)) in k for z, r in zip(zr, rr)]
                                for zr, rr in zip(d['Z'], d['R'])])
            d[name] &= (d['inside'] if name=='uin' else ~d['inside'])
    return out

def draw(ax, data, cfg, scale, show_pressure, ufield='u', exterior_only=False):
    for d in data:
        z0, z1 = d['Z'].min(), d['Z'].max(); r0, r1 = d['R'].min(), d['R'].max()
        ax.add_patch(plt.Rectangle((z0, r0), z1-z0, r1-r0, fill=False, lw=1.0, ec='0.35'))
    th = np.linspace(0, np.pi, 400)
    ax.plot(np.cos(th), np.sin(th), 'k-', lw=1.6)
    for d in data:
        Z, R, u, ins = d['Z'], d['R'], d[ufield], d['inside']
        if exterior_only: u = np.where(ins[None], 0.0, u)
        cage = np.zeros_like(ins)
        if cfg['uout']: cage |= d['uout']
        if cfg['uin']: cage |= d['uin']
        constrained_int = ins & ~cage if cfg['interior_constrained'] else np.zeros_like(ins)
        free = ~cage & ~constrained_int
        keep = ~(ins if exterior_only else np.zeros_like(ins))
        ax.quiver(Z[keep], R[keep], u[0][keep], u[1][keep], angles='xy', scale_units='xy', scale=scale,
                  width=0.0028, color='0.15', zorder=3)
        ax.scatter(Z[free & ~ins], R[free & ~ins], s=10, facecolors='white', edgecolors='0.4', lw=.6, zorder=4)
        ax.scatter(Z[free & ins], R[free & ins], s=10, facecolors='#f2c14e', edgecolors='0.4', lw=.6, zorder=4)
        ax.scatter(Z[constrained_int], R[constrained_int], s=14, marker='s', c='0.55', zorder=4)
        if cfg['uout']:
            m = d['uout']; ax.scatter(Z[m], R[m], s=26, c='#d62728', zorder=5)
        if cfg['uin']:
            m = d['uin']; ax.scatter(Z[m], R[m], s=26, c='#1f77b4', zorder=5)
        if show_pressure:
            m = d['pin']; ax.scatter(d['Zp'][m], d['Rp'][m], s=20, marker='x', c='#2ca02c', lw=1.0, zorder=6)
    ax.set_aspect('equal'); ax.set_xlim(-2.05, 2.05); ax.set_ylim(-0.05, 2.05)
    ax.set_xlabel('z / a'); ax.set_ylabel('r / a'); ax.set_title(cfg['title'], fontsize=11)

def legend_handles(show_pressure):
    h = [Line2D([], [], ls='', marker='o', mfc='white', mec='0.4', label='free, fluid'),
         Line2D([], [], ls='', marker='o', mfc='#f2c14e', mec='0.4', label='free, inside particle'),
         Line2D([], [], ls='', marker='s', color='0.55', label='constrained interior velocity (A2)'),
         Line2D([], [], ls='', marker='o', color='#d62728', label='velocity cage Uout-S1'),
         Line2D([], [], ls='', marker='o', color='#1f77b4', label='velocity cage Uin-S1')]
    if show_pressure:
        h.append(Line2D([], [], ls='', marker='x', color='#2ca02c', label='pressure cage Pin-S1'))
    return h

def validate(data):
    expected={'inside':104,'uout':36,'uin':22}
    base=data['A2']
    for case,ds in data.items():
        if len(ds)!=8: raise ValueError(f'{case}: expected 8 elements')
        counts={k:sum(int(d[k].sum()) for d in ds) for k in expected}
        if counts!=expected:
            raise ValueError(f'{case}: reconstructed mask {counts} != runtime audit {expected}')
        for d,b in zip(ds,base):
            if d['Z'].shape!=(9,9) or d['u'].shape!=(2,9,9):
                raise ValueError(f'{case}: wrong array shapes')
            if not np.all(np.isfinite(d['u'])):
                raise ValueError(f'{case}: nonfinite velocity')
            for k in ('Z','R','inside','uout','uin'):
                if not np.array_equal(d[k],b[k]):
                    raise ValueError(f'{case}: different element coordinates/masks: {k}')
    print('All reconstructed masks agree with recorded inside/Uout/Uin copy counts:',expected)

def save_compact(path,data,meta):
    arrays={}
    for case,ds in data.items():
        for key in ('Z','R','u','inside','uout','uin'):
            arrays[case+'_'+key]=np.stack([d[key] for d in ds])
    np.savez_compressed(path,**arrays,metadata=np.array(json.dumps(meta)))

def read_compact(path):
    with np.load(path,allow_pickle=False) as f:
        meta=json.loads(str(f['metadata']))
        if meta.get('schema')!='TD05-after-r1-native-nodes-v1' or meta.get('time')!=1.0:
            raise ValueError('unexpected data metadata')
        data={c:[{k:f[c+'_'+k][i] for k in ('Z','R','u','inside','uout','uin')} for i in range(8)] for c in CASES}
    validate(data)
    return data,meta

def read_run(root,field):
    data={};meta={'schema':'TD05-after-r1-native-nodes-v1','time':1.0,'step':100000,'P':8,'h_over_a':1.,'Uinf':1.,'case_info':{}}
    for c in CASES:
        p=root/c/field
        m=json.loads((root/c/'RUN_COMPLETE.json').read_text())
        cfg=json.loads((root/c/'CASE_META.json').read_text())
        if cfg['pressure_cage'] or cfg['pressure_interior_free']!=(c!='A2'):
            raise ValueError(f'{c}: not expected r1 pressure treatment')
        want=next(x for x in m['fields'] if x['step']==100000)
        if p.name!=want['file'] or p.stat().st_size!=want['bytes']:
            raise ValueError(f'{c}: field does not match final output record')
        g=np.loadtxt(root/c/'a04_upcage_geometry.dat',ndmin=2)[-1]
        a=np.loadtxt(root/c/'core_d_helm_audit.dat',ndmin=2)[-1]
        pp=np.loadtxt(root/c/'stage23_operator_audit.dat',ndmin=2)[-1]
        expected_cages={'A2':(0,36),'B2':(0,36),'C2':(22,0),'D2':(22,36)}
        if tuple(a[2:4].astype(int))!=expected_cages[c] or g[8]!=0 or pp[2]!=0 or pp[3]!=(68 if c=='A2' else 0):
            raise ValueError(f'{c}: runtime mask audit mismatch')
        n,xy,uv=read_field(p)
        data[c]=element_data(n,xy,uv)
        meta['case_info'][c]={'field':str(p),'sha256':hashlib.sha256(p.read_bytes()).hexdigest(),'helm_audit':a.tolist(),'pressure_audit':pp.tolist()}
    validate(data)
    return data,meta

def plot_all(data,out,scale):
    out.mkdir(parents=True,exist_ok=True)
    fig,axs=plt.subplots(2,2,figsize=(15,9.8))
    for ax,c in zip(axs.flat,CASES):
        draw(ax,data[c],CASES[c],scale,False)
    fig.legend(handles=legend_handles(False),loc='lower center',ncol=5,fontsize=9,frameon=False)
    fig.suptitle(f'No pressure cage (r1), t=1: velocity at native velocity nodes, 4×2 elements\n'
                 f'Common arrow length {1/scale:.3g} a per unit U',fontsize=12)
    fig.tight_layout(rect=(0,.05,1,.94),h_pad=2.5)
    for ext in ('png','pdf'): fig.savefig(out/f'cage_vectors_A2B2C2D2.{ext}',dpi=220)
    plt.close(fig)
    records=[]
    for ext_only,tag in ((False,''),(True,'_exterior')):
        fig,axs=plt.subplots(3,1,figsize=(10,14.5))
        for ax,c in zip(axs,('B2','C2','D2')):
            for d,dA in zip(data[c],data['A2']):
                d['du']=d['u']-dA['u']
            vals=np.concatenate([np.hypot(*d['du'])[~d['inside']] if ext_only else np.hypot(*d['du']).ravel() for d in data[c]])
            dscale=max(float(vals.max()),1e-15)/.30
            v=np.concatenate([np.hypot(*d['du'])[~d['inside']] for d in data[c]])
            cfg=dict(CASES[c])
            cfg['title']=CASES[c]['title']+'   (u - u_A2)\n'+f'fluid nodes: max {v.max():.3f} U, RMS {np.sqrt(np.mean(v*v)):.3f} U; arrow length {1/dscale:.3g} a per unit U'
            draw(ax,data[c],cfg,dscale,False,'du',ext_only)
            records.append((c,'exterior' if ext_only else 'all',float(v.max()),float(np.sqrt(np.mean(v*v))),1/dscale))
        fig.legend(handles=legend_handles(False),loc='lower center',ncol=3,fontsize=9,frameon=False)
        what='fluid nodes only' if ext_only else 'all nodes'
        fig.suptitle(f'No pressure cage (r1), t=1: difference from A2, {what}\n(each panel has its own arrow scale)',fontsize=12)
        fig.tight_layout(rect=(0,.06,1,.94),h_pad=2.0)
        for e in ('png','pdf'): fig.savefig(out/f'cage_vectors_diff_vs_A2{tag}.{e}',dpi=200)
        plt.close(fig)
    import csv
    with (out/'cage_vector_difference_stats.csv').open('w',newline='') as f:
        w=csv.writer(f);w.writerow(['case','displayed_arrows','fluid_node_max_over_U','fluid_node_RMS_over_U','arrow_length_a_per_U']);w.writerows(records)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    g=ap.add_mutually_exclusive_group(required=True)
    g.add_argument('--root',type=Path)
    g.add_argument('--data',type=Path)
    ap.add_argument('--field',default='set0.f00005')
    ap.add_argument('--out',type=Path,default=Path('cage_vector_figs_after'))
    ap.add_argument('--scale',type=float,default=1/.197,help='common velocity plot scale: default matches supplied Before plot (0.197 a per U)')
    ap.add_argument('--extract-only',action='store_true',help='write only small native-node NPZ, no plots')
    a=ap.parse_args()
    if not np.isfinite(a.scale) or a.scale<=0: ap.error('--scale must be positive')
    a.out.mkdir(parents=True,exist_ok=True)
    if a.root:
        data,meta=read_run(a.root,a.field)
        save_compact(a.out/'TD05_after_native_nodes.npz',data,meta)
    else: data,meta=read_compact(a.data)
    if not a.extract_only: plot_all(data,a.out,a.scale)
    print('Wrote',a.out.resolve())

if __name__=='__main__':main()
