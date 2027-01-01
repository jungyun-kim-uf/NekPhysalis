#!/usr/bin/env python3
"""native Rc over the deck's retained pressure space (Nek 'retained' region), post hoc.

excluded pressure points, as built in set.usr:
  Pin-S1 decks (A-D):   mask_cage_p = strict-interior GL points with an element-local GL neighbour outside
                        (stage35bm_build_topo_pressure, first crossing shell; reproduces RUN_COMPLETE p_copies,
                        p_min, p_max exactly), plus all interior points if the interior is constrained (A).
  A-type no-cage decks: strict interior.
  r4/r5 a3_frozen decks: plus every pressure point of a fully frozen element (all GLL velocity nodes interior or
                        in the reconstructed Uout-S1 cage).
usage: python3 rc_retained.py chosen.txt case1 [case2 ...]   (or 'all')  -> rc_retained.csv
Self-check rows: h0125_P6_A3 (Nek retained 2.7113727477e-09, 317488 pts) and h025_P6_A2 (Nek 7.42432e-11, 79380 pts).
"""
import sys, json, csv
from pathlib import Path
import numpy as np
sys.path.insert(0, str(Path(__file__).resolve().parent))
from field_tools import Field, header, native_topology, basis, gll
from scipy.special import roots_legendre, roots_jacobi

def run(name, c):
    meta = json.loads((c / 'CASE_META.json').read_text())
    final = max(c.glob('set0.f[0-9][0-9][0-9][0-9][0-9]'), key=lambda q: header(q)['step'])
    f = Field(final, velocity_scale=1.); f.make_cart(int(meta['Nx']), int(meta['Nr']))
    pin = str(meta.get('p_topology', '')).startswith('Pin')
    ifree = str(meta.get('pressure_interior_free', meta.get('interior_free', True))).lower() == 'true'
    frz_deck = 'a3_frozen' in (c / 'set.usr').read_text()
    frozen = set()
    if frz_deck:
        data, cut, cage, touch = native_topology(f, 1)
        for ax, e, xn_, yn, z, r, s, keys, inside in data:
            cg = np.array([tuple(k) in cage for k in keys]).reshape(s.shape)
            frozen |= set(int(x) for x in e[np.all(inside | cg, axis=(1, 2))])
    n = f.n; x = gll(n); pg, wg = roots_legendre(n - 2); pj, wj = roots_jacobi(n - 2, 0, 1)
    Bz, Dz = basis(x, pg), basis(x, pg, 1)
    cnt = 0; m = 0.; s2 = 0.; mx = 0.; npc = 0; pmin = 9.; pmax = 0.
    for e in range(len(f.xy)):
        lo, hi = f.lo[e], f.hi[e]; hz, hr = hi - lo; axis = abs(lo[1]) < 1e-10
        py, wy = (pj, wj) if axis else (pg, wg); By, Dy = basis(x, py), basis(x, py, 1)
        Z, R = np.meshgrid(lo[0] + hz * (1 + pg) / 2, lo[1] + hr * (1 + py) / 2)
        Sd = np.hypot(Z * 0.005, R * 0.005); ins = Sd < 0.005
        u, v = f.f[e, 0], f.f[e, 1]
        div = By @ u @ Dz.T * (2 / hz) + Dy @ v @ Bz.T * (2 / hr) + (By @ v @ Bz.T) / R
        W = np.outer(wy, wg) * hz * hr / 4 * ((hr / 2) if axis else R) * 0.005 ** 3
        exc = np.zeros_like(ins)
        if pin:
            cr = np.zeros_like(ins)
            cr[1:, :] |= ins[1:, :] != ins[:-1, :]; cr[:-1, :] |= ins[1:, :] != ins[:-1, :]
            cr[:, 1:] |= ins[:, 1:] != ins[:, :-1]; cr[:, :-1] |= ins[:, 1:] != ins[:, :-1]
            pc = cr & ins; exc |= pc; npc += int(pc.sum())
            if pc.any(): pmin = min(pmin, Sd[pc].min() / 0.005); pmax = max(pmax, Sd[pc].max() / 0.005)
        if not ifree: exc |= ins
        if e in frozen: exc[:] = True
        keep = ~exc
        cnt += int(keep.sum()); m += W[keep].sum(); s2 += (W[keep] * div[keep] ** 2).sum()
        if keep.any(): mx = max(mx, np.abs(div[keep]).max())
    return dict(case=name, pin=pin, interior_free=ifree, frozen_elements=len(frozen), pcage_points=npc,
                pcage_smin=pmin if npc else '', pcage_smax=pmax if npc else '', region='retained', npoints=cnt,
                volume_per_radian=m, Rc_discrete_RMS=np.sqrt(s2 / m), Rc_discrete_Linf=mx, source_dir=str(c))

if __name__ == '__main__':
    chosen = dict(l.rstrip('\n').split('\t') for l in open(sys.argv[1]) if '\t' in l)
    want = list(chosen) if sys.argv[2:] == ['all'] else sys.argv[2:]
    rows = []
    for nm in want:
        try:
            rows.append(run(nm, Path(chosen[nm]))); print('RETAINED', nm, rows[-1]['npoints'], rows[-1]['Rc_discrete_RMS'], 'pcage', rows[-1]['pcage_points'], flush=True)
        except Exception as ex:
            print('FAILED', nm, repr(ex), flush=True)
    with open('rc_retained.csv', 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    print('-> rc_retained.csv', len(rows), 'rows')
