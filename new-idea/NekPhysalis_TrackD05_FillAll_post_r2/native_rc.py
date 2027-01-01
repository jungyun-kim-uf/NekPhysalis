#!/usr/bin/env python3
"""Post-hoc native PN/PN-2 continuity residual, Nek5000 OPDIV reproduction.

For the fixed affine axisymmetric Cartesian meshes used in TrackD05, Nek's
OPDIV(u)*BM2INV at pressure node q equals (du/dz + dv/dr + v/r)(q), where
the velocity is the degree-(n-1) element polynomial (GLL nodes in z, and in r
after prepost's GLJ->GLL map on axis elements) and q is a GL x GL node
(GL x GJ(0,1) node on axis elements).  BM2 = native pressure mass.
Output columns and region definitions are identical to the in-run
case_e_native_div / TD3 native audit (native_divergence.csv).
"""
import argparse, json, csv
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, roots_jacobi
from field_tools import Field, basis, gll

NAMES = ['all_pressure', 'interior', 'exterior', 'near_1_1p3', 'shell_1p3_2', 'shell_2_5',
         'cut_exterior', 'noncut_exterior', 'retained', 'excluded']

def native_rc(f, excluded_rule='interior'):
    n = f.n; x = gll(n)
    pg, wg = roots_legendre(n - 2); pj, wj = roots_jacobi(n - 2, 0, 1)
    Bz, Dz = basis(x, pg), basis(x, pg, 1)
    acc = {k: [0, 0., 0., 0., 0.] for k in NAMES}   # count, mass, sum w v^2, max|v|, sum dim^2
    for e in range(len(f.xy)):
        lo, hi = f.lo[e], f.hi[e]; hz, hr = hi - lo
        axis = abs(lo[1]) < 1e-10
        py, wy = (pj, wj) if axis else (pg, wg)
        By, Dy = basis(x, py), basis(x, py, 1)
        z = lo[0] + hz * (1 + pg) / 2; r = lo[1] + hr * (1 + py) / 2
        Z, R = np.meshgrid(z, r)                      # [j(r), i(z)]
        u, v = f.f[e, 0], f.f[e, 1]                   # [j(r), i(z)]
        dudz = By @ u @ Dz.T * (2 / hz)
        dvdr = Dy @ v @ Bz.T * (2 / hr)
        vv = By @ v @ Bz.T
        div = dudz + dvdr + vv / R                    # nondimensional (lengths /a, u /U)
        jac = hz * hr / 4
        W = np.outer(wy, wg) * jac * ((hr / 2) if axis else R)   # nondimensional BM2 (per radian)
        W = W * 0.005 ** 3                            # dimensional BM2 (a^3)
        dim = div * W / 0.005                         # dimensional OPDIV (U=1)
        S = np.hypot(Z, R)
        zmin = max(0., lo[0], -hi[0]); rmin = max(0., lo[1], -hi[1])
        smin = np.hypot(zmin, rmin); smax = np.hypot(max(abs(lo[0]), abs(hi[0])), max(abs(lo[1]), abs(hi[1])))
        cut = smin < 1 - 1e-12 and smax > 1 + 1e-12
        inn = S < 1.
        exc = inn if excluded_rule == 'interior' else np.zeros_like(inn)
        sel = {'all_pressure': np.ones_like(inn), 'interior': inn, 'exterior': ~inn,
               'near_1_1p3': ~inn & (S < 1.3), 'shell_1p3_2': (S >= 1.3) & (S < 2), 'shell_2_5': (S >= 2) & (S <= 5),
               'cut_exterior': ~inn & cut, 'noncut_exterior': ~inn & (not cut), 'retained': ~exc, 'excluded': exc}
        if not (np.isfinite(div).all() and (W > 0).all()): raise ValueError('nonfinite native divergence')
        for k, m in sel.items():
            if not m.any(): continue
            a = acc[k]; a[0] += int(m.sum()); a[1] += W[m].sum(); a[2] += (W[m] * div[m] ** 2).sum()
            a[3] = max(a[3], np.abs(div[m]).max()); a[4] += (dim[m] ** 2).sum()
    if abs(acc['all_pressure'][1] - 1.25e-4) > 1e-13: raise ValueError('domain volume mismatch %r' % acc['all_pressure'][1])
    rows = []
    for k in NAMES:
        if excluded_rule != 'interior' and k in ('retained', 'excluded'): continue
        c, m, s2, mx, wd = acc[k]
        rows.append(dict(region=k, npoints=c, volume_per_radian=m, Rc_discrete_RMS=np.sqrt(s2 / m) if c else '',
                         Rc_discrete_Linf=mx if c else '', weak_Du_L2=np.sqrt(wd) if c else ''))
    return rows

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('field', type=Path); p.add_argument('--out', type=Path, required=True)
    p.add_argument('--excluded', choices=['interior', 'none'], default='interior',
                   help="'interior' for no-pressure-cage decks (excluded = strict interior); 'none' for Pin decks")
    a = p.parse_args()
    f = Field(a.field, velocity_scale=1.)
    rows = native_rc(f, a.excluded)
    a.out.parent.mkdir(parents=True, exist_ok=True)
    with a.out.open('w') as fp:
        w = csv.DictWriter(fp, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
    print('NATIVE_RC', a.field, 'step', f.h['step'], 'time', f.h['t'])
if __name__ == '__main__': main()
