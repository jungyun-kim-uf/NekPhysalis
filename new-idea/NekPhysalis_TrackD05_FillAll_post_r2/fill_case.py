#!/usr/bin/env python3
"""Fill-all postprocess for ONE finished TrackD05 case directory (read-only on the case).

Computes from the saved t=1 field set0.f0000N and the two native diagnostic
fields dtaset0.f* (steps N-2, N-1):
  surface.csv            En/Et RMS & max, Qnet, Qabs (same surface() as the packages)
  regional_residuals.csv strong corrected GL/GJ div + momentum, BDF2, t=1 (same code as postprocess.py --strong-residual)
  gll_momentum.csv       strong momentum at native GLL/GLJ nodes, BDF2 (same code as postprocess_gll.py)
  native_divergence.csv  native PN/PN-2 OPDIV*BM2INV (native_rc.py; reproduces the in-run Nek audit)
Writes only into --out.  Native momentum Rm is NOT computable post hoc
(EXT3 convective history needs step N-3, which is not saved).
"""
import argparse, json, csv, re, sys, time
from pathlib import Path
import numpy as np
HERE = Path(__file__).resolve().parent
sys.path.insert(0, str(HERE))
from field_tools import Field, header, surface, volume_grid, surface_traction, roots_legendre, RHO, U, A, MU
from corrected_momentum import common_momentum
from native_rc import native_rc
from gll_momentum import compute as gll_compute

REGIONS = {'near_1_1p3': (1., 1.3), 'shell_1p3_2': (1.3, 2.), 'shell_2_5': (2., 5.)}

def wcsv(p, rows):
    keys = []
    for r in rows:
        keys += [k for k in r if k not in keys]
    with p.open('w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=keys); w.writeheader(); w.writerows(rows)

def par_dt(case):
    m = re.search(r'^\s*dt\s*=\s*([0-9.eE+-]+)', (case / 'set.par').read_text(), re.M)
    return float(m.group(1))

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('case', type=Path); p.add_argument('--out', type=Path, required=True)
    p.add_argument('--name', help='case name (default: directory name)')
    p.add_argument('--annulus-n', type=int, default=96); p.add_argument('--theta-n', type=int, default=128)
    p.add_argument('--surface-n', type=int, default=1024)
    p.add_argument('--smoke-test', action='store_true', help='local test only: accept a final field not at t=1 and take dt from set.par')
    p.add_argument('--skip', action='append', default=[], choices=['strong', 'gll', 'rc', 'surface'])
    a = p.parse_args(); c = a.case.resolve(); name = a.name or c.name
    out = a.out.resolve(); out.mkdir(parents=True, exist_ok=True); t0 = time.time()
    meta = json.loads((c / 'CASE_META.json').read_text())
    sets = sorted(((header(q)['step'], q) for q in c.glob('set0.f[0-9][0-9][0-9][0-9][0-9]')))
    step, final = sets[-1]
    hf = header(final)
    if abs(hf['t'] - 1.0) > 1e-8 and not a.smoke_test: raise SystemExit(f'{name}: final field {final.name} is t={hf["t"]}, not t=1')
    dtas = {header(q)['step']: q for q in c.glob('dtaset0.f[0-9][0-9][0-9][0-9][0-9]')}
    if step - 2 not in dtas or step - 1 not in dtas:
        raise SystemExit(f'{name}: dtaset fields for steps {step-2},{step-1} not found (have {sorted(dtas)})')
    dt = par_dt(c) if a.smoke_test else float(meta.get('dt') or par_dt(c))
    if abs(dt - par_dt(c)) > 1e-15: raise SystemExit(f'{name}: dt mismatch CASE_META {dt} vs set.par {par_dt(c)}')
    Nx, Nr = int(meta['Nx']), int(meta['Nr'])
    f = Field(final, velocity_scale=1.); f.make_cart(Nx, Nr)
    f2 = Field(dtas[step - 2], geometry=f, velocity_scale=1.); f2.make_cart(Nx, Nr)
    f1 = Field(dtas[step - 1], geometry=f, velocity_scale=1.); f1.make_cart(Nx, Nr)
    assert f1.n == f2.n == f.n and np.allclose(f1.xy, f.xy, rtol=0, atol=1e-12) and np.allclose(f2.xy, f.xy, rtol=0, atol=1e-12)
    pc = str(meta.get('pressure_cage', False)).lower() == 'true' or 'case_e' in json.dumps(meta).lower() or name.endswith('_E')
    label = dict(case=name, source_dir=str(c), field=final.name, step=step, time=hf['t'], dt=dt, P=f.n - 1,
                 h_over_a=meta.get('h_over_a'), variation=meta.get('variation', meta.get('method', '')))
    info = dict(label, pressure_cage_or_E=pc, dta_fields=[dtas[step - 2].name, dtas[step - 1].name])
    if 'surface' not in a.skip:
        x, w = roots_legendre(a.surface_n); p0, v, tau = surface_traction(f, x); pmean = np.average(p0, weights=w); rea = RHO * U * A / MU
        cp = float(-4 * np.dot(w, (p0 - pmean) * x)); cv = float(4 / rea * np.dot(w, v * x - tau * np.sqrt(1 - x * x)))
        wcsv(out / 'surface.csv', [dict(label, **surface(f, a.surface_n), Cd_raw_surface_pressure=cp, Cd_raw_surface_viscous=cv, Cd_raw_surface_total=cp + cv)])
    if 'rc' not in a.skip:
        wcsv(out / 'native_divergence.csv', [dict(label, **r) for r in native_rc(f, 'none' if pc else 'interior')])
    if 'strong' not in a.skip:
        rows = []
        for reg, (lo, hi) in REGIONS.items():
            z, r, w = volume_grid(lo, hi, a.annulus_n, a.theta_n)
            rows.append(dict(label, region=reg, residual_kind='corrected_GL_GJ_strong_BDF2',
                             **common_momentum(f, z, r, w, older=(f1, f2, dt))))
        wcsv(out / 'regional_residuals.csv', rows)
    if 'gll' not in a.skip:
        wcsv(out / 'gll_momentum.csv', [dict(label, **s) for s in gll_compute(f, f1, f2, dt)])
    info['seconds'] = round(time.time() - t0, 1)
    (out / 'FILL_COMPLETE.json').write_text(json.dumps(info, indent=1))
    print('FILL_COMPLETE', name, info['seconds'], 's', flush=True)

if __name__ == '__main__': main()
