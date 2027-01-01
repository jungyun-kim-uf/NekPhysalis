#!/usr/bin/env python3
"""Surface RMS history (En, Et, max) at every saved set0 field of one case; same surface() as the packages.
usage: python3 surf_hist.py <case_dir> [name]  -> <name>_surface_history.csv"""
import sys, json, csv
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from field_tools import Field, header, surface
c = Path(sys.argv[1]); name = sys.argv[2] if len(sys.argv) > 2 else c.name
meta = json.loads((c / 'CASE_META.json').read_text()); rows = []; geo = None
for q in sorted(c.glob('set0.f[0-9][0-9][0-9][0-9][0-9]'), key=lambda q: header(q)['step']):
    f = Field(q, geometry=geo, velocity_scale=1.); geo = f; f.make_cart(int(meta['Nx']), int(meta['Nr']))
    rows.append(dict(case=name, field=q.name, step=f.h['step'], time=f.h['t'], **surface(f, 1024))); print(q.name, f.h['t'], rows[-1]['En_rms'])
with open(f'{name}_surface_history.csv', 'w', newline='') as fp:
    w = csv.DictWriter(fp, fieldnames=rows[0].keys()); w.writeheader(); w.writerows(rows)
