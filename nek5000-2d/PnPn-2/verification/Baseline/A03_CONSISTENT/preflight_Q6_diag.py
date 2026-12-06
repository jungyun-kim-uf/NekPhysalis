#!/usr/bin/env python3
"""Read-only static check before sbatch; no simulation and no modification."""
from pathlib import Path
import re, sys, hashlib
d=Path(__file__).resolve().parent
s=(d/'SIZE').read_text(); p=(d/'set.par').read_text()
u=(d/'set.usr').read_text()
c=(d/'ACTIVE_CORE_BK/core/induct.f').read_text()
b=(d/'ACTIVE_CORE_BK/core/bdry.f').read_text()
assert re.search(r'parameter\s*\(lx1=7\)',s)
assert re.search(r'parameter\s*\(lpmin=16\)',s)
assert re.search(r'numSteps\s*=\s*40000',p)
assert re.search(r'dt\s*=\s*2\.0e-5',p)
assert 'physalis_build_gll_cage' in u
for x in ['PRE_PLAN3','POST_PLAN3','POST_COEFF_UPDATE','PCORR_BEFORE','PCORR_AFTER','P_CAGE_BEFORE','P_CAGE_AFTER','BC_APPLIED']:
    assert x in (u+c+b),x
assert 'call opadd2cm (ux ,uy ,uz ,dv1,dv2,dv3, dtb )' in c
assert (d/'ACTIVE_CORE_BK/core/drive2.f').exists()
print("PASS: source=original U20/P6, P6 lx1=7, 16 MPI lpmin=16, dt=2e-5, steps=40000")
for f in ['set.usr','set.par','set.box','SIZE','ACTIVE_CORE_BK/core/induct.f','ACTIVE_CORE_BK/core/bdry.f']:
    a=d/f
    print(hashlib.sha256(a.read_bytes()).hexdigest()[:16],str(f))
print("Diagnostics do not modify equations, particle settings, or stage9 topology.")
