#!/usr/bin/env python3
"""Offline generator test with synthetic pinned Git responses, not a Nek build."""
import ast, importlib.util, sys, tempfile, shutil, json, hashlib
from pathlib import Path
src=Path(sys.argv[1]).resolve() if len(sys.argv)>1 else Path(__file__).resolve().parent.parent
addon=Path(__file__).resolve().parent
sys.path.insert(0,str(src))
spec=importlib.util.spec_from_file_location('lowp',addon/'prepare_lowP.py');m=importlib.util.module_from_spec(spec);spec.loader.exec_module(m)
source=next(ast.literal_eval(n.value) for n in ast.parse((src/'test_patch.py').read_text()).body if isinstance(n,ast.Assign) and any(isinstance(t,ast.Name) and t.id=='SOURCE' for t in n.targets))
size='      parameter (lpmin=64)\n      parameter (lx1=13)\n      parameter (lxd=26)\n      parameter (lx2=lx1-2)\n'
par='numSteps = 40000\nwriteInterval = 10000\ndt = 2.0e-5\n'
with tempfile.TemporaryDirectory() as tmp:
    r=Path(tmp);m.ROOT=r;pr=r/'probes';old=pr/'P12_extension';old.mkdir(parents=True);core=pr/'ACTIVE_CORE_BK/core';core.mkdir(parents=True)
    shutil.copy2(src/'np002_interior.f',r/'np002_interior.f');(old/'set.usr').write_text(m.patch(source,(r/'np002_interior.f').read_text()));(old/'set.par').write_text(par.replace('40000','1000').replace('10000','250'))
    (old/'STAGE12').write_text('test header');(old/'probe.slurm').write_text('test script');(old/'CASE_META.json').write_text(json.dumps({'P':12,'kind':'extension','dt':2e-5,'numSteps':1000,'ranks':32}))
    (r/'verified_baseline.py').write_text('test module')
    data={'set.usr':source.encode(),'SIZE':size.encode(),'set.par':par.encode(),'NekPhysalis_baseline_verification.py':b'test module'}
    for n in ('set.box','set.re2','set.ma2','makenek'): data[n]=n.encode();(old/n).write_bytes(data[n])
    for i in range(90):(core/f'file{i}').write_text(str(i))
    paths=list(core.iterdir())+[old/'STAGE12'];(pr/'INPUT_SHA256SUMS.txt').write_text(''.join(f'{m.sha(p)}  {p.relative_to(pr)}\n' for p in paths))
    m.git=lambda repo,*args:data[args[-1].split('/')[-1]]
    sys.argv=['prepare_lowP.py','--repo',str(r)];m.main()
    for P in m.ORDERS:
        c=pr/f'P{P:02d}_extension';assert (c/'set.usr').read_bytes()==(old/'set.usr').read_bytes();assert (c/'STAGE12').read_bytes()==(old/'STAGE12').read_bytes();assert (c/'set.par').read_bytes()==(old/'set.par').read_bytes();assert f'parameter (lx1={P+1})' in (c/'SIZE').read_text();assert f'parameter (lxd={2*(P+1)})' in (c/'SIZE').read_text();assert json.loads((c/'CASE_META.json').read_text())['P']==P
    for l in (pr/'LOWP_INPUT_SHA256SUMS.txt').read_text().splitlines():
        h,p=l.split('  ',1);assert m.sha(pr/p)==h
    try:m.main()
    except SystemExit as e:assert 'refusing overwrite' in str(e)
    else:raise AssertionError('duplicate generation allowed')
print('Five-case generation, common source/parameters, SIZE dimensions, manifest and overwrite guard: PASS (synthetic Git fixture)')
