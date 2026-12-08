#!/usr/bin/env python3
"""Extend existing Stage002 without changing its running cases or original U20."""
import argparse, hashlib, json, re, shutil, sys, tempfile
from pathlib import Path
HERE=Path(__file__).resolve().parent
ROOT=HERE.parent
sys.path.insert(0,str(ROOT))
from prepare_probes import COMMIT, ROOT as SOURCE_ROOT, CORE, git, once, patch
ORDERS=(3,5,6,8,10)
KERNEL_SHA='1e69c8af941987265649a1e7a067f9e1beba4ddcca7f09a3e1884030b0ca2173'
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def new_size(s,p):
    s=once(s,'parameter (lpmin=64)','parameter (lpmin=32)')
    s=once(s,'parameter (lx1=13)',f'parameter (lx1={p+1})')
    s=once(s,'parameter (lxd=26)',f'parameter (lxd={2*(p+1)})')
    return s.replace('P=12',f'P={p}')
def main():
    ap=argparse.ArgumentParser();ap.add_argument('--repo',required=True,type=Path);a=ap.parse_args()
    repo=a.repo.resolve(); probes=ROOT/'probes'; old=probes/'P12_extension'; core=probes/'ACTIVE_CORE_BK/core'
    if not old.is_dir() or not core.is_dir(): raise SystemExit('Existing Stage002 P12_extension and verified shared core required')
    if any((probes/f'P{p:02d}_extension').exists() for p in ORDERS): raise SystemExit('Low-P case already exists; refusing overwrite. Use submit_lowP.sh --existing only before submission.')
    manifest=probes/'INPUT_SHA256SUMS.txt'
    if not manifest.is_file(): raise SystemExit('Missing original Stage002 input manifest')
    core_n=0; header_ok=False
    for line in manifest.read_text().splitlines():
        digest,rel=line.split('  ',1)
        if rel.startswith('ACTIVE_CORE_BK/core/') or rel=='P12_extension/STAGE12':
            p=probes/rel
            if not p.is_file() or sha(p)!=digest: raise SystemExit(f'Original shared input mismatch: {p}')
            if rel.startswith('ACTIVE_CORE_BK/core/'): core_n+=1
            else: header_ok=True
    if core_n<80: raise SystemExit('Original core manifest incomplete')
    if not header_ok: raise SystemExit('STAGE12 not recorded in original manifest; stop and inspect')
    kernel=ROOT/'np002_interior.f'
    if sha(kernel)!=KERNEL_SHA: raise SystemExit('Continuation kernel mismatch')
    source=git(repo,'show',COMMIT+':'+SOURCE_ROOT+'/set.usr').decode()
    expected=patch(source,kernel.read_text())
    if (old/'set.usr').read_text()!=expected: raise SystemExit('Running P12 extension source does not match pinned Stage002 patch')
    size=git(repo,'show',COMMIT+':'+SOURCE_ROOT+'/SIZE').decode()
    par=git(repo,'show',COMMIT+':'+SOURCE_ROOT+'/set.par').decode()
    par=once(par,'numSteps = 40000','numSteps = 1000');par=once(par,'writeInterval = 10000','writeInterval = 250')
    if (old/'set.par').read_text()!=par: raise SystemExit('P12 extension parameter mismatch')
    # Use same exact P12 input mesh, build script, kernel, case-local STAGE12 and Slurm script.
    binary={n:git(repo,'show',COMMIT+':'+SOURCE_ROOT+'/'+n) for n in ['set.box','set.re2','set.ma2','makenek']}
    for n,data in binary.items():
        if (old/n).read_bytes()!=data: raise SystemExit(f'P12 input mismatch: {n}')
    baseline=ROOT/'verified_baseline.py'
    bp='nek5000-2d/PnPn-2/verification/postprocessing/NekPhysalis_baseline_verification.py'
    if baseline.read_bytes()!=git(repo,'show',COMMIT+':'+bp): raise SystemExit('Postprocessing source mismatch')
    with tempfile.TemporaryDirectory(prefix='.lowP_prepare_',dir=probes) as tmp:
        temp=Path(tmp); lines=[]
        for P in ORDERS:
            c=temp/f'P{P:02d}_extension';c.mkdir()
            for n,data in binary.items(): (c/n).write_bytes(data)
            (c/'makenek').chmod(0o755)
            (c/'SIZE').write_text(new_size(size,P));(c/'set.par').write_text(par);(c/'set.usr').write_text(expected)
            for n in ['STAGE12','probe.slurm']: shutil.copy2(old/n,c/n)
            meta=json.loads((old/'CASE_META.json').read_text());meta['P']=P;meta['scope']='Stage002 low-P cold-start feasibility probe; not independent BF validation';meta['same_kernel_as']='P12_extension';(c/'CASE_META.json').write_text(json.dumps(meta,indent=2)+'\n')
            for f in sorted(c.iterdir()): lines.append(f'{sha(f)}  {c.name}/{f.name}\n')
        # All checks and generation finished before publishing cases.
        for P in ORDERS:
            name=f'P{P:02d}_extension';(temp/name).rename(probes/name)
        (probes/'LOWP_INPUT_SHA256SUMS.txt').write_text(''.join(lines))
    print(f'Prepared five Stage002 low-P cases; verified {core_n} original core files and case-local STAGE12.')
if __name__=='__main__':main()
