#!/usr/bin/env python3
"""Read-only pinned source reconstruction; no Git mutation. Require actual full U20 core.
No generated mesh or physics modifications other than the interior target extension.
"""
import argparse, subprocess, shutil, re, json, hashlib
from pathlib import Path
COMMIT='238b947e15d144fbf0eae413d97a657f36bcdbcc'
ROOT='nek5000-2d/PnPn-2/verification/U20_spectral_convergence/P12'
CORE=ROOT+'/.nek_uniformmesh/core'
CASES=[(12,'rigid'),(12,'extension'),(16,'rigid'),(16,'extension')]
def git(repo,*args):return subprocess.check_output(['git','-C',str(repo),*args])
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def once(s,a,b):
    if s.count(a)!=1:raise ValueError(f'expected exactly one patch anchor, got {s.count(a)}: {a}')
    return s.replace(a,b)
def patch(s,extension):
    # Anchor only in the active Uout routine, never in the legacy variants.
    match=re.search(r'^      subroutine s35bd_direct_exterior_velocity_cage\s*$',s,re.M)
    if not match:raise ValueError('active direct cage routine missing')
    start=match.start();end=s.index('\n      end\n',start)+len('\n      end\n');t=s[start:end]
    t=once(t,'      real bd_ux,bd_uy,bd_uz,bd_rho,bd_nu,bd_cut','''      real bd_ux,bd_uy,bd_uz,bd_rho,bd_nu,bd_cut
      real np002_p8(8),np002_f8(8),np002_pr8(8),np002_fr8(8)
      common /s35ad_lamb8/ np002_p8,np002_f8,
     $ np002_pr8,np002_fr8''')
    t=once(t,'         if (mask_cage_u(i,j,k,e).ne.1) cycle','''         if (mask_cage_u(i,j,k,e).ne.1 .and.
     $       mask_inside_u(i,j,k,e).ne.1) cycle''')
    t=once(t,'''         call s35ad_axisym8_vel(bd_rx,bd_ry,bd_rz,bd_rr,
     $      phys_a,bd_nu,bd_ux,bd_uy,bd_uz)''','''         if (mask_inside_u(i,j,k,e).eq.1) then
            call np002_interior(bd_rz,bd_rx,phys_a,bd_nu,
     $         np002_p8,np002_f8,bd_uz,bd_ux)
            bd_uy=0.0
         else
            call s35ad_axisym8_vel(bd_rx,bd_ry,bd_rz,bd_rr,
     $         phys_a,bd_nu,bd_ux,bd_uy,bd_uz)
         endif''')
    assert max(map(len,t.splitlines()))<=72 or all(len(x)<=72 for x in t.splitlines() if not x.startswith(('c','C','!')))
    return s[:start]+t+s[end:]+'\n'+extension

def main():
    ap=argparse.ArgumentParser();ap.add_argument('--repo',type=Path,required=True);ap.add_argument('--u20-root',type=Path,required=True);ap.add_argument('--core',type=Path);a=ap.parse_args();repo=a.repo.resolve();u20=a.u20_root.resolve();out=Path('probes');
    if out.exists():raise SystemExit('probes exists; use fresh directory; no overwrite')
    if a.core: core=a.core.resolve()
    else:
        hits=list(u20.glob('P12*/.nek_uniformmesh/core'))
        if len(hits)==1:core=hits[0]
        elif (u20/'ACTIVE_CORE_BK/core').is_dir():core=u20/'ACTIVE_CORE_BK/core'
        else:raise SystemExit('Provide --core path to original full U20 private core (not arbitrary Nek master)')
    if not all((core/f).is_file() for f in ['SIZE.inc','TOTAL','INPUT','SOLN','induct.f','navier1.f','byte.c']):raise SystemExit(f'Incomplete actual private core: {core}')
    # Verify every tracked core blob against the exact pinned commit. GitHub omits
    # extensionless headers and C sources; retain full original core and manifest.
    manifest=git(repo,'ls-tree','-r',COMMIT,CORE).decode().splitlines();assert len(manifest)>=80
    bad=[]
    for line in manifest:
        meta,path=line.split('\t');mode,typ,blob=meta.split();p=core/path[len(CORE)+1:]
        if not p.is_file() or git(repo,'hash-object',str(p)).decode().strip()!=blob:bad.append(str(p))
    if bad:raise SystemExit('Pinned private-core mismatch; no job submitted:\n'+'\n'.join(bad))
    out.mkdir();(out/'core_source.txt').write_text(str(core)+'\n'+COMMIT+'\n');shutil.copytree(core,out/'ACTIVE_CORE_BK/core',symlinks=False)
    extension=Path('np002_interior.f').read_text();src=git(repo,'show',COMMIT+':'+ROOT+'/set.usr').decode()
    for P,kind in CASES:
        c=out/f'P{P:02d}_{kind}';c.mkdir()
        for f in ['SIZE','set.par','set.box','set.re2','set.ma2','makenek']:(c/f).write_bytes(git(repo,'show',COMMIT+':'+ROOT+'/'+f))
        header = u20/'P12_U6400_HN3_GL048_S1S1_Q1140_64MPI'/'STAGE12'
        shutil.copy2(header, c/'STAGE12')
        s=(c/'SIZE').read_text();s=once(s,'parameter (lpmin=64)','parameter (lpmin=32)');s=once(s,'parameter (lx1=13)',f'parameter (lx1={P+1})');s=once(s,'parameter (lxd=26)',f'parameter (lxd={2*(P+1)})');s=s.replace('P=12',f'P={P}');(c/'SIZE').write_text(s)
        s=(c/'set.par').read_text();s=once(s,'numSteps = 40000','numSteps = 1000');s=once(s,'writeInterval = 10000','writeInterval = 250');(c/'set.par').write_text(s)
        (c/'set.usr').write_text(patch(src,extension) if kind=='extension' else src)
        (c/'CASE_META.json').write_text(json.dumps({'P':P,'kind':kind,'base':COMMIT,'source':ROOT,'h_a':1,'HN':3,'GL':48,'q_a':1.14,'cages':'Uout-S1/Pin-S1','ranks':32,'dt':2e-5,'numSteps':1000,'writeInterval':250,'extension':'jet6,k1 live Lamb minimum interior energy' if kind=='extension' else 'rigid U20','scope':'cold-start feasibility probe, not converged CFD or independent BF validation'},indent=2))
        shutil.copy2('probe.slurm',c/'probe.slurm');(c/'makenek').chmod(0o755)
    with (out/'INPUT_SHA256SUMS.txt').open('w') as f:
        for p in sorted(out.rglob('*')):
            if p.is_file() and p.name!='INPUT_SHA256SUMS.txt':f.write(f'{sha(p)}  {p.relative_to(out)}\n')
    print('Prepared',len(CASES),'cases, all tracked private core blobs verified')
if __name__=='__main__':main()
