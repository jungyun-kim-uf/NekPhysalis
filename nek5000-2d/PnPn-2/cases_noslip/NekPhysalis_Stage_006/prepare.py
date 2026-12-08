#!/usr/bin/env python3
import argparse,hashlib,json,shutil,subprocess,re
from pathlib import Path
from generate import source,once,MAPS,patch_core
HERE=Path(__file__).resolve().parent
COMMIT='238b947e15d144fbf0eae413d97a657f36bcdbcc'
ROOT='nek5000-2d/PnPn-2/verification/U20_spectral_convergence/P12'
BASELINE='nek5000-2d/PnPn-2/verification/postprocessing/NekPhysalis_baseline_verification.py'
# Short stability branch is 4x smaller dt with equal physical relaxation time.
CASES=[(5,'rigid_native_core',2e-5,1000),(6,'new_native_core',2e-5,1000),(8,'new_native_core',1e-5,2000),(12,'extension_native_control',1e-5,500),(12,'extension_native_core',1e-5,500)]
DEGREES=[3,5,6,8,10,12,14,16,18,20,22,24]
def ranks_for(P):
 if P not in DEGREES:raise ValueError(P)
 return 32 if P<=10 else 64
def sha(p):return hashlib.sha256(p.read_bytes()).hexdigest()
def git(repo,*args):return subprocess.check_output(['git','-C',str(repo),*args])
def check_core(core):
 missing=[]
 for line in (HERE/'core_expected.sha256').read_text().splitlines():
  h,n=line.split('  ',1);p=core/n
  if not p.is_file() or sha(p)!=h:missing.append(n)
 if missing:raise SystemExit('Core mismatch vs executed Stage002; no submission:\n'+'\n'.join(missing))
def make_case(c,P,kind,dt,steps,deck):
 c.mkdir(); ranks=ranks_for(P); beta=None if dt==2e-5 else -__import__('math').expm1(__import__('math').log1p(-.01)*dt/2e-5)
 for n,data in deck.items():(c/n).write_bytes(data)
 (c/'makenek').chmod(0o755);shutil.copy2(HERE/'STAGE12',c/'STAGE12');sl=(HERE/'probe.slurm').read_text().replace('NP005_probe','NP006_probe').replace('--ntasks=32',f'--ntasks={ranks}').replace('--ntasks-per-node=32',f'--ntasks-per-node={ranks}').replace('-n 32',f'-n {ranks}').replace('-np 32',f'-np {ranks}').replace('EXPECTED_RANKS=32',f'EXPECTED_RANKS={ranks}');(c/'probe.slurm').write_text(sl)
 s=(HERE/'SIZE_template').read_text();s=once(s,'parameter (lx1=13)',f'parameter (lx1={P+1})');s=once(s,'parameter (lxd=26)',f'parameter (lxd={2*(P+1)})');s=s.replace('P=12',f'P={P}');s=once(s,'parameter (lpmin=32)',f'parameter (lpmin={ranks})');(c/'SIZE').write_text(s)
 s=(HERE/'set.par').read_text();s=once(s,'dt = 2.0e-5',f'dt = {dt:.8e}');s=once(s,'numSteps = 1000',f'numSteps = {steps}');s=once(s,'writeInterval = 250',f'writeInterval = {steps//4}');(c/'set.par').write_text(s)
 (c/'set.usr').write_text(source(P,kind,beta));(c/'CASE_META.json').write_text(json.dumps(dict(P=P,kind=kind,base=COMMIT,ranks=ranks,h_a=1,HN=3,GL=48,q_a=1.14,cages='S1/S1',dt=dt,numSteps=steps,writeInterval=steps//4,beta=.01 if beta is None else beta,final_time=steps*dt,map=MAPS.get(P) if kind.startswith('new_') else kind.split('_')[0],sampling=kind.split('_')[1],pressure_core=kind.split('_')[2],scope='same-P deep pressure lift comparison; phase audit; not spectral convergence'),indent=2))
def main():
 a=argparse.ArgumentParser();a.add_argument('--repo',type=Path,required=True);a.add_argument('--core',type=Path,required=True);a=a.parse_args();repo=a.repo.resolve();core=a.core.resolve();out=HERE/'probes';
 if out.exists():raise SystemExit('probes exists; no overwrite')
 check_core(core)
 orig=git(repo,'show',COMMIT+':'+ROOT+'/set.usr');assert orig==(HERE/'u20_original.usr').read_bytes(),'U20 source mismatch'
 # The archive contains actual Stage002 set.usr and case-local STAGE12.
 assert sha(HERE/'stage002_extension.usr')=='c3d7ab6dcb0f6897d2084503a90451bf9fcb1a7065b8a96d7c1f0de25336c695'
 assert sha(HERE/'STAGE12')=='4e963705f2ab48ddb194ae6f9a2d801b99b06a23132cc8dae6c02b944a5d8d5f'
 deck={n:git(repo,'show',COMMIT+':'+ROOT+'/'+n) for n in ['set.box','set.re2','set.ma2','makenek']}
 assert hashlib.sha256(deck['set.re2']).hexdigest()=='9f0d05928f054d42419a11a98a5fcf46e8417fca889488661bed3feabb323603';assert hashlib.sha256(deck['set.ma2']).hexdigest()=='7a1e3989cbcc6a6f3f21e28c27e615fb9d9120195b2b63c30fda7cb6970d06de'
 (HERE/'verified_baseline.py').write_bytes(git(repo,'show',COMMIT+':'+BASELINE));out.mkdir();shutil.copytree(core,out/'ACTIVE_CORE_BK/core',symlinks=False);check_core(out/'ACTIVE_CORE_BK/core');(out/'core_patch.diff').write_text(patch_core(out/'ACTIVE_CORE_BK/core'));(out/'core_source.txt').write_text(str(core)+'\n'+COMMIT+'\n')
 for P,kind,dt,steps in CASES:make_case(out/f'P{P:02d}_{kind}',P,kind,dt,steps,deck)
 (out/'INPUT_SHA256SUMS.txt').write_text(''.join(f'{sha(p)}  {p.relative_to(out)}\n' for p in sorted(out.rglob('*')) if p.is_file() and p.name!='INPUT_SHA256SUMS.txt'))
 print('Prepared Stage006 cases; verified original core then instrumented copied induct.f and planx.f')
if __name__=='__main__':main()
