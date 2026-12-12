#!/usr/bin/env python3
"""Materialize reference decks and the exact A03 Git core, read-only repository access."""
import argparse,csv,hashlib,io,json,os,shutil,subprocess,tarfile,tempfile
from pathlib import Path
ROOT=Path(__file__).resolve().parent
REF='f61d44831a84ef06d1489ec9ef0f6b29122b2436'
CORE='nek5000-2d/PnPn-2/verification/Baseline/A03_CONSISTENT/ACTIVE_CORE_BK/core'
TREE='d714ef4b7903f39766c01fa5172ba90a31185f71'
HELP='nek5000-2d/2d-pnpn2-a03/Nekphysalis_stage01_h-refinement/h1.00_U06400/'
HELP_HASH={'prepare_mesh.sh':'a468304efea9c432da935a547316f9fd90281744','makenek':'b68f4d671d59ca667ce8939e371f15f37b09d28b'}
def sha(b):return hashlib.sha256(b).hexdigest()
def blob(b):return hashlib.sha1(b'blob '+str(len(b)).encode()+b'\0'+b).hexdigest()
def manifest(d,files,out):out.write_text(''.join(f'{sha((d/f).read_bytes())}  {f}\n' for f in sorted(files)))
def main():
 p=argparse.ArgumentParser();p.add_argument('--repo',default='/blue/bala1s/jungyun.kim/NekPhysalis_GitHub');a=p.parse_args();repo=Path(a.repo).resolve()
 def git(*args):return subprocess.check_output(['git','-C',str(repo),*args])
 subprocess.run(['sha256sum','-c','PACKAGE_SHA256SUMS.txt'],cwd=ROOT,check=True,stdout=subprocess.DEVNULL)
 assert git('rev-parse',REF+':'+CORE).decode().strip()==TREE,'A03 core mismatch'
 assert blob(git('show',REF+':'+HELP+'set.usr'))=='f07f52893879c01d2126999a8fcf616d1209bfcd','reference source mismatch'
 rows=list(csv.DictReader((ROOT/'cases.csv').open())); assert len(rows)==11
 if any((ROOT/x).exists() for x in ['ACTIVE_CORE_BK','PREPARED.json']):raise SystemExit('Already prepared; use fresh extraction')
 for r in rows:
  d=ROOT/r['case']; assert not any((d/x).exists() for x in ['RUN_STARTED','RUN_COMPLETE.json','INPUT_SHA256SUMS.txt']) and not list(d.glob('set0.f*')),f'Existing files in {d}'
 helper={n:git('show',REF+':'+HELP+n) for n in HELP_HASH}
 for n,b in helper.items():assert blob(b)==HELP_HASH[n],n
 with tempfile.TemporaryDirectory(dir=ROOT,prefix='.prepare-') as tmp:
  t=Path(tmp); c=t/'ACTIVE_CORE_BK/core';c.mkdir(parents=True)
  with tarfile.open(fileobj=io.BytesIO(git('archive','--format=tar',REF+':'+CORE))) as arc:
   for m in arc.getmembers():
    q=Path(m.name);assert not q.is_absolute() and '..' not in q.parts and (m.isfile() or m.isdir()),m.name
   arc.extractall(c)
  fs=[]
  for entry in git('ls-tree','-r','-z',REF+':'+CORE).split(b'\0'):
   if not entry:continue
   h,n=entry.split(b'\t',1);mode,kind,digest=h.decode().split();n=n.decode();f=c/n
   assert kind=='blob' and mode in ('100644','100755') and blob(f.read_bytes())==digest,n
   assert not f.read_bytes().startswith(b'version https://git-lfs.github.com/spec/v1'),n
   assert bool(f.stat().st_mode&0o111)==(mode=='100755'),n
   fs.append('core/'+n)
  manifest(c.parent,fs,c.parent/'SHA256SUMS.txt')
  for r in rows:
   name=r['case'];d=t/name;d.mkdir();original=ROOT/name;meta=json.loads((original/'CASE_META.json').read_text());src=(original/'set.usr').read_bytes();assert sha(src)==meta['generated_usr_sha256'],name
   for n,b in helper.items():(d/n).write_bytes(b);(d/n).chmod(0o755)
   fs2=['SIZE','STAGE12','set.box','set.par','set.slurm','CASE_META.json','set.usr']; allhash={n:sha((original/n).read_bytes()) for n in fs2};allhash.update({n:sha((d/n).read_bytes()) for n in list(helper)})
   (d/'INPUT_SHA256SUMS.txt').write_text(''.join(f'{v}  {n}\n' for n,v in sorted(allhash.items())))
  shutil.move(str(c.parent),str(ROOT/'ACTIVE_CORE_BK'))
  for r in rows:
   for f in (t/r['case']).iterdir():shutil.move(str(f),str(ROOT/r['case']/f.name))
 (ROOT/'PREPARED.json').write_text(json.dumps({'core_tree':TREE,'commit':REF,'cases':11,'default32':11},indent=2)+'\n');print('Prepared 11 cases; exact A03 core verified; no CFD executed.')
if __name__=='__main__':main()
