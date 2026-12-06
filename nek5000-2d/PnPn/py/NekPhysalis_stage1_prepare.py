#!/usr/bin/env python3
"""Stage 1 experimental PNPN-2 projection matrix; run on HPC with Python 3.
Clones the existing Q6 diagnostic case into the separate Stage 1 directory.
Python prepares cases only; the copied Slurm launcher compiles/runs Nek.
"""
import argparse, hashlib, json, re, shutil, subprocess, difflib
from pathlib import Path

VARIANTS = {"A00_BASE": (), "A01_CORRECTION_ONLY": (1,),
            "A02_SCHUR_ONLY": (0,), "A03_CONSISTENT": (0,1)}
SBATCH = """#SBATCH --account=ccmt
#SBATCH --qos=ccmt
#SBATCH --nodes=1
#SBATCH --ntasks=8
#SBATCH --ntasks-per-node=8
#SBATCH --time=24:00:00
#SBATCH --output=Q6_diag_%j.out
#SBATCH --error=Q6_diag_%j.err"""
def replace_once(text, pattern, replacement):
    text,n=re.subn(pattern,replacement,text,flags=re.M|re.I)
    if n!=1: raise ValueError(f"Expected one match, got {n}: {pattern}")
    return text

def patch_nav(text,kinds):
    if not kinds: return text
    condition = ".true." if len(kinds)==2 else f"zbi_kind.eq.{kinds[0]}"
    return replace_once(text,r"^[ \t]*if \(stage9_cage_mode\.ne\.22\) return[ \t]*$",
        "      if (stage9_cage_mode.ne.22) then\n"
        "         if (stage9_cage_mode.ne.1008) return\n"
        f"         if (.not.({condition})) return\n"
        "      endif")

AUDIT = """
c     Stage1 diagnostic: weak discrete divergence, not pointwise div.
      subroutine s1_divaudit(tag,u,v,w)
      include 'SIZE'
      include 'TOTAL'
      character*(*) tag
      real u(lx1,ly1,lz1,lelv),v(lx1,ly1,lz1,lelv)
      real w(lx1,ly1,lz1,lelv)
      real d(lx2,ly2,lz2,lelv)
      real ss,sp,sf,qq
      integer mask_inside_p(lx2,ly2,lz2,lelv)
      integer mask_cage_p(lx2,ly2,lz2,lelv)
      common /physalis_masks_p/ mask_inside_p,mask_cage_p
      integer i,j,k,e
      if (istep.gt.100) return
      call opdiv(d,u,v,w)
      ss=0.0
      sp=0.0
      sf=0.0
      do e=1,nelv
      do k=1,lz2
      do j=1,ly2
      do i=1,lx2
         qq=d(i,j,k,e)**2
         ss=ss+qq
         if (mask_inside_p(i,j,k,e).eq.1.or.
     $       mask_cage_p(i,j,k,e).eq.1) then
            sp=sp+qq
         else
            sf=sf+qq
         endif
      enddo
      enddo
      enddo
      enddo
      ss=sqrt(glsum(ss,1))
      sp=sqrt(glsum(sp,1))
      sf=sqrt(glsum(sf,1))
      if (nid.eq.0) write(6,'(A,1X,A,1X,I8,3(1X,E23.15))')
     $ 'S1DIV',tag,istep,ss,sp,sf
      return
      end
"""
def patch_induct(text):
    if 'subroutine s1_divaudit' in text.lower(): raise ValueError("Already patched")
    # Call before initial opdiv, before pressure scratch is populated.
    text=replace_once(text,r"^([ \t]*call opdiv[ \t]*\(\s*dp\s*,\s*ux\s*,\s*uy\s*,\s*uz\s*\)[ \t]*)$",
        r"      call s1_divaudit('BEFORE',ux,uy,uz)"+"\n"+r"\1")
    # At this point correction and q6 diagnostics have completed; do not overwrite dp.
    text=replace_once(text,r"^([ \t]*call opadd2cm[ \t]*\(ux[ \t]*,uy[ \t]*,uz[ \t]*,dv1[ \t]*,dv2[ \t]*,dv3[ \t]*,[ \t]*dtb[ \t]*\)[ \t]*)$",
        r"\1"+"\n      call s1_divaudit('AFTER',ux,uy,uz)")
    return text+AUDIT

def par_edit(text,steps):
    for key,val in [('numSteps',steps),('writeInterval',steps)]:
        text=replace_once(text,rf"^[ \t]*{key}[ \t]*=.*$",f"{key} = {val}")
    return text

def launcher(text,src):
    # Retain actual site's module/build/mesh/run commands. Replace only Slurm directives.
    if str(src) in text or src.name in text or '00uniformmesh/' in text:
        raise ValueError('Launcher may hardcode original case path; inspect set.slurm before copying')
    lines=text.splitlines()
    if not lines or not lines[0].startswith('#!'): raise ValueError("Missing shell shebang")
    lines=[x for x in lines[1:] if not re.match(r'^\s*#SBATCH\b',x)]
    body="\n".join(lines)
    if re.search(r'\b(?:srun|mpirun|mpiexec)\b[^\n]*(?:-np|-n|--ntasks)[ =]+(?:32|64)\b',body):
        raise ValueError("Original launcher hardcodes 32/64 ranks")
    return text.splitlines()[0]+"\n"+SBATCH+"\nset -e\ncd \"${SLURM_SUBMIT_DIR:?}\"\n"+body+"\n"

def ignore(directory,names):
    result=[]
    for n in names:
        if (n in {'nek5000','obj','Q6_DIAGNOSTIC_ANALYSIS','SESSION.NAME','__pycache__'}
            or re.search(r'\.f\d{5}$',n) or re.search(r'\.(?:o|a|out|err|log)$',n)
            or re.match(r'(?i)(?:q6diag|stage38|stage37|stage27|stage35ad).*\.dat$',n)
            or re.match(r'(?i)q6diag.*\.(?:csv|txt)$',n)
            or n.startswith('logfile') or n.startswith('backup_physalis_')):
            result.append(n)
    return result

def sha(path): return hashlib.sha256(path.read_bytes()).hexdigest()
def main():
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('--root',type=Path,default=Path('/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-baseline'), help='Frozen baseline directory')
    ap.add_argument('--diag',type=Path)
    ap.add_argument('--out',type=Path,default=Path('/blue/bala1s/jungyun.kim/Nek5000_physalis_2d/run/2d-pnpn2-Temporal constraint preservation/STAGE1_TEMPORAL_TESTS'))
    ap.add_argument('--steps',type=int,default=100)
    ap.add_argument('--submit',action='store_true')
    ap.add_argument('--self-test',action='store_true')
    a=ap.parse_args()
    if a.self_test:
        t='      if (stage9_cage_mode.ne.22) return\n'
        assert patch_nav(t,())==t
        assert '1008' in patch_nav(t,(0,1))
        assert 'zbi_kind.eq.1' in patch_nav(t,(1,))
        assert 'S1DIV' in patch_induct('      call opdiv(dp,ux,uy,uz)\n      call opadd2cm (ux ,uy ,uz ,dv1,dv2,dv3, dtb )\n')
        assert 'numSteps = 100' in par_edit('numSteps=40000\nwriteInterval=10000\n',100)
        assert '--ntasks=8' in launcher('#!/bin/bash\n#SBATCH --ntasks=64\nsrun ./nek5000\n',Path('/old'))
        print('SELF-TEST PASS (text patching only)'); return
    root=a.root.resolve()
    src=(a.diag or root/'NekPhysalis_P6_64MPI_diagnostic/P06_U6400_HN3_GL048_S1S1_Q1140_DIAG_8MPI').resolve()
    out=a.out.resolve()
    if not 1 <= a.steps <= 100: ap.error('This initial diagnostic test supports 1–100 steps')
    if out.exists() or root == out or root in out.parents or src in out.parents: ap.error('Output must be new and outside frozen baseline')
    if not src.is_dir(): ap.error(f'Diagnostic case missing: {src}')
    for f in ('set.usr','set.par','SIZE','set.slurm'):
        if not (src/f).is_file(): raise FileNotFoundError(src/f)
    cores=[src/x/'core' for x in ('.nek_uniformmesh','ACTIVE_CORE_BK') if (src/x/'core').is_dir()]
    if not cores: raise ValueError('No known core snapshot')
    # Require hooks in both build snapshots, never guess a different implementation.
    for c in cores:
        n=(c/'navier1.f').read_text()
        i=(c/'induct.f').read_text()
        if not re.search(r'call\s+physalis_apply_u_free_mask\s*\(tb1,tb2,tb3,0\)',n,re.I): raise ValueError(c)
        if not re.search(r'call\s+physalis_apply_u_free_mask\s*\(dv1,dv2,dv3,1\)',i,re.I): raise ValueError(c)
        patch_nav(n,(0,1)); patch_induct(i)
    job=launcher((src/'set.slurm').read_text(),src)
    par=par_edit((src/'set.par').read_text(),a.steps)
    out.mkdir(parents=True)
    manifest={}
    for name,kinds in VARIANTS.items():
        dst=out/name
        shutil.copytree(src,dst,ignore=ignore,symlinks=False)
        (dst/'set.par').write_text(par)
        (dst/'set.slurm').write_text(job)
        (dst/'stage1_original_launcher.txt').write_text((src/'set.slurm').read_text())
        manifest[name]={}
        for c in cores:
            d=dst/c.relative_to(src)
            for f,fn in [('navier1.f',lambda x:patch_nav(x,kinds)),('induct.f',patch_induct)]:
                q=d/f; q.write_text(fn(q.read_text()))
                manifest[name][str(q.relative_to(dst))]=sha(q)
                original=(c/f).read_text()
                patch=''.join(difflib.unified_diff(original.splitlines(True),q.read_text().splitlines(True),fromfile=str(c/f),tofile=str(q)))
                (dst/('stage1_'+c.parent.name+'_'+f+'.patch')).write_text(patch)
    (out/'manifest.json').write_text(json.dumps({'source':str(src),'steps':a.steps,'variants':manifest},indent=2))
    # Slurm submits independent jobs with no dependencies.
    script=out/'submit_all.sh'
    script.write_text('#!/bin/bash\nset -eu\ncd "$(dirname "$0")"\n'+
        '\n'.join(f'(cd {n} && sbatch --job-name=S1_{n} set.slurm)' for n in VARIANTS)+'\n')
    script.chmod(0o755)
    collect=out/'collect_results.sh'
    collect.write_text('''#!/bin/bash
set -euo pipefail
cd "$(dirname "$0")"
find A00_BASE A01_CORRECTION_ONLY A02_SCHUR_ONLY A03_CONSISTENT -type f \\
  \\( -name '*.out' -o -name '*.err' -o -name '*.csv' -o -name '*.dat' -o -name '*.patch' -o -name 'set.par' -o -name 'set.slurm' \\) -print0 |
tar --null -T - -czf ../STAGE1_TEMPORAL_RESULTS.tar.gz manifest.json
''')
    collect.chmod(0o755)
    print(f'Prepared {len(VARIANTS)} cases in {out}')
    print('Nek launcher retained from diagnostic; inspect build path and module commands.')
    if ' ' in str(out): print('WARNING: directory contains spaces; legacy Nek makefiles may need a space-free path.')
    print(f'Review retained launcher, then bash {script}')
    if a.submit: subprocess.run(['bash',str(script)],check=True)
if __name__=='__main__': main()
