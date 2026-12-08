#!/usr/bin/env python3
"""Manufactured audit fixtures and isolated real generated Fortran guard test."""
import json,subprocess,tempfile,re
from pathlib import Path
from feedback_audit import audit
from generate import source
from prepare import CASES
import math
with tempfile.TemporaryDirectory() as t:
 d=Path(t); end=50; dt=5e-6; beta=-math.expm1(math.log1p(-.01)*dt/2e-5)
 (d/'CASE_META.json').write_text(json.dumps(dict(beta=beta,dt=dt,numSteps=end)));(d/'solver_exit_code.txt').write_text('0')
 def fixture(mode):
  prev=[[0.,0.] for i in range(3)]; lines=[]
  for st in sorted(set(range(31))|{50}):
   for n in range(1,4):
    b=0. if mode=='zero' else beta; x,y=prev[n-1];r,s=100.+st+n, -70.+st-n; u,v=(1-b)*x+b*r,(1-b)*y+b*s; prev[n-1]=[u,v]
    if mode=='missing' and st==15 and n==2:continue
    lines += [' '.join(map(str,[st,n,st*dt,dt,x,y,r,s,1.,2.,b])), ' '.join(map(str,[st,-n,u+(1. if mode=='wrong' and st==50 and n==1 else 0.),v]))]
  (d/'stage004_coeff_phase.dat').write_text('\n'.join(lines)+'\n');return audit(d)
 for mode in ['ok','zero','missing','wrong']:
  result=fixture(mode);assert result['pass_live_feedback']==(mode=='ok'),result;print('Audit fixture',mode,'PASS (expected decision)')
 for P,k,dt,steps in CASES:
  b=-math.expm1(math.log1p(-.01)*dt/2e-5);s=source(P,k,b);line=re.search(r'^      beta_coeff\s*=.*$',s,re.M).group(0);i=s.index('c     Stage004: guard live coefficient feedback');j=s.index('      if (ldim.ne.2)',i);guard=s[i:j];assert len(line)<=72
  for broken in [False,True]:
   text='      program test\n      implicit none\n      real beta_coeff\n      integer nid\n      nid=0\n'+line+'\n'+('      beta_coeff=0.0\n' if broken else '')+guard+'      end\n      subroutine exitt\n      stop 2\n      end\n';(d/'gate.f').write_text(text);subprocess.run(['gfortran','-std=legacy','-fdefault-real-8','-fdefault-double-8','-o',str(d/'gate'),str(d/'gate.f')],check=True);r=subprocess.run([str(d/'gate')],capture_output=True);assert r.returncode==(2 if broken else 0),(P,k,r.stdout,r.stderr)
  print('Compiled actual assignment + guard:',P,k,'valid PASS / zero REJECT')
