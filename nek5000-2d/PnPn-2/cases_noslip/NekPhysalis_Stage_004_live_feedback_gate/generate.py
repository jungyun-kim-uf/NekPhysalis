#!/usr/bin/env python3
"""Generate live coefficient transfer kernels and phase-only diagnostics."""
import json,re
from pathlib import Path
import numpy as np
HERE=Path(__file__).resolve().parent
MAPS={5:'j2k4_P5_L0.0001',8:'stage003_P8'}
def once(s,a,b):
 if s.count(a)!=1:raise ValueError(f'expected one patch anchor: {a!r}; found {s.count(a)}')
 return s.replace(a,b,1)
def kernel(P):
 maps=json.loads((HERE/'maps.json').read_text());a=np.array(maps[MAPS[P]])/.02;ncoef=a.shape[1];aa=a.reshape(3,2,ncoef).transpose(2,0,1)
 s=(HERE/'np002_interior.f').read_text();s=s.replace('aa(8,3,2),c(8)',f'aa({ncoef},3,2),c({ncoef})');s=s.replace('do k=1,8',f'do k=1,{ncoef}').replace('g=c(8)',f'g=c({ncoef})').replace('do k=7,1,-1',f'do k={ncoef-1},1,-1')
 a0=s.index('      data aa /');a1=s.index('      s=sqrt',a0);v=aa.flatten(order='F');s=s[:a0]+'      data aa /\n'+'\n'.join('     $ '+f'{x:.17e}'.replace('e','d')+(',' if i<len(v)-1 else ' /') for i,x in enumerate(v))+'\n'+s[a1:]
 assert all(len(x)<=72 for x in s.splitlines());return s

def source(P,kind,beta=None):
 s=(HERE/('u20_original.usr' if kind=='rigid' else 'stage002_extension.usr')).read_text()
 if kind=='new':
  i=s.index('      subroutine np002_interior(');s=s[:i]+kernel(P)
 beta=.01 if beta is None else float(beta)
 if not 0<beta<=1:raise ValueError('invalid beta')
 literal=f'{beta:.16e}'.replace('e','d')
 s=once(s,'      beta_coeff       = 0.01000000','      beta_coeff       = '+literal)
 assert re.search(r'^      beta_coeff\s*=\s*'+re.escape(literal)+r'$',s,re.M)
 assert 'bdta_codff' not in s
 # Record raw/active coefficients on actual sampling call. No state changes.
 i=s.index('      subroutine s35ad_axisym8_update\n');j=s.index('\n      end\n',i)+len('\n      end\n');t=s[i:j]
 t=once(t,'      logical s35cache','      logical s35cache,np004_log\n      integer np004_unit')
 anchor='      do s35n=1,3\n         s35sp=0.0'
 t=once(t,anchor,'''      np004_log=nid.eq.0 .and. (istep.le.30 .or.
     $   mod(istep,25).eq.0 .or. lastep.eq.1)
      if (np004_log) then
         open(newunit=np004_unit,file='stage004_coeff_phase.dat',
     $      status='unknown',position='append')
      endif
      do s35n=1,3
         s35sp=0.0''')
 t=once(t,'      if (ldim.ne.2) then',f'''c     Stage004: guard live coefficient feedback before first use.
      if (.not.(abs(beta_coeff-{literal})
     $    .le.1.0d-12 .and. beta_coeff.gt.0.0)) then
         if (nid.eq.0) write(6,*)
     $      'NP004 FATAL: beta mismatch ',beta_coeff
         call exitt
      endif
      if (ldim.ne.2) then''')
 t=once(t,'         s35blend=beta_coeff','''         if (np004_log) then
            write(np004_unit,'(2I10,1p9e24.15)')
     $       istep,s35n,time,dt,s35p8(s35n),s35f8(s35n),
     $       s35pr8(s35n),s35fr8(s35n),s35sp,s35su,
     $       beta_coeff
         endif
         s35blend=beta_coeff''')
 t=once(t,'''     $      +s35blend*s35fr8(s35n)
      enddo''','''     $      +s35blend*s35fr8(s35n)
         if (np004_log) then
            write(np004_unit,'(2I10,1p2e24.15)')
     $       istep,-s35n,s35p8(s35n),s35f8(s35n)
         endif
      enddo''')
 t=once(t,'      if (nid.eq.0 .and.\n     $   (istep.eq.1 .or. mod(istep,1000).eq.0)) then','''      if (np004_log) close(np004_unit)
      if (nid.eq.0 .and.
     $   (istep.eq.1 .or. mod(istep,1000).eq.0)) then''')
 result=s[:i]+t+s[j:]
 for line in t.splitlines():
  if line.strip() and line[0].lower() not in ('c','*','!') and len(line)>72:raise ValueError('fixed-form overflow: '+line)
 return result
if __name__=='__main__':
 for P in MAPS:(HERE/f'np004_P{P:02d}.f').write_text(kernel(P))
