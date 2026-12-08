#!/usr/bin/env python3
"""Keep original Stage004 source, change only sampling path, add phase audit."""
from pathlib import Path
import generate004 as old
from generate004 import once
HERE=Path(__file__).resolve().parent
old.MAPS[6]='stage003_P6'
MAPS=old.MAPS

def source(P,kind,beta=None):
    base,method=kind.rsplit('_',1)
    if method not in ('native','legacy') or base not in ('rigid','new','extension'):raise ValueError(kind)
    s=old.source(P,base,beta)
    i=s.index('      subroutine s35ad_axisym8_update\n'); j=s.index('\n      end\n',i)+len('\n      end\n');t=s[i:j]
    anchor='      s35pbar=0.0\n'
    t=once(t,anchor,'''c     Stage005: compare legacy and actual native fields on same state.
      call np005_extract(s35ng,s35xx,s35yy,s35uz,s35ur,
     $                   s35pp,'''+('1' if method=='native' else '0')+''')

'''+anchor)
    r=s[:i]+t+s[j:]+'\n'+(HERE/'np005_native.f').read_text()
    assert r.count('      subroutine np005_extract(')==1
    assert r.count('      call np005_extract(')==1
    return r

def patch_core(core):
    p=Path(core)/'induct.f';s=p.read_text();i=s.index('      subroutine incomprn (ux,uy,uz,up)');j=s.index('\n      end\n',i)+len('\n      end\n');t=s[i:j]
    anchor='      call opadd2cm (ux ,uy ,uz ,dv1,dv2,dv3, dtb )'
    t=once(t,anchor,'''c     Stage005: observe same physical step before/after projection.
      call np005_wall_phase(ux,uy,0)
'''+anchor+'''
      call np005_wall_phase(ux,uy,1)''')
    r=s[:i]+t+s[j:];p.write_text(r)
    import difflib
    return ''.join(difflib.unified_diff(s.splitlines(True),r.splitlines(True),fromfile='induct.f.original',tofile='induct.f.stage005'))
