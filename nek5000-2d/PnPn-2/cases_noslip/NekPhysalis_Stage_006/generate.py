#!/usr/bin/env python3
"""Stage006: existing constrained pressure lift, regular live deep core.
Core snapshots read only. Preserve original pressure solve/operator.
"""
from pathlib import Path
import difflib
import generate005 as old
from generate005 import once,MAPS
HERE=Path(__file__).resolve().parent

def source(P,kind,beta=None):
    base,method,pressure=kind.rsplit('_',2)
    if pressure not in ('core','control'):raise ValueError(kind)
    s=old.source(P,base+'_'+method,beta)
    i=s.index('      subroutine stage23_pressure_target(dp,up,scaledt)');j=s.index('\n      end\n',i)+len('\n      end\n');t=s[i:j]
    t=once(t,'      nc_g=iglsum(nc_l,1)',
        'c     Stage006: complete the existing inhomogeneous pressure lift.\n'
        '      call np006_pressure_lift(up,scaledt,st27_rawmean,\n'
        '     $ '+('1' if pressure=='core' else '0')+')\n'
        '      nc_g=iglsum(nc_l,1)')
    return s[:i]+t+s[j:]+'\n'+(HERE/'np006_pressure.f').read_text()+'\n'+(HERE/'np006_snapshot.f').read_text()

def patch_core(core):
    d=old.patch_core(core);p=Path(core)/'planx.f';s=p.read_text()
    i=s.upper().index('      SUBROUTINE PLAN3 (IGEOM)');j=s.upper().index('\n      END\n',i)+len('\n      END\n');t=s[i:j]
    t=once(t,'         call opadd2  (vx,vy,vz,dv1,dv2,dv3)',
        '         call opadd2  (vx,vy,vz,dv1,dv2,dv3)\n'
        '         call np006_snapshot(1,resv1,resv2,dv1,dv2,h1,h2)')
    t=once(t,'         call incomprn(vx,vy,vz,pr)',
        '         call incomprn(vx,vy,vz,pr)\n'
        '         call np006_snapshot(2,resv1,resv2,dv1,dv2,h1,h2)')
    r=s[:i]+t+s[j:];i=r.lower().index('      subroutine cresvif (resv1,resv2,resv3,h1,h2)');j=r.upper().index('\n      END\n',i)+len('\n      END\n');t=r[i:j]
    t=once(t,'      CALL OPSUB2  (RESV1,RESV2,RESV3,W1,W2,W3)',
        'c     Read native pressure+history RHS and Helmholtz action.\n'
        '      call np006_snapshot(0,resv1,resv2,w1,w2,h1,h2)\n'
        '      CALL OPSUB2  (RESV1,RESV2,RESV3,W1,W2,W3)')
    r=r[:i]+t+r[j:];p.write_text(r)
    return d+''.join(difflib.unified_diff(s.splitlines(True),r.splitlines(True),fromfile='planx.f.original',tofile='planx.f.stage006'))
