#!/usr/bin/env python3
"""Verify native checkpoint completion, not physical accuracy."""
import json,math,sys
from pathlib import Path
p=Path(sys.argv[1]); m=json.loads((p/'CASE_META.json').read_text()); fs=sorted(p.glob('set0.f[0-9][0-9][0-9][0-9][0-9]')); assert len(fs)==5, f'Expected 5 fields; got {len(fs)}'; fields=[]
for j,f in enumerate(fs,1):
 with f.open('rb') as b:h=b.read(132).decode('ascii').split()
 assert h[0]=='#std',f.name
 w,nx,ny,nz,nel,nelgt=map(int,h[1:7]);t=float(h[7].replace('D','E'));step,fid,nfile=map(int,h[8:11]);codes=h[11]
 assert w==8 and (nx,ny,nz,nel,nelgt,fid,nfile)==(7,7,1,6400,6400,0,1),h
 assert 'X' in codes and 'U' in codes and 'P' in codes and step==4000*j and math.isclose(t,.2*j,abs_tol=1e-7),h
 assert f.stat().st_size>=136+4*nel+w*nel*nx*ny*(3+2*('X' in codes)),f.name
 fields.append({'name':f.name,'step':step,'time':t,'precision_bytes':w,'codes':codes,'bytes':f.stat().st_size})
for n in ['stage35AD_coeff8.dat','stage35AR_forces.dat','stage35AD_signature.dat']:
 assert (p/n).is_file() and (p/n).stat().st_size,n
(p/'RUN_COMPLETE.json').write_text(json.dumps({'status':'FIELD_OUTPUT_COMPLETE_NOT_ACCURACY_VALIDATED','fields':fields},indent=2)+'\n')
