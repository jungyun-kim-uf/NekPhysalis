#!/usr/bin/env python3
"""Read actual Nek #std XUP files, compare every node to accepted original-basis exterior output.
No patch interpolation, pressure rescaling, gauge adjustment or state feedback.
"""
import argparse,json,struct,sys
from pathlib import Path
import numpy as np
from layout_audit import transfer,need

def read_nek(path):
 b=Path(path).read_bytes();h=b[:132].decode('ascii').split();need(len(h)>=15 and h[0]=='#std','not Nek #std header')
 word,nx,ny,nz,ne,ng=map(int,h[1:7]);t=float(h[7]);step,ifile,nfile=map(int,h[8:11]);code=h[11]
 need(word==8 and nz==1 and nx==ny and ne==ng and ifile==0 and nfile==1 and code=='XUP' and h[13]=='F','expected double precision single-file axisym XUP')
 endian='<' if abs(struct.unpack('<f',b[132:136])[0]-6.54321)<1e-5 else '>'
 need(abs(struct.unpack(endian+'f',b[132:136])[0]-6.54321)<1e-5,'bad endian marker')
 n=nx*ny;ids=np.frombuffer(b,dtype=endian+'i4',count=ne,offset=136).astype(int);need(np.array_equal(np.sort(ids),np.arange(1,ne+1)),'non-contiguous or duplicated element IDs')
 a=np.frombuffer(b,dtype=endian+'f8',offset=136+4*ne)
 need(a.size==5*n*ne and np.isfinite(a).all(),'bad XUP payload length/nonfinite')
 # Native vector blocks are (element, component, y, x); transpose to x,y.
 x=a[:2*n*ne].reshape(ne,2,ny,nx).transpose(0,1,3,2)
 u=a[2*n*ne:4*n*ne].reshape(ne,2,ny,nx).transpose(0,1,3,2)
 p=a[4*n*ne:].reshape(ne,ny,nx).transpose(0,2,1)
 return dict(step=step,time=t,ne=ne,nx=nx,ids=ids,x=x,u=u,p=p)

def verify(directory,mapsdir,expected):
 basis=json.loads((mapsdir/'native_basis_maps.json').read_text());mp=np.fromfile(mapsdir/'native_field_map.bin',dtype='<i4',count=6400)
 need(mp.size==6400 and np.array_equal(np.sort(mp[mp>0]),np.arange(1,6383)),'mapping incomplete')
 pos=np.zeros(6382,dtype=int);pos[mp[mp>0]-1]=np.flatnonzero(mp>0)
 fields=sorted(directory.glob('set0.f?????'));need(len(fields)==len(expected),'unexpected number of native field files')
 report=[]
 for path,k in zip(fields,expected):
  h=read_nek(path);need(h['step']==k and abs(h['time']-k*2e-5)<1e-10 and h['ne']==6382 and h['nx']==9,'wrong native output header')
  raw=directory/f'field_step{k:08d}.raw'
  with raw.open('rb') as f:
   header=np.fromfile(f,'<i4',4);need(np.array_equal(header,[k,6382,9,7]),'raw snapshot header')
   uv=np.fromfile(f,'<f8',6382*162).reshape(6382,2,9,9).transpose(0,1,3,2)
   pv=np.fromfile(f,'<f8',6382*49).reshape(6382,7,7).transpose(0,2,1)
   need(f.read(1)==b'' and np.isfinite(uv).all() and np.isfinite(pv).all(),'raw snapshot invalid')
  ids=h['ids']-1;cells=pos[ids];ix=cells%160;ir=cells//160
  z=h['x'][:,0]/.005-(ix-72)[:,None,None];r=h['x'][:,1]/.005-ir[:,None,None]
  need(np.max(np.abs(z-z[:,:,:1]))<2e-9 and np.max(np.abs(r-r[:,:1,:]))<2e-9,'nonseparable output coordinates')
  need(max(np.max(np.abs(z[:,0,:])),np.max(np.abs(z[:,-1,:]-1)),np.max(np.abs(r[:,:,0])),np.max(np.abs(r[:,:,-1]-1)))<2e-9,'wrong geometry/cell labels')
  emax=[0.,0.];scale=[1.,1.]
  for axis in (0,1):
   sel=np.flatnonzero((ir!=0)==bool(axis));need(len(sel)>0,'missing radial class');i=sel[0]
   zx=z[i,:,0];ry=r[i,0,:];need(np.max(np.abs(z[sel,:,0]-zx))<2e-9 and np.max(np.abs(r[sel,0,:]-ry))<2e-9,'variable output nodes')
   a=transfer(basis['vx']['fixture_nodes'],zx);b=transfer(basis[f'vy{axis}']['fixture_nodes'],ry)
   c=transfer(basis['px']['fixture_nodes'],zx);d=transfer(basis[f'py{axis}']['fixture_nodes'],ry)
   U=a@uv[ids[sel]]@b.T;P=c@pv[ids[sel]]@d.T
   emax[0]=max(emax[0],float(np.max(np.abs(U-h['u'][sel]))));emax[1]=max(emax[1],float(np.max(np.abs(P-h['p'][sel]))))
   scale[0]=max(scale[0],float(np.max(np.abs(U))));scale[1]=max(scale[1],float(np.max(np.abs(P))))
  rel=[v/s for v,s in zip(emax,scale)];need(max(rel)<=2e-9,'native XUP field evaluation differs from accepted exterior')
  report.append(dict(file=path.name,step=k,time=h['time'],elements=6382,excluded_patch_elements=18,max_abs_velocity=emax[0],max_abs_pressure=emax[1],scaled_error=rel))
 out={'status':'PASS','scope':'actual exterior XUP, not analytical patch or restart','snapshots':report};(directory/'field_export_report.json').write_text(json.dumps(out,indent=2)+'\n');print(json.dumps(out,indent=2))
if __name__=='__main__':
 a=argparse.ArgumentParser();a.add_argument('directory',type=Path);a.add_argument('mapsdir',type=Path);a.add_argument('steps',nargs='+',type=int);q=a.parse_args();verify(q.directory,q.mapsdir,q.steps)
