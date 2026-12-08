"""Real archived XUP parser validation plus synthetic full-size export/negative gate."""
import sys,tempfile,struct,json
from pathlib import Path
import numpy as np
ROOT=Path(__file__).resolve().parents[1];sys.path.insert(0,str(ROOT/'tools'))
from verify_fields import read_nek,verify
from layout_audit import transfer
from numpy.polynomial.legendre import Legendre

def main(archive):
 for i in range(1,5):
  d=read_nek(archive/f'set0.f{i:05d}');assert d['step']==i*10000 and d['ne']==6400 and d['nx']==7
  assert abs(d['time']-i*.2)<1e-10
  print('ACTUAL_UPLOADED_FIELD_PASS',i,d['step'],d['time'],d['ne'],d['nx'])
 # Manufactured degree-8 and degree-6 independent nodal polynomials in the frozen basis.
 with tempfile.TemporaryDirectory() as tmp:
  p=Path(tmp);mp=np.zeros(6400,dtype='<i4');mask=np.ones(6400,dtype=bool);mask[[i+160*j for i in range(69,75) for j in range(3)]]=False;mp[mask]=np.arange(1,6383)
  mp.tofile(p/'native_field_map.bin')
  n=6382;cell=np.flatnonzero(mask);ix=cell%160;ir=cell//160
  a=np.r_[0,(Legendre.basis(8).deriv().roots()+1)/2,1];b=np.r_[0,(Legendre.basis(6).deriv().roots()+1)/2,1]
  # Separate axis nodes simulate a different GLJ basis.
  aa=a**1.08;bb=b**1.08
  nodes={'vx':a,'vy0':aa,'vy1':a,'px':b,'py0':bb,'py1':b}
  (p/'native_basis_maps.json').write_text(json.dumps({k:{'fixture_nodes':v.tolist()} for k,v in nodes.items()}))
  rng=np.random.default_rng(42);u=rng.normal(size=(n,2,9,9));pr=rng.normal(size=(n,7,7))
  k=10000
  with (p/f'field_step{k:08d}.raw').open('wb') as f:
   f.write(struct.pack('<4i',k,n,9,7));f.write(u.transpose(0,1,3,2).astype('<f8').tobytes());f.write(pr.transpose(0,2,1).astype('<f8').tobytes())
  xp=np.empty((n,2,9,9));up=np.empty_like(u);pp=np.empty((n,9,9));xp[:,0]=.005*(ix[:,None,None]-72+a[None,:,None]);xp[:,1]=.005*(ir[:,None,None]+a[None,None,:])
  for j in (0,1):
   sel=np.flatnonzero((ir!=0)==bool(j));up[sel]=u[sel]@transfer(nodes[f'vy{j}'],a).T;pp[sel]=transfer(b,a)@pr[sel]@transfer(nodes[f'py{j}'],a).T
  order=rng.permutation(n);fpath=p/'set0.f00001'
  h=f'#std 8  9  9  1 {n:10d} {n:10d} {k*2e-5:20.13E} {k:9d}      0      1 XUP         0.0000000E+00 F 0000'.ljust(132)
  assert len(h)==132
  with fpath.open('wb') as f:
   f.write(h.encode());f.write(struct.pack('<f',6.54321));f.write((order+1).astype('<i4').tobytes());f.write(xp[order].transpose(0,1,3,2).astype('<f8').tobytes());f.write(up[order].transpose(0,1,3,2).astype('<f8').tobytes());f.write(pp[order].transpose(0,2,1).astype('<f8').tobytes())
  verify(p,p,[k]);print('SYNTHETIC_6382_FIELD_ROUNDTRIP_PASS')
  # Corrupt one physical pressure value. Gate must reject.
  with fpath.open('r+b') as f:f.seek(-8,2);v=struct.unpack('<d',f.read(8))[0];f.seek(-8,2);f.write(struct.pack('<d',v+.01))
  try:verify(p,p,[k]);raise RuntimeError('corrupt field passed')
  except ValueError:print('CORRUPTED_PRESSURE_REJECTED')
if __name__=='__main__':main(Path(sys.argv[1]))
