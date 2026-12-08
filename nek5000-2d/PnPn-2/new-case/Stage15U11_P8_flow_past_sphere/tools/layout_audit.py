#!/usr/bin/env python3
"""Native mesh / frozen U2 basis correspondence. No physical state projection."""
import csv,json,sys,collections
from pathlib import Path
import numpy as np

def need(ok,msg):
 if not ok:raise ValueError(msg)
def read_fixture(path):
 with Path(path).open('rb') as f:
  h=np.fromfile(f,'<i4',6);need(len(h)==6,'fixture header')
  ne,nv,np_,nq,nx,ni=map(int,h)
  need((ne,nv,np_,nq)==(6382,9,7,14),'not the audited P8/P6 U20 fixture')
  def arr(dtype,shape):
   n=int(np.prod(shape));v=np.fromfile(f,dtype,n);need(v.size==n,'truncated fixture');return v.reshape(shape,order='F')
  V=arr('<f8',(nq,nv));D=arr('<f8',(nq,nv));R=arr('<f8',(nq,nv,2));S=arr('<f8',(nq,nv,2));Pz=arr('<f8',(nq,np_));Q=arr('<f8',(nq,np_,2));g=arr('<f8',(nq,));w=arr('<f8',(nq,));r0=arr('<f8',(ne,));lu=arr('<i8',(2*nv**2,ne));lp=arr('<i8',(np_**2,ne))
 need(np.isfinite(g).all() and g.min()>0 and g.max()<1,'fixture quadrature coordinate assumption failed')
 def nodes(A):
  x=np.linalg.lstsq(A,g,rcond=None)[0];need(np.max(np.abs(A@x-g))<2e-12 and np.all(np.diff(x)>0),'fixture coordinate recovery failed');return x
 return r0,lu[:nv**2].reshape(nv,nv,ne,order='F'),lp,{'vx':nodes(V),'px':nodes(Pz),'vy0':nodes(R[:,:,1]),'vy1':nodes(R[:,:,0]),'py0':nodes(Q[:,:,1]),'py1':nodes(Q[:,:,0])}

def cells_from_labels(lu,r0,nx=160,nr=40,missing=18):
 """Recover physical cell positions from actual shared-face labels, not assumed rank ordering."""
 ne=lu.shape[2];need(len(r0)==ne and np.all(lu>0),'nonpositive fixture labels')
 faces=[{}, {}, {}, {}]
 for e in range(ne):
  a=lu[:,:,e]
  for k,v in enumerate((a[0,:],a[-1,:],a[:,0],a[:,-1])):
   key=tuple(v.tolist());need(key not in faces[k],'duplicate oriented face');faces[k][key]=e
 adj=[[] for _ in range(ne)]
 for k,delta in [(0,(-1,0)),(1,(1,0)),(2,(0,-1)),(3,(0,1))]:
  other=k^1
  for key,e in faces[k].items():
   j=faces[other].get(key)
   if j is not None:adj[e].append((j,delta))
 pos={0:(0,0)};todo=collections.deque([0])
 while todo:
  e=todo.popleft();x,y=pos[e]
  for j,(dx,dy) in adj[e]:
   q=(x+dx,y+dy)
   if j in pos:need(pos[j]==q,'inconsistent fixture face topology')
   else:pos[j]=q;todo.append(j)
 need(len(pos)==ne,'disconnected fixture topology')
 minx=min(x for x,y in pos.values());miny=min(y for x,y in pos.values())
 ans={}
 for e,(x,y) in pos.items():
  q=(x-minx,y-miny)
  need(0<=q[0]<nx and 0<=q[1]<nr and abs(q[1]-r0[e])<2e-10,'fixture radial/axial topology mismatch')
  need(q not in ans,'duplicate fixture cell');ans[q]=e
 need(ne==nx*nr-missing and {x for x,y in ans}==set(range(nx)) and {y for x,y in ans}==set(range(nr)),'fixture cell count/coverage')
 # A geometrical neighbor must also share its face labels.
 for (x,y),e in ans.items():
  for dx,dy in [(1,0),(0,1)]:
   j=ans.get((x+dx,y+dy))
   if j is not None:need((j,(dx,dy)) in adj[e],'missing shared interior face')
 return ans

def transfer(src,dst):
 """Stable small barycentric interpolation; exact at matching nodes."""
 src=np.asarray(src);dst=np.asarray(dst);need(np.all(np.diff(src)>1e-13),'native node order/duplicates')
 diff=src[:,None]-src[None,:];np.fill_diagonal(diff,1.);w=1./np.prod(diff,axis=1)
 mat=np.zeros((len(dst),len(src)))
 for i,t in enumerate(dst):
  j=np.flatnonzero(np.abs(t-src)<2e-13)
  if j.size:mat[i,j[0]]=1.
  else:
   v=w/(t-src);mat[i,:]=v/v.sum()
 return mat

def polycheck(src,dst):
 t=transfer(src,dst);u=transfer(dst,src)
 x=np.vstack([src**k for k in range(len(src))]).T;y=np.vstack([dst**k for k in range(len(src))]).T
 err=max(np.max(np.abs(t@x-y)),np.max(np.abs(u@y-x)),np.max(np.abs(u@t-np.eye(len(src)))))
 need(np.isfinite(err) and err<2e-10,'native/fixture polynomial transfer gate')
 return t,u,float(err)

def native_elements(directory):
 for rank in range(32):
  with (directory/f'rank{rank}.bin').open('rb') as f:
   h=np.fromfile(f,'<i4',4);need(h.size==4 and h[0]==rank and tuple(h[2:])==(9,7),'native rank header')
   for local in range(1,int(h[1])+1):
    eid=np.fromfile(f,'<i4',1);need(eid.size==1,'native element header')
    q=np.fromfile(f,'<f8',2*81+2*49);need(q.size==260 and np.isfinite(q).all(),'native geometry payload')
    yield rank,local,int(eid[0]),[q[:81].reshape(9,9,order='F'),q[81:162].reshape(9,9,order='F'),q[162:211].reshape(7,7,order='F'),q[211:].reshape(7,7,order='F')]
   need(f.read(1)==b'','native geometry trailing bytes')

def main(directory,fixture,out):
 r0,lu,lp,nodes=read_fixture(fixture);cells=cells_from_labels(lu,r0);native={};eids=set();err=0.;maxshift={};samples={};tol=2e-9
 for rank,local,eid,xy in native_elements(directory):
  z,r,pz,pr=[v/.005 for v in xy];ix=int(round(z.min()+72));ir=int(round(r.min()));key=ix,ir
  need(0<=ix<160 and 0<=ir<40 and key not in native and eid not in eids,'native geometry duplicate or range');eids.add(eid)
  need(abs(z.min()-(ix-72))<tol and abs(r.min()-ir)<tol and abs(z.max()-z.min()-1)<tol and abs(r.max()-r.min()-1)<tol,'native box mismatch')
  nx=z[:,0]-(ix-72);ny=r[0,:]-ir;px=pz[:,0]-(ix-72);py=pr[0,:]-ir
  need(max(np.max(np.abs(z-z[:,0,None])),np.max(np.abs(r-r[0,None,:])),np.max(np.abs(pz-pz[:,0,None])),np.max(np.abs(pr-pr[0,None,:])))<tol,'native tensor layout not separable')
  native[key]=(rank,local,eid)
  axis='0' if ir==0 else '1'
  for name,src in [('vx',nx),('vy'+axis,ny),('px',px),('py'+axis,py)]:
   dst=nodes[name];T,U,e=polycheck(src,dst);err=max(err,e)
   maxshift[name]=max(maxshift.get(name,0.),float(np.max(np.abs(src-dst))))
   if name not in samples:samples[name]={'native_nodes':src.tolist(),'fixture_nodes':dst.tolist(),'native_to_fixture':T.tolist(),'fixture_to_native':U.tolist()}
   else:need(np.max(np.abs(src-np.asarray(samples[name]['native_nodes'])))<tol,'native node pattern varies between elements')
 need(len(native)==6400 and eids==set(range(1,6401)),'native global element coverage')
 need((71,0) not in cells and (72,0) not in cells,'analytical patch does not cover sphere-intersecting cells')
 with (out/'native_to_fixture.csv').open('w',newline='') as f:
  w=csv.writer(f);w.writerow(['native_rank','native_local_element','native_global_element','axial_cell_index','radial_cell_index','fixture_exterior_index_1based','is_patch'])
  for key,(rank,local,eid) in sorted(native.items()):w.writerow([rank,local,eid,*key,cells.get(key,-1)+1,int(key not in cells)])
 (out/'native_basis_maps.json').write_text(json.dumps(samples,indent=2)+'\n')
 # Geometry-cell indexed map; the native partition may differ from U2.
 # Fortran stream: contiguous little-endian int32[6400], then six matrices.
 ids=np.zeros(6400,dtype='<i4')
 for (ix,ir),e in cells.items():ids[ix+160*ir]=e+1
 with (out/'native_field_map.bin').open('wb') as f:
  ids.tofile(f)
  for name in ['vx','vy0','vy1','px','py0','py1']:
   f.write(np.asarray(samples[name]['fixture_to_native'],dtype='<f8').tobytes(order='F'))

 report={'native_elements':len(native),'exterior_elements':len(cells),'patch_cells':[list(k) for k in sorted(native) if k not in cells],'max_polynomial_transfer_error':err,'max_native_to_fixture_node_coordinate_shift_over_h':maxshift,'fixture_pressure_unique_labels':int(np.unique(lp).size),'fixture_pressure_element_replicas':int(lp.size),'native_pressure_element_replicas':6400*49,'pressure_spaces_equivalent':False,'physical_state_transfer_validated':False,'native_operator_equivalence_validated':False}
 (out/'native_layout_report.json').write_text(json.dumps(report,indent=2)+'\n');print(json.dumps(report,indent=2))
 (out/'native_layout_pass.txt').write_text('U2_NATIVE_LAYOUT_PASS\n')
if __name__=='__main__':main(Path(sys.argv[1]),Path(sys.argv[2]),Path(sys.argv[3]))
