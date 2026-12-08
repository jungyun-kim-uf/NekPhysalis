#!/usr/bin/env python3
"""Read-only original checkpoint gate replay on CPU (NumPy, no MPI).
Exact same norm/threshold as Fortran, up to reduction order. No file repairs.
Original Fortran MPI gate remains authoritative near threshold.
"""
import argparse, hashlib, json, math
from pathlib import Path
import numpy as np
LIMIT=1e-12

def read(f,dtype,n):
    x=np.fromfile(f,dtype,int(n))
    if x.size!=n: raise ValueError('truncated binary: '+str(f.name))
    return x

def fixture(d,strict=True):
    with (d/'mpi_fixture.bin').open('rb') as f:
        ne,nv,np_,nq,nx,ni=map(int,read(f,'<i4',6)); nu=2*nv*nv; nn=np_**2
        if strict and (ne,nv,np_,nq,nx,ni)!=(6382,9,7,14,3465,265): raise ValueError('wrong P8 fixture header')
        # V,D,R,S,Pz,Q,g,w,r0, then labels, masks and port row IDs.
        f.seek(8*(6*nq*nv+3*nq*np_+2*nq+ne),1)
        lu=read(f,'<i8',nu*ne); lp=read(f,'<i8',nn*ne)
        mu=read(f,'<f8',nu*ne); mp=read(f,'<f8',nn*ne)
        pu=read(f,'<i4',nu*ne); pp=read(f,'<i4',nn*ne)
    with (d/'pre_compact.bin').open('rb') as f:
        if tuple(read(f,'<i4',2))!=(ne,nx): raise ValueError('pre fixture header')
        f.seek(8*(2*nx+2*nx*nx)+4*nx,1)
        su=read(f,'<f8',nu*ne); sp=read(f,'<f8',nn*ne)
    with (d/'history_exterior.bin').open('rb') as f:
        if int(read(f,'<i4',1)[0])!=ne: raise ValueError('history fixture header')
        f.seek(16*nu*ne,1); pd=read(f,'<f8',nn*ne)
    for l,m,s in ((lu,mu,su),(lp,mp,sp)):
        if np.any(l<=0) or not np.all((m==0)|(m==1)) or not np.all(np.isfinite(s)&(s!=0)): raise ValueError('bad label/mask/scale')
    if not np.all((pd==0)|(pd==1)):raise ValueError('nonbinary preconditioner mask')
    return ne,nx,nu,nn,lu,lp,mu,mp,pu,pp,su,sp,pd

class Space:
    def __init__(self,l,m,port,s,n,ne,nproc):
        self.l=l;self.m=m;self.port=port;self.s=s;self.n=n
        self.unique,self.inv,self.count=np.unique(l,return_inverse=True,return_counts=True)
        self.ne=ne;self.nproc=nproc
        self.starts=np.array([r*ne//nproc*n for r in range(nproc+1)])
    def avg(self,x):return (np.bincount(self.inv,weights=x,minlength=len(self.count))/self.count)[self.inv]
    def detail(self,j,x,avg):
        e,jj=divmod(int(j),self.n); rank=int(np.searchsorted(self.starts,j,side='right')-1)
        ids=np.flatnonzero(self.inv==self.inv[j]);
        return {'label':int(self.l[j]),'element_1based':e+1,'local_dof_1based':jj+1,'rank':rank,'value':float(x[j]),'replica_mean':float(avg[j]),'mask':float(self.m[j]),'port':int(self.port[j]),'scale':float(self.s[j]),'replicas':[{'element_1based':int(i//self.n+1),'local_dof_1based':int(i%self.n+1),'rank':int(np.searchsorted(self.starts,i,side='right')-1),'value':float(x[i]),'mask':float(self.m[i]),'port':int(self.port[i]),'scale':float(self.s[i])} for i in ids]}
    def metadata(self):
        a=self.avg(self.m);b=self.avg(self.s)
        return {'unique_labels':len(self.count),'max_multiplicity':int(self.count.max()),'mask_max_replica_defect':float(np.max(abs(a-self.m))),'scale_max_replica_defect':float(np.max(abs(b-self.s))),'scale_min_abs':float(np.min(abs(self.s))),'scale_max_abs':float(np.max(abs(self.s)))}
    def audit(self,x,norm):
        a=self.avg(x);diff=abs(x-a);mask=abs(x*(1-self.m));j=int(np.argmax(diff/norm));i=int(np.argmax(mask))
        return {'shared_normalized':float((diff/norm)[j]),'shared_absolute':float(diff.max()),'masked_absolute':float(mask[i]),'shared_count_over_gate':int(np.count_nonzero(diff/norm>LIMIT)),'masked_count_over_gate':int(np.count_nonzero(mask>LIMIT)),'worst_shared':self.detail(j,x,a),'worst_masked':self.detail(i,x,a)}

def inspect_step(d,k,meta,us,ps,nproc=32):
    ne,nx,nu,nn,*_=meta; u=np.empty(ne*nu);p=np.empty(ne*nn);patch=None; normu=np.empty_like(u);normp=np.empty_like(p); hashes={};patch_relative=0.
    for r in range(nproc):
        lo=r*ne//nproc;hi=(r+1)*ne//nproc; n=nu*(hi-lo);m=nn*(hi-lo)
        f=d/f's32.step{k}.rank{r}.bin';raw=f.read_bytes();h=np.frombuffer(raw,'<i4',5)
        if tuple(h)!=(nx,n,m,lo+1,hi) or len(raw)!=20+8*(nx+n+m):raise ValueError('rank header/payload mismatch: '+str(f))
        x=np.frombuffer(raw,'<f8',offset=20)
        if not np.isfinite(x).all():raise ValueError('nonfinite '+str(f))
        if patch is None: patch=x[:nx].copy()
        patch_relative=max(patch_relative,float(np.max(abs(x[:nx]-patch))/max(1.,np.max(abs(patch)))))
        if x[:nx].tobytes()!=patch.tobytes():raise ValueError('bitwise patch replica mismatch: '+str(f))
        u[lo*nu:hi*nu]=x[nx:nx+n];p[lo*nn:hi*nn]=x[nx+n:]
        norm=max(1.,float(np.max(abs(x[nx:]))));normu[lo*nu:hi*nu]=norm;normp[lo*nn:hi*nn]=norm
        hashes[f.name]=hashlib.sha256(raw).hexdigest()
    uu=us.audit(u,normu);pp=ps.audit(p,normp)
    pd=meta[-1]; mp=meta[7]; nonfree=(mp==0)&(pd==1)
    e=max(uu['shared_normalized'],pp['shared_normalized'],uu['masked_absolute'],pp['masked_absolute'])
    return {'step':k,'gate_max':e,'status':'PASS' if e<=LIMIT else 'FAIL','patch_relative':patch_relative,'velocity':uu,'pressure':pp,'masked_pressure_preconditioner_only_max':float(np.max(abs(p[nonfree]),initial=0.)),'sha256':hashes}

def run(gate,groups,nproc=32,strict=True):
    meta=fixture(gate,strict);ne,nx,nu,nn,lu,lp,mu,mp,pu,pp,su,sp,pd=meta
    us=Space(lu,mu,pu,su,nu,ne,nproc);ps=Space(lp,mp,pp,sp,nn,ne,nproc)
    result={'scope':'read-only original checkpoint shared/mask gate; NumPy reduction order, MPI gate authoritative','limit':LIMIT,'metadata':{'velocity':us.metadata(),'pressure':ps.metadata(),'pressure_target_mask_vs_pdmask_mismatch':int(np.count_nonzero(mp!=pd)),'pdmask_free_target_fixed':int(np.count_nonzero((mp==0)&(pd==1))),'target_free_pdmask_fixed':int(np.count_nonzero((mp==1)&(pd==0)))},'groups':{}}
    for name,(d,steps) in groups.items():
        rows=[]
        for k in steps:
            try: row=inspect_step(d,k,meta,us,ps,nproc)
            except (OSError,ValueError) as e: row={'step':k,'status':'ERROR','reason':str(e)}
            rows.append(row)
            print(name,k,row['status'],row.get('gate_max'),flush=True)
        result['groups'][name]={'directory':str(d),'states':rows,'status':'PASS' if all(r['status']=='PASS' for r in rows) else 'FAIL'}
    return result

def main():
    a=argparse.ArgumentParser();a.add_argument('gate',type=Path);a.add_argument('initial',type=Path);a.add_argument('u9',type=Path);a.add_argument('--output',type=Path,required=True);a.add_argument('--recovery',type=Path);q=a.parse_args()
    groups={'initial':(q.initial,[998,999,1000]),'u9':(q.u9,[1998,1999,2000,2998,2999,3000,3998,3999,4000])}
    if q.recovery:groups['recovery']=(q.recovery,[1998,1999,2000,2998,2999,3000,3998,3999,4000])
    report=run(q.gate,groups);q.output.write_text(json.dumps(report,indent=2,allow_nan=False)+'\n')
    # Prior U9 fail is expected and does NOT authorize repair or acceptance.
    return int(report['groups']['initial']['status']!='PASS' or (q.recovery is not None and report['groups']['recovery']['status']!='PASS'))
if __name__=='__main__':raise SystemExit(main())
