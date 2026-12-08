#!/usr/bin/env python3
"""Native cut-element snapshot replay, not a global assembled residual solve."""
import argparse,json,csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss,legvander
from replay006 import analytical_nodes
from local006 import core_pressure
A=.005

def load(case,pattern,n):
 files=sorted(case.glob(pattern));assert files,f'missing {pattern}'
 arr=[np.loadtxt(f,ndmin=2) for f in files];assert all(x.shape[1]==n and np.isfinite(x).all() for x in arr),pattern
 return np.vstack(arr)

def trace(rows,P,co,variant):
 mu,w=leggauss(768);r=np.sqrt(1-mu*mu);normal=np.c_[mu,r];tangent=np.c_[-r,mu];w/=w.sum();data=np.full((len(mu),5,2),np.nan);owner=np.full(len(mu),-1,int);mismatch=0.;max_constrained=0.
 for e in sorted(set(rows[:,2].astype(int))):
  d=rows[rows[:,2]==e];d=d[np.lexsort((d[:,3],d[:,4]))];assert len(d)==(P+1)**2;assert np.array_equal(d[:,3],np.tile(np.arange(1,P+2),P+1));assert np.array_equal(d[:,4],np.repeat(np.arange(1,P+2),P+1));xy=d[:,8:10]/A;z,rn=xy.T;xl,xh=z.min(),z.max();yl,yh=rn.min(),rn.max();assert xh>xl and yh>yl
  k=np.flatnonzero((owner<0)&(mu>=xl-1e-11)&(mu<=xh+1e-11)&(r>=yl-1e-11)&(r<=yh+1e-11));
  if not len(k):continue
  xx=2*(z[:P+1]-xl)/(xh-xl)-1;yy=2*(rn[::P+1]-yl)/(yh-yl)-1;bx=legvander(2*(mu[k]-xl)/(xh-xl)-1,P)@np.linalg.inv(legvander(xx,P));by=legvander(2*(r[k]-yl)/(yh-yl)-1,P)@np.linalg.inv(legvander(yy,P));T=(by[:,:,None]*bx[:,None,:]).reshape(len(k),-1)
  target=analytical_nodes(z,rn,co,variant);u=d[:,10:12];delta=u-target;inside=d[:,5]==1;cage=(d[:,6]==1)&~inside;free=~(inside|cage)
  data[k]=np.stack([T@u,T@target,T@(delta*inside[:,None]),T@(delta*cage[:,None]),T@(delta*free[:,None])],axis=1);owner[k]=e
  fixed=inside|cage;max_constrained=max(max_constrained,float(np.max(abs(u[fixed]-d[fixed,12:14]),initial=0)))
  mismatch=max(mismatch,float(np.max(abs(target[fixed]-d[fixed,12:14]),initial=0)))
 assert np.all(owner>=0),'surface coverage failure';assert np.isfinite(data).all()
 closure=float(np.max(abs(data[:,0]-data[:,1:].sum(axis=1))));assert closure<1e-10,closure
 result=dict(trace_identity_max=closure,constrained_actual_target_max=max_constrained,constrained_target_analytic_max=mismatch)
 for label,v in [('Un',normal),('Ut',tangent)]:
  d=np.einsum('nki,ni->nk',data,v)
  for j,n in enumerate(['actual','representation','inside_delta','cage_delta','free_delta']):result[label+'_'+n+'_RMS']=float(np.sqrt(w@(d[:,j]**2)))
  result[label+'_discrepancy_RMS']=float(np.sqrt(w@((d[:,0]-d[:,1])**2)))
  result[label+'_actual_sample_max']=float(max(abs(d[:,0])))
 return result,data[:,0],normal,tangent,w

def ordered(d):return d[np.lexsort((d[:,3],d[:,4],d[:,2]))]
def analyze(case):
 meta=json.loads((case/'CASE_META.json').read_text());P=meta['P'];variant=meta['map'];variant='stage002' if variant=='extension' else variant
 m1=load(case,'stage006_m1_rank*.dat',25);m2=load(case,'stage006_m2_rank*.dat',14);cs=load(case,'stage006_coeff_used.dat',8);ls=load(case,'stage006_pressure_lift.dat',11);rows=[];pressure=[]
 assert len(set(cs[:,0]))==len(cs) and len(set(ls[:,0]))==len(ls),'duplicate coefficient or pressure log steps'
 for c in cs:
  step=int(c[0]);co=c[2:];p=ls[ls[:,0]==step];assert len(p)==1,'missing pressure lift';p=p[0];phases=[];trace_by_phase=[]
  for phase in (0,1,2):
   u=m1[(m1[:,0]==step)&(m1[:,1]==phase)];assert len(u)>0,f'missing M1 phase {step}/{phase}'
   assert np.allclose(u[:,7],c[1],rtol=0,atol=1e-11)
   result,vel,n,t,w=trace(u,P,co,variant);trace_by_phase.append(vel);result.update(step=step,time=float(c[1]),phase=phase);rows.append(result)
   if phase==0:
    # Interior tensor nodes only (not global shared boundaries); true local
    # element RHS from native OPGRADT + BFX - OPHX, no norm equivalence claim.
    free=(u[:,5]==0)&(u[:,6]==0)&(u[:,3]>1)&(u[:,3]<P+1)&(u[:,4]>1)&(u[:,4]<P+1)
    result['local_free_rhs_norm']=float(np.linalg.norm((u[:,21:23]-u[:,23:25])[free]));result['local_free_pressure_weak_norm']=float(np.linalg.norm((u[:,21:23]-u[:,19:21])[free]));result['local_free_bfx_bfy_norm']=float(np.linalg.norm(u[free,19:21]));result['local_free_Hu_norm']=float(np.linalg.norm(u[free,23:25]));result['local_free_Hmass_model_norm']=float(np.linalg.norm((u[:,10:12]*u[:,16:17]*u[:,18:19])[free]));result['local_free_node_count']=int(free.sum())
   else:
    for label,v in [('Un',n),('Ut',t)]:result[label+'_phase_delta_RMS']=float(np.sqrt(w@(np.sum((vel-trace_by_phase[-2])*v,axis=1)**2)))
  a=ordered(m2[(m2[:,0]==step)&(m2[:,1]==0)]);b=ordered(m2[(m2[:,0]==step)&(m2[:,1]==2)]);assert len(a)>0 and a.shape==b.shape and np.array_equal(a[:,2:7],b[:,2:7]) and np.allclose(a[:,8:10],b[:,8:10],atol=1e-13,rtol=0)
  deep=(a[:,5]==1)&(a[:,6]==0);cage=a[:,6]==1;z,r=a[:,8:10].T/A;expected=core_pressure(z[deep],r[deep],co,p[7],2)-p[6];actual=b[deep,10]
  norm=lambda x:float(np.max(abs(x),initial=0))
  pressure.append(dict(step=step,time=float(c[1]),active=int(p[1]),rc=float(p[7]),deep_cut_count=int(deep.sum()),global_deep_count=int(p[3]),global_cage_count=int(p[2]),deep_actual_target_max=norm(actual-expected),deep_delta_max=norm(actual-a[deep,10]),deep_lift_identity_max=norm(actual-a[deep,10]-b[deep,13]/p[5]),cage_actual_target_max=norm(b[cage,10]-(a[cage,11]-p[6])),cage_lift_identity_max=norm(b[cage,10]-a[cage,10]-b[cage,13]/p[5]),global_cage_kernel_match=float(p[10])))
 # Ensure rows have union of field names.
 fields=list(dict.fromkeys(k for row in rows for k in row));
 for fn,data,keys in [('wall_decomposition006.csv',rows,fields),('pressure_closure006.csv',pressure,list(pressure[0]))]:
  with (case/fn).open('w') as f:wr=csv.DictWriter(f,fieldnames=keys);wr.writeheader();wr.writerows(data)
 expected={x for x in [1,2,10,25,meta['numSteps']] if x<=meta['numSteps']}|set(range(250,meta['numSteps']+1,250));missing=sorted(expected-set(cs[:,0].astype(int)));return dict(case=case.name,steps=len(cs),missing_steps=missing,last_step=int(cs[-1,0]),last_wall=rows[-1],last_pressure=pressure[-1],scope='actual cut elements and phase-resolved traces; no global assembled inverse or BF error',integrity_only=not missing)

def main():
 p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('collected'));a=p.parse_args();out=[]
 for case in sorted(x for x in a.root.iterdir() if x.is_dir()):
  try:out.append(analyze(case))
  except Exception as e:out.append(dict(case=case.name,blocked=repr(e),integrity_only=False))
 (a.root/'stage006_analysis.json').write_text(json.dumps(out,indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
