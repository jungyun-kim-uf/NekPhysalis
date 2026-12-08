#!/usr/bin/env python3
"""Independent live scalar-product/coeff replay and projection trace audit.
Stage005 diagnostic only; final physical gates not relaxed.
"""
import argparse,csv,json,math
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from replay004 import products
A=.005;NU=1e-4;MU=1e-4;Q=1.14

def coeff(prod):
    n=np.arange(1,4,dtype=float); inv=1/Q
    ap=(1-.5*n*(2*n-1)/(n+1)*inv**(2*n+1))*Q**n
    bp=-n*(2*n-1)*(2*n+1)/(n+1)*inv**(n+1)
    au=.25*n*(2*(n+3)/(2*n+3)+(n-2-n*(2*n+1)/(2*n+3)*inv**2)*inv**(2*n+1))*Q**(n+1)
    bu=n*(n+1+.5*((n-2)*(2*n+1)*Q**2-n*(2*n-1))*inv**(2*n+1))*Q**(n-1)
    det=ap*bu-au*bp; ps=A*A/(MU*NU)*prod[:,0]; us=A/NU*prod[:,1]
    return np.stack([(ps*bu-us*bp)/det,(ap*us-au*ps)/det],axis=1)

def matrix(path,width):
    a=np.loadtxt(path,ndmin=2);assert a.shape[1]==width and len(a)>0 and np.isfinite(a).all(),str(path);return a

def group(a,n):
    if len(a)%n:raise ValueError('incomplete log group')
    return a.reshape(-1,n,a.shape[1])

def sampling(case):
    meta=json.loads((case/'CASE_META.json').read_text()); active=int(meta['sampling']=='native'); m,w=leggauss(48); coord=A*Q*np.c_[m,np.sqrt(1-m*m)]; phase={}
    for l in (case/'stage004_coeff_phase.dat').read_text().splitlines():
        if len(l.split())==11:
            b=np.array(list(map(float,l.split()))); phase.setdefault(int(b[0]),[]).append(b)
    rows=[];seen=set()
    for a in group(matrix(case/'stage005_sampling.dat',12),48):
        st=int(a[0,0]);assert st not in seen and np.all(a[:,0]==st) and np.all(a[:,2]==active) and np.array_equal(a[:,1],np.arange(1,49));seen.add(st)
        assert np.max(abs(a[:,4:6]-coord))<1e-13, 'sampling coordinates mismatch';assert np.max(abs(a[:,3]-st*meta['dt']))<1e-9
        old,new=a[:,6:9],a[:,9:12]; po,pn=products(m,w,old),products(m,w,new); co,cn=coeff(po),coeff(pn); cvel=coeff(np.c_[po[:,0],pn[:,1]]);cpres=coeff(np.c_[pn[:,0],po[:,1]])
        rec=np.array(phase[st]);assert rec.shape==(3,11) and np.array_equal(rec[:,1],[1,2,3]); pr=pn if active else po; cr=cn if active else co
        pe=np.max(abs(pr-rec[:,8:10])/np.maximum(1,abs(rec[:,8:10]))); ce=np.max(abs(cr-rec[:,6:8])/np.maximum(1,abs(rec[:,6:8])))
        for j in range(3):rows.append(dict(step=st,time=a[0,3],mode=j+1,active=active,velocity_sample_RMS=float(np.sqrt(w@np.sum((new[:,:2]-old[:,:2])**2,axis=1)/2)),pressure_gf_sample_RMS=float(np.sqrt(w@((new[:,2]-old[:,2])-np.average(new[:,2]-old[:,2],weights=w))**2/2)),old_P=co[j,0],old_Phi=co[j,1],native_P=cn[j,0],native_Phi=cn[j,1],delta_P_velocity=cvel[j,0]-co[j,0],delta_Phi_velocity=cvel[j,1]-co[j,1],delta_P_pressure=cpres[j,0]-co[j,0],delta_Phi_pressure=cpres[j,1]-co[j,1],product_replay_rel=float(pe),coeff_replay_rel=float(ce)))
    expected=set(range(0, min(meta['numSteps'],10)+1))|set(range(25,meta['numSteps']+1,25))|{meta['numSteps']};return rows,sorted(expected-seen)

def wall(case):
    meta=json.loads((case/'CASE_META.json').read_text());n=192;theta=np.pi*(np.arange(n)+.5)/n;normal=np.c_[np.cos(theta),np.sin(theta)];tan=np.c_[-normal[:,1],normal[:,0]];w=np.sin(theta);w/=w.sum();rows=[]
    a=group(matrix(case/'stage005_wall_phase.dat',8),n)
    if len(a)%2:raise ValueError('unpaired projection log')
    for b,c in zip(a[::2],a[1::2]):
        st=int(b[0,0]);assert np.all(b[:,0]==st) and np.all(c[:,0]==st) and np.all(b[:,1]==0) and np.all(c[:,1]==1);assert np.array_equal(b[:,2],np.arange(1,n+1)) and np.array_equal(c[:,2],b[:,2]);assert np.max(abs(b[:,4:6]-A*normal))<1e-13 and np.max(abs(c[:,4:6]-A*normal))<1e-13;assert np.max(abs(b[:,3]-st*meta['dt']))<1e-9 and np.max(abs(c[:,3]-b[:,3]))<1e-12
        d=dict(step=st,time=b[0,3]);
        for label,v in [('normal',normal),('tangent',tan)]:
            pre=np.sum(b[:,6:8]*v,axis=1);post=np.sum(c[:,6:8]*v,axis=1);delta=post-pre
            for key,z in [('pre',pre),('post',post),('delta',delta)]:d[label+'_'+key+'_RMS']=float(np.sqrt(w@(z*z)));d[label+'_'+key+'_max']=float(np.max(abs(z)))
            d[label+'_cross']=float(2*w@(pre*delta));d[label+'_balance']=float(w@(post*post)-w@(pre*pre)-w@(delta*delta)-2*w@(pre*delta))
        rows.append(d)
    return rows

def writecsv(path,rows):
    if rows:
        with path.open('w') as f:c=csv.DictWriter(f,fieldnames=rows[0].keys());c.writeheader();c.writerows(rows)

def main():
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,default=Path('collected'));a=p.parse_args();root=a.root;out=[]
    for case in sorted(x for x in root.iterdir() if x.is_dir()):
        status={'case':case.name,'pass_sampling_integrity':False,'physical_acceptance':False}
        try:
            sr,missing=sampling(case);writecsv(case/'sampling_replay.csv',sr);status.update(sampling_last_step=max(x['step'] for x in sr),missing_sample_steps=missing,max_product_replay_rel=max(x['product_replay_rel'] for x in sr),max_coeff_replay_rel=max(x['coeff_replay_rel'] for x in sr),pass_sampling_integrity=not missing and max(x['product_replay_rel'] for x in sr)<1e-10 and max(x['coeff_replay_rel'] for x in sr)<1e-10)
        except Exception as e:status['sampling_error']=str(e)
        try:
            wr=wall(case);writecsv(case/'wall_projection_replay.csv',wr);status['projection_pairs']=len(wr);status['projection_last_step']=max(x['step'] for x in wr);status['projection_last']=wr[-1]
        except Exception as e:status['projection_error']=str(e)
        try:
            r=json.loads((case/'probe_metrics/report.json').read_text());f=[v for v in r['fields'] if v['step']==r['meta']['numSteps']];assert len(f)==1;v=f[0];status.update(final_wall={k:v[k] for k in ['Un_RMS','Ut_RMS','Un_sample_max','Ut_sample_max','absolute_flux_normalized','surface_div_RMS_a_Uinf','near_shell_div_RMS_a_Uinf','raw_surface_Cd_total']},pass_wall_thresholds=all(v[k]<=lim for k,lim in [('Un_RMS',1e-4),('Ut_RMS',1e-4),('Un_sample_max',1e-3),('Ut_sample_max',1e-3)]))
        except Exception as e:status['final_field_error']=str(e)
        out.append(status)
    (root/'stage005_analysis.json').write_text(json.dumps({'cases':out,'scope':'sampling and correction replay, short trajectories only; physical acceptance not granted by this analyzer'},indent=2));print(json.dumps(out,indent=2))
if __name__=='__main__':main()
