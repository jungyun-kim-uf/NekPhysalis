#!/usr/bin/env python3
"""O1: original scalar-product model diagnostic; BF never enters CFD inputs."""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss,Legendre
import NekPhysalis_stage9P_all_orders as sp
from threadpoolctl import threadpool_limits
sp.ACTIVE_HN=5

def rule(q,n):
    t=np.sqrt(1-1/q**2)
    edges=sorted(set([-1.,-1/q,-t,0.,t,1/q,1.]))
    x,w=leggauss(n)
    return np.vstack([np.c_[.5*(a+b)+.5*(b-a)*x,.5*(b-a)*w] for a,b in zip(edges[:-1],edges[1:])]).T

def extract(q,m,w,data,hn=5):
    r=np.sqrt(1-m*m);ut=-r*data[:,0]+m*data[:,1]
    p=data[:,2]-np.average(data[:,2],weights=w)
    c=[]
    for n in range(1,hn+1):
        L=Legendre.basis(n);s=np.sqrt((2*n+1)/(4*np.pi))
        Y=s*L(m);dY=-s*r*L.deriv()(m)
        rhs=2*np.pi*np.array([sp.A**2/sp.NU**2*np.dot(w*Y,p),sp.A/sp.NU*np.dot(w*dY,ut)])
        c.extend(np.linalg.solve(sp.extraction_matrix(n,q),rhs))
    return np.array(c)

def errors(ref,pred,w):
    d=pred-ref
    return {"velocity_relative":sp.wrms(np.linalg.norm(d[:,:2],axis=1),w)/max(sp.wrms(np.linalg.norm(ref[:,:2],axis=1),w),1e-30),
            "velocity_RMS":sp.wrms(np.linalg.norm(d[:,:2],axis=1),w),
            "pressure_relative":sp.wrms(d[:,2]-np.average(d[:,2],weights=w),w)/max(sp.wrms(ref[:,2]-np.average(ref[:,2],weights=w),w),1e-30)}

def wall_errors(ref,L,w):
    d=L-ref
    return {"pressure_relative":sp.wrms(d[:,0],w)/sp.wrms(ref[:,0],w),
            "shear_relative":sp.wrms(d[:,1],w)/sp.wrms(ref[:,1],w),
            "traction_relative":sp.wrms(np.linalg.norm(d[:,1:],axis=1),w)/sp.wrms(np.linalg.norm(ref[:,1:],axis=1),w)}

def selftest():
    c=np.array([-200.,400.,100.,-40.,-30.,5.,4.,-1.,2.,-.2])
    errs=[]
    for q in (1.05,1.10,1.14,1.20):
        m,w=rule(q,32);d=sp.lamb(q*m,q*np.sqrt(1-m*m),c,True)
        d[:,2]+=17.
        errs.append(float(np.linalg.norm(extract(q,m,w,d)-c)/np.linalg.norm(c)))
    m,w=sp.split_rule(16).T
    d=sp.lamb(1.14*m,1.14*np.sqrt(1-m*m),c,True)
    e=np.linalg.norm(extract(1.14,m,w,d)-sp.raw_from_rule(m,w,*d.T))/np.linalg.norm(c)
    assert max(errs+[e])<1e-10,(errs,e)
    return {"synthetic_recovery_relative":errs,"original_QE16_formula_relative":float(e)}

def main(x):
    tests=selftest()
    f=sp.Field(x.bf)
    sp.req(f.n==25 and abs(f.time-.4)<1e-8 and not f.affine,"expected curved BF P24 t=0.4 XUP")
    m,w=sp.gauss_wall();wd,geo=f.bf_wall(m)
    v,_=sp.wall_values(wd,m,w);ref=v[:,2:5]
    sp.req(max(sp.wrms(v[:,0],w),sp.wrms(v[:,1],w))<1e-6,"BF wall velocity sanity")
    # Independent archived near-wall volume sample: no fitting or CFD input.
    import NekPhysalis_stage9R_combined_32 as sr
    sr.validate_bf(x.reference)
    with np.load(x.reference) as b:
        grid=b["grid"];vals=b["data"];mask=grid[:,3]==1
        near=grid[mask];nearval=vals[mask,:3]
        oldwall,_=sp.wall_values(b["wall"],b["mu"],b["w"])
        sp.req(np.max(abs(v[:,2:5]-oldwall[:,2:5]))<2e-5,"BF wall differs from archived reference")
    report={"scope":__doc__,"CFD_steps":0,"BF_sha256":sp.sha(x.bf),"BF_time":f.time,"geometry":geo,"selftest":tests,"radii":{}}
    x.out.mkdir(parents=True,exist_ok=False)
    for q in (1.05,1.10,1.14,1.20):
        prev=None
        for n in (16,32,64):
            m1,w1=rule(q,n);xy=q*np.c_[m1,np.sqrt(1-m1*m1)]
            d,valid=f.curved_sample(xy)
            sp.req(valid.all(),f"BF sampling failure q={q} Q={n}, missing {sum(~valid)}")
            c=extract(q,m1,w1,d)
            L,_=sp.lamb_wall(m,c,w)
            row={"coeff":c.tolist(),"matrix_condition_by_mode":[float(np.linalg.cond(sp.extraction_matrix(k,q))) for k in range(1,6)],
                 "wall":wall_errors(ref,L,w),"near_wall":errors(nearval,sp.lamb(near[:,0],near[:,1],c,True),near[:,2]),
                 "shell":errors(d[:,:3],sp.lamb(*xy.T,c,True),w1),
                 "coefficient_change_from_previous_Q":None if prev is None else float(np.linalg.norm(c-prev)/max(np.linalg.norm(c),1e-30))}
            report["radii"].setdefault(str(q),{})[str(n)]=row
            prev=c
            np.savez(x.out/f"shell_{q}_Q{n}.npz",xy=xy,mu=m1,w=w1,BF=d,coeff=c)
            (x.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
            print(q,n,row["wall"],flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--bf",type=Path,required=True);p.add_argument("--reference",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    with threadpool_limits(limits=32): main(p.parse_args())
