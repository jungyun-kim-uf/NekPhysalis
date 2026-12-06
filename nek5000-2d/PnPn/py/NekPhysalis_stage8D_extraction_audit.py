#!/usr/bin/env python3
"""H31: read-only replay of N13 scalar products. No solver or case modifications."""
import argparse, hashlib, json, csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre

SHA="ce4d8a21c24375f97c566057d5cf1bf399a77b9eb32bde5ac085e57258c0fb62"
A=.005
NU=1e-4
MU=1e-4
Q=1.14

def mat(n,r):
 a=1/r
 ap=(1-.5*n*(2*n-1)/(n+1)*a**(2*n+1))*r**n
 bp=-n*(2*n-1)*(2*n+1)/(n+1)*a**(n+1)
 au=.25*n*(2*(n+3)/(2*n+3)+(n-2-n*(2*n+1)/(2*n+3)*a*a)*a**(2*n+1))*r**(n+1)
 bu=n*(n+1+.5*((n-2)*(2*n+1)*r*r-n*(2*n-1))*a**(2*n+1))*r**(n-1)
 ar=n/(2*(2*n+3))*r**(n+1)-.25*n*r**(-n)+.25*n*(2*n+1)/(2*n+3)*r**(-n-2)
 br=n*r**(n-1)-.5*n*(2*n+1)*r**(-n)+.5*n*(2*n-1)*r**(-n-2)
 return np.array([[ap,bp],[au,bu],[ar,br]])


def basis(x,n):
    l=Legendre.basis(n)
    f=np.sqrt((2*n+1)/(4*np.pi))
    return f*l(x),-f*np.sqrt(1-x*x)*l.deriv()(x)

def moments(x,w,z,r,p,n):
    y,dy=basis(x,n)
    st=np.sqrt(1-x*x)
    ut=-z*st+r*x
    un=z*x+r*st
    return 2*np.pi*np.array([
        A*A/(MU*NU)*np.dot(w*y,p-np.average(p,weights=w)),
        A/NU*np.dot(w*dy,ut),
        A/NU*np.dot(w*y,un)])

def field(x,c,q):
    p=np.zeros_like(x); ut=p.copy(); un=p.copy()
    for n,v in enumerate(c,1):
        y,dy=basis(x,n)
        m=mat(n,q)@v
        p+=MU*NU/A**2*m[0]*y
        ut+=NU/A*m[1]/(n*(n+1))*dy
        un+=NU/A*m[2]*y
    st=np.sqrt(1-x*x)
    return np.column_stack((un*x-ut*st,un*st+ut*x,p))

def selftest():
    x,w=leggauss(48)
    c=np.random.default_rng(41).normal(size=(8,2))*100
    f=field(x,c,Q)
    err=max(np.linalg.norm(np.linalg.solve(mat(n,Q)[:2],
         moments(x,w,*f.T,n)[:2])-c[n-1]) for n in range(1,9))
    radial=max(abs((mat(n,Q)@c[n-1])[2]-moments(x,w,*f.T,n)[2])
               for n in range(1,9))
    wall=np.max(abs(field(x,c,1.)[:,:2]))
    assert err<1e-8 and radial<1e-8 and wall<1e-10
    return dict(coefficient_max_abs=float(err),radial_moment_max_abs=float(radial),
                wall_velocity_max_abs=float(wall))

def load(path,ncol):
    a=np.loadtxt(path,ndmin=2)
    if a.shape[1]!=ncol or not np.isfinite(a).all():
        raise ValueError(f"Invalid columns or nonfinite values: {path}, {a.shape}")
    if not np.equal(a[:,:2],np.round(a[:,:2])).all():
        raise ValueError(f"Noninteger step or index: {path}")
    return a

def rms(w,x):
    return float(np.sqrt(np.dot(w,x*x)/sum(w)))

def metrics(x,w,f,pred):
    d=f-pred
    d[:,2]-=np.average(d[:,2],weights=w)
    st=np.sqrt(1-x*x)
    return dict(velocity_rms=float(np.sqrt(np.dot(w,np.sum(d[:,:2]**2,axis=1))/sum(w))),
                radial_rms=rms(w,d[:,0]*x+d[:,1]*st),
                tangential_rms=rms(w,-d[:,0]*st+d[:,1]*x),
                pressure_gf_rms=rms(w,d[:,2]))

def audit(case,out):
    paths=[case/k for k in ("set.usr","ne_samples.dat","ne_coeff_history.dat")]
    hashes={p.name:hashlib.sha256(p.read_bytes()).hexdigest() for p in paths}
    if hashes["set.usr"]!=SHA: raise ValueError("N13 source hash mismatch")
    s=load(paths[1],11); h=load(paths[2],8)
    x,w=leggauss(48)
    result=dict(scope="frozen numerical samples; not CFD or BF validation",input_sha256=hashes,
                selftest=selftest(),a=A,nu=NU,mu=MU,q_over_a=Q,steps=[],skipped=[])
    rows=[]
    for step in sorted(set(s[:,0].astype(int))):
        ss=s[s[:,0]==step]; hh=h[h[:,0]==step]
        if len(ss)!=48 or len(hh)!=3:
            raise ValueError(f"Ambiguous/missing samples or history at step {step}: {len(ss)}, {len(hh)}")
        ss=ss[np.argsort(ss[:,1])]; hh=hh[np.argsort(hh[:,1])]
        if not np.array_equal(ss[:,1],np.arange(1,49)) or not np.array_equal(hh[:,1],np.arange(1,4)):
            raise ValueError(f"Bad sample/mode indices at {step}")
        if max(np.max(abs(ss[:,3]-x)),np.max(abs(ss[:,4]-w)))>1e-12:
            raise ValueError(f"GL48 mismatch at {step}")
        if np.max(abs(ss[:,2]-hh[0,2]))>1e-10 or np.max(abs(hh[:,2]-hh[0,2]))>1e-10:
            raise ValueError(f"Time mismatch at {step}")
        native=ss[:,8:11]; legacy=ss[:,5:8]
        rec=dict(step=int(step),time=float(hh[0,2]),native_vs_legacy=metrics(x,w,native,legacy),
                 orders={})
        for label,f in (("native",native),("legacy",legacy)):
            cs=[]; radial=[]; alt=[]
            for n in range(1,9):
                m=mat(n,Q); b=moments(x,w,*f.T,n)
                c=np.linalg.solve(m[:2],b[:2])
                c2=np.linalg.solve(m[[0,2]],b[[0,2]])
                cs.append(c); alt.append(c2)
                radial.append(float((m@c)[2]-b[2]))
                rows.append([step,label,n,*c,*c2,*b,radial[-1],np.linalg.cond(m[:2]),np.linalg.cond(m[[0,2]])])
            cs=np.array(cs); alt=np.array(alt)
            rec[label+"_radial_holdout_moments"]=radial
            if label=="native":
                ref=hh[:,4:6]
                rec["raw_replay_max_abs"]=float(np.max(abs(cs[:3]-ref)))
                rec["raw_replay_relative"]=float(np.linalg.norm(cs[:3]-ref)/max(np.linalg.norm(ref),1e-30))
                rec["raw_replay_pass"]=bool(np.allclose(cs[:3],ref,rtol=1e-8,atol=1e-8))
                rec["committed_HN3_fit"]=metrics(x,w,f,field(x,hh[:,6:8],Q))
            rec["orders"][label]={str(n):dict(pressure_tangent=metrics(x,w,f,field(x,cs[:n],Q)),
                         pressure_radial=metrics(x,w,f,field(x,alt[:n],Q))) for n in (3,4,5,6,8)}
        result["steps"].append(rec)
    if not result["steps"]: raise ValueError("No samples")
    result["raw_replay_pass"]=all(r["raw_replay_pass"] for r in result["steps"])
    result["final_step_present"]=any(r["step"]==40000 for r in result["steps"])
    out.mkdir(parents=True,exist_ok=False)
    (out/"extraction_audit.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    with (out/"mode_moments.csv").open("w",newline="") as fp:
        wr=csv.writer(fp); wr.writerow(["step","sampling","n","P_pt","Phi_pt","P_pr","Phi_pr","b_pressure","b_tangent","b_radial","radial_holdout","cond_pt","cond_pr"]);wr.writerows(rows)
    print("raw replay:",result["raw_replay_pass"],"final step:",result["final_step_present"])
    print(out)
    return 0 if result["raw_replay_pass"] and result["final_step_present"] else 2

def main():
    p=argparse.ArgumentParser()
    p.add_argument("--case",type=Path)
    p.add_argument("--out",type=Path)
    p.add_argument("--selftest",action="store_true")
    a=p.parse_args()
    if a.selftest:
        print(json.dumps(selftest(),indent=2));return 0
    if a.case is None or a.out is None:p.error("--case and --out required")
    return audit(a.case,a.out)

if __name__=="__main__":raise SystemExit(main())
