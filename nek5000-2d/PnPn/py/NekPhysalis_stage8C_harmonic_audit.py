#!/usr/bin/env python3
"""Read-only Stage 8C harmonic error decomposition of Stage8B V3 output.
Requires NumPy. No CFD, no coefficient feedback, no modification of inputs.
"""
import argparse, csv, io, json, tarfile
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import legvander, Legendre

def audit(a, nmax):
    th=np.deg2rad(a["theta_deg"]); x=np.cos(th)
    w=a["area_weight_m2"]; W=w.sum(); sw=np.sqrt(w)
    if not np.isfinite(np.column_stack([a[k] for k in a.dtype.names])).all() or np.any(w<=0):
        raise ValueError("invalid samples")
    if len(a)!=768 or abs(W/(4*np.pi*.005**2)-1)>1e-6:
        raise ValueError("expected complete ideal-sphere quadrature")
    def rms(y): return float(np.sqrt(np.dot(w,y*y)/W))
    rows=[]; curves={"theta_deg":a["theta_deg"],"weight":w}
    for label, bk, lk in [("pressure","p_BF_gf","p_Lamb_gf"),("shear","shear_BF","shear_Lamb")]:
        b=a[bk].copy(); l=a[lk].copy()
        if label=="pressure":
            b-=np.dot(w,b)/W; l-=np.dot(w,l)/W
        curves[label+"_BF"]=b; curves[label+"_Lamb"]=l
        for N in range(1,nmax+1):
            if label=="pressure":
                B=legvander(x,N)[:,1:]; B-=np.average(B,axis=0,weights=w)
            else:
                B=np.column_stack([np.sin(th)*Legendre.basis(j).deriv()(x) for j in range(1,N+1)])
            def fit(y):
                c,_,rank,s=np.linalg.lstsq(sw[:,None]*B,sw*y,rcond=None)
                if rank!=N: raise ValueError("rank deficient")
                return B@c,c,float(s[0]/s[-1])
            bf,bc,cond=fit(b); lf,lc,_=fit(l)
            e=b-l; denom=rms(b)
            if denom==0: raise ValueError("zero reference norm")
            r={"quantity":label,"HN":N,"actual_relative":rms(e)/denom,
               "BF_best_fit_relative":rms(b-bf)/denom,
               "Lamb_outside_span_relative":rms(l-lf)/denom,
               "in_span_mismatch_relative":rms(bf-lf)/denom,
               "out_of_span_mismatch_relative":rms((b-bf)-(l-lf))/denom,
               "pythagorean_defect":abs(rms(e)**2-rms(bf-lf)**2-rms((b-bf)-(l-lf))**2)/denom**2,
               "BF_coefficients":bc.tolist(),"Lamb_coefficients":lc.tolist(),"weighted_basis_condition":cond}
            rows.append(r)
            if N in (3,5,8,nmax): curves[label+"_BF_fit_HN"+str(N)]=bf
        i=int(np.argmax(abs(b-l)))
        curves[label+"_error"]=l-b
    return rows,curves

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",required=True);p.add_argument("--out",required=True);p.add_argument("--nmax",type=int,default=12)
    args=p.parse_args()
    if not 3<=args.nmax<=24: p.error("nmax must be 3..24")
    out=Path(args.out)
    results={}
    with tarfile.open(args.archive,"r:*") as t:
        for k in ("00","01"):
            for phase in ("matchedN13","finalN13"):
                suffix=f"wall_{k}_ideal_{phase}.csv"
                names=[m for m in t.getmembers() if m.isfile() and Path(m.name).name==suffix]
                if len(names)!=1: raise ValueError("expected exactly one "+suffix)
                a=np.genfromtxt(io.BytesIO(t.extractfile(names[0]).read()),delimiter=",",names=True)
                rows,curves=audit(a,args.nmax)
                results[suffix]=(rows,curves)
    out.mkdir(parents=True,exist_ok=False)
    report={}
    for name,(rows,curves) in results.items():
        report[name]=rows
        np.savetxt(out/name,np.column_stack(list(curves.values())),delimiter=",",header=",".join(curves),comments="")
    (out/"harmonic_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print(out/"harmonic_audit.json")
if __name__=="__main__": main()
