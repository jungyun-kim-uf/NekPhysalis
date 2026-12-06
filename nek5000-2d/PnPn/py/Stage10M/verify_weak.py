#!/usr/bin/env python3
"""Independent continuum manufactured stress/traction and pressure-gauge closure.
No discrete matrix times nodal exact solution is used for the reference."""
import argparse,json
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
import Stage10A as a
import Stage10E as e

def run(d,orders):
    P=a.Patch();n=P.n;k=a.NU/a.A
    N=P.assemble("native",9)
    _,_,_,mask,*_=e.audit_source(d,P,N)
    _,_,iv=e.fixed_indices(P,mask)
    c=np.array([-200.,400.,100.,-40.,-30.,5.,4.,-1.,2.,-.2])
    out={}
    for Q in orders:
        V=np.zeros(2*n);Bdy=np.zeros(2*n)
        Gvol=np.zeros(2*n);Gbdy=np.zeros(2*n)
        for el,z,r,w,B,DZ,DR,rat in P.parts("fluid",Q):
            ids=el["ids"]
            f,dz,dr=a.exact(z,r,c)
            zz=2*k*dz[:,0]-f[:,2]
            rr=2*k*dr[:,1]-f[:,2]
            zr=k*(dr[:,0]+dz[:,1])
            tt=2*k*f[:,1]/r-f[:,2]
            V[ids]+=DZ.T@(w*zz)+DR.T@(w*zr)
            V[n+ids]+=DZ.T@(w*zr)+DR.T@(w*rr)+rat.T@(w*tt)
            Gvol[ids]-=DZ.T@w
            Gvol[n+ids]-=(DR+rat).T@w
        z,r,w=P.wall(max(96,2*Q))
        f,dz,dr=a.exact(z,r,c)
        tz=z*(2*k*dz[:,0]-f[:,2])+r*k*(dr[:,0]+dz[:,1])
        tr=z*k*(dr[:,0]+dz[:,1])+r*(2*k*dr[:,1]-f[:,2])
        for el in P.els:
            if not el["cut"]:continue
            ii=z<0 if el["i"]==1 else z>=0
            ids=el["ids"];B,_,_=P.basis(el,z[ii],r[ii])
            Bdy[ids]+=B.T@(w[ii]*tz[ii])
            Bdy[n+ids]+=B.T@(w[ii]*tr[ii])
            Gbdy[ids]-=B.T@(w[ii]*z[ii])
            Gbdy[n+ids]-=B.T@(w[ii]*r[ii])
        norm=np.linalg.norm
        out[str(Q)]={"analytic_weak_stress_relative":float(norm((V+Bdy)[iv])/max(norm(V[iv])+norm(Bdy[iv]),1e-30)),
            "constant_pressure_gauge_relative":float(norm((Gvol+Gbdy)[iv])/max(norm(Gvol[iv])+norm(Gbdy[iv]),1e-30)),
            "scope":"exact analytical Stokes stress on physical cut domain and sphere flux; manufactured BDF mass cancels analytic load"}
    return out

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--d",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--threads",type=int,default=32)
    x=p.parse_args()
    with threadpool_limits(limits=x.threads):
        result=run(x.d,(24,32,48,64))
    with x.out.open("x") as f:json.dump(result,f,indent=2)
    print(json.dumps(result,indent=2))
    if result["64"]["analytic_weak_stress_relative"]>1e-7 or result["64"]["constant_pressure_gauge_relative"]>1e-7:
        raise SystemExit("weak closure failed")
