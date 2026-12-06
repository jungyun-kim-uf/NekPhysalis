#!/usr/bin/env python3
"""Reproduce BF preflight from the verified archived reference and O1 Q64 samples."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from threadpoolctl import threadpool_limits
import transport_U as u
sp=u.sp
HASH={1.1:"b21652c942ce86d2e6b35e174ceda8a04b69b967b4c1cb3d60874f74cb8ab802",
1.14:"f20f187634785e248f8d2726f4c8e2936d9c93894cd11a86e4769a452410b855",
1.2:"d3212341459e7f77157b8cba1527c0ab6d9b18cd9639d13a9f247e7f0b4ca895"}
def main(args):
    assert sp.sha(args.reference)=="f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350"
    with np.load(args.reference,allow_pickle=False) as b:
        grid=b["grid"].copy();vals=b["data"].copy();mu=b["mu"].copy();w=b["w"].copy()
        assert b["valid"].all()
        v,_=sp.wall_values(b["wall"],mu,w);ref=(mu,w,v[:,2:5],grid,vals)
    mask=(grid[:,3]==1)|(grid[:,3]==2)
    g=grid[mask];a=vals[mask];rr=np.round(np.hypot(*g[:,:2].T),10)
    rs=np.r_[1.,np.unique(rr)];forces=[np.zeros((5,2))]
    for q in rs[1:]:
        sel=rr==q;gg=g[sel];vv=a[sel];s=np.hypot(*gg[:,:2].T)
        mm=gg[:,0]/s;st=gg[:,1]/s;ww=gg[:,2]*2/gg[:,2].sum()
        assert len(gg)==128 and np.all(ww>0)
        az=vv[:,0]*vv[:,3]+vv[:,1]*vv[:,4]
        ar=vv[:,0]*vv[:,5]+vv[:,1]*vv[:,6]
        forces.append(u.FS*u.project(mm,ww,mm*az+st*ar,-st*az+mm*ar))
    forces=np.array(forces)
    sol=u.integrate(CubicSpline(rs,forces,axis=0))
    res={"scope":__doc__,"reference_sha256":sp.sha(args.reference),"selftest":u.selftest(),
         "radial_samples":rs.tolist(),"source":"archived BF P24 common interpolation, not new binary interpolation",
         "temporal_note":"convective only, wall force assumed zero for fixed no-slip","shells":{}}
    for q in (1.1,1.14,1.2):
        fp=Path(__file__).parent/"bf_shells"/f"shell_{q}_Q64.npz"
        assert sp.sha(fp)==HASH[q]
        with np.load(fp,allow_pickle=False) as a:
            m,w,dat=a["mu"],a["w"],a["BF"]
            cc=u.extract(q,m,w,dat[:,:3]);c=u.extract(q,m,w,dat[:,:3]-u.particular(m,sol(q)))
            assert np.linalg.norm(cc-a["coeff"])/np.linalg.norm(cc)<1e-10
        sel=grid[:,3]==1;xy=grid[sel,:2]
        res["shells"][str(q)]={"original":u.metrics(cc,ref),"corrected":u.metrics(c,ref),
                               "corrected_coeff":c.tolist(),"raw_coeff":cc.tolist(),
                               "composite_near_wall":u.errors(vals[sel,:3],sp.lamb(*xy.T,c,True)+u.particular_points(xy,sol),grid[sel,2])}
    args.out.parent.mkdir(parents=True,exist_ok=True)
    with args.out.open("x") as out:json.dump(res,out,indent=2,allow_nan=False)
    print("Stored BF diagnostic complete",args.out)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--reference",required=True,type=Path);p.add_argument("--out",required=True,type=Path)
    with threadpool_limits(limits=1):main(p.parse_args())
