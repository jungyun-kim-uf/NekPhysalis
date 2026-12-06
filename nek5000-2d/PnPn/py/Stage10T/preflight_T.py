#!/usr/bin/env python3
"""Read-only radial matching audit of actual verified 9R fields.
BF wall data are used for independent evaluation only, never for weights.
"""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
from radial_T import CASES,radial_weights,sampled_coeff
from model_O import rule,extract,wall_errors,errors
sp.ACTIVE_HN=5

def direct_map(src,f,radii):
    z,y=sp.nodes(8);Z,R=np.meshgrid(z,y,indexing="ij")
    xy=np.c_[Z.ravel(),R.ravel()];tree=cKDTree(xy)
    rows=np.vstack([np.loadtxt(p,ndmin=2) for p in sorted(src.glob("sn_nodes_FINAL_r*_t040000.dat")) if p.stat().st_size>200])
    dist,ii=tree.query(rows[:,4:6]/sp.A)
    sp.req(rows.shape==(162,22) and dist.max()<1e-9,"native mask data")
    masks=np.zeros((len(xy),2),int)
    for k,row in zip(ii,rows):masks[k]=np.maximum(masks[k],row[10:12].astype(int))
    inside=masks[:,0]>0;cage=masks[:,1]>0
    sp.req(inside.sum()==96 and cage.sum()==23,"native mask counts")
    G=v.parse_map((src/"set.usr").read_text(),8).reshape(-1,2,10)
    E=np.zeros_like(G);s=np.hypot(*xy.T);ext=s>1-1e-12
    for k,c in enumerate(np.eye(10)):E[ext,:,k]=sp.lamb(*xy[ext].T,c)
    s0=v.read_s0(src);I=inside.reshape(17,9);cross=np.zeros_like(I)
    cross[:-1,:]|=I[:-1,:]!=I[1:,:];cross[1:,:]|=I[:-1,:]!=I[1:,:]
    cross[:,:-1]|=I[:,:-1]!=I[:,1:];cross[:,1:]|=I[:,:-1]!=I[:,1:]
    pc=(cross&I).ravel()
    sp.req(abs(s[pc].min()-s0)<1e-10,"pressure cage geometry")
    gx,gw=np.polynomial.legendre.leggauss(32)
    wy=sp.weights(y,(gx+1)/2).T@(gw*(gx+1)/4)
    wz0=sp.weights(z[:9],(gx-1)/2).T@(gw/2)
    wz=np.r_[wz0[:-1],wz0[-1]+wz0[0],wz0[1:]]
    mass=(wz[:,None]*wy).ravel()
    Pmat=np.column_stack([v.core_pressure(*xy.T,c,s0) for c in np.eye(10)])
    Panch=Pmat-np.average(Pmat[pc],axis=0,weights=mass[pc])
    def stats(K):
        return {"norm2":float(np.linalg.norm(K,2)),
                "spectral_radius":float(max(abs(np.linalg.eigvals(K)))),
                "relaxed_spectral_radius":float(max(abs(np.linalg.eigvals(.99*np.eye(10)+.01*K))))}
    out={};Ks={}
    for q in radii:
        m,w=rule(q,16);sh=q*np.c_[m,np.sqrt(1-m*m)]
        _,ek=f.tree.query(sh*sp.A);W=np.zeros((len(m),len(xy)))
        for k in np.unique(ek):
            sel=ek==k;zz=f.center[k,0]/sp.A+z[:9]+.5
            rr=f.center[k,1]/sp.A+y-.5 if abs(f.center[k,1]/sp.A-.5)<1e-8 else f.center[k,1]/sp.A+f.x/2
            z2,r2=np.meshgrid(zz,rr,indexing="ij")
            dd,jj=tree.query(np.c_[z2.ravel(),r2.ravel()])
            ww=np.einsum("qi,qj->qij",sp.weights(zz,sh[sel,0]),sp.weights(rr,sh[sel,1])).reshape(sel.sum(),-1)
            for j in np.where(dd<1e-8)[0]:W[sel,jj[j]]+=ww[:,j]
        uv=np.einsum("ij,jkl->ikl",W[:,inside],G[inside])+np.einsum("ij,jkl->ikl",W[:,cage],E[cage])
        pp=W[:,inside]@Panch[inside]
        K=np.column_stack([extract(q,m,w,np.c_[uv[:,:,i],pp[:,i]]) for i in range(10)])
        Ks[q]=K
        out[str(q)]={"velocity_cage_abs_basis_sum_RMS":float(np.sqrt(w@np.sum(abs(W[:,cage]),axis=1)**2/2)),
                     "interior_abs_basis_sum_RMS":float(np.sqrt(w@np.sum(abs(W[:,inside]),axis=1)**2/2)),
                     "direct":stats(K)}
    return {"scope":"frozen free nodes, fixed pressure-cage mean, cut-element contributions only; NOT full dynamic Jacobian",
            "radii":out,
            "candidates":{name:stats(sum(w*Ks[q] for q,w in zip(qs,radial_weights(qs)))) for name,qs in CASES.items()}}

def main(base,out):
    src,manifest,bf,comm=v.verify_base(base)
    with np.load(bf,allow_pickle=False) as a:
        m,w=a["mu"].copy(),a["w"].copy()
        wv,_=sp.wall_values(a["wall"],m,w);ref=wv[:,2:5]
        grid=a["grid"].copy();data=a["data"].copy()
    sel=grid[:,3]==1
    def metric(c):
        L,_=sp.lamb_wall(m,c,w)
        e=wall_errors(ref,L,w)
        e["near_wall"]=errors(data[sel,:3],sp.lamb(*grid[sel,:2].T,c,True),grid[sel,2])
        return e
    radii=(1.05,1.10,1.12,1.14,1.16,1.18,1.20)
    outdata={"scope":__doc__,"BF_reference_sha256":sp.sha(bf),"baseline_hash":sp.sha(src/"QH_INPUT_SHA256.txt"),
             "weights":{n:{"radii":list(qs),"weights":radial_weights(qs).tolist(),
                     "L1_weight_norm":float(np.linalg.norm(radial_weights(qs),1))} for n,qs in CASES.items()},
             "samples":{}}
    for step in (20000,40000):
        f=sp.Field(src/f"set0.f{step//10000:05d}")
        cs={q:sampled_coeff(f,q,16) for q in radii}
        hi={q:sampled_coeff(f,q,64) for q in radii}
        c0=cs[1.14]
        row={"radii":{},"candidates":{}}
        for q in radii:
            cc=cs[q]
            r={"coeff_QE16":cc.tolist(),"coeff_QE64":hi[q].tolist(),
               "quadrature_relative":float(np.linalg.norm(cc-hi[q])/np.linalg.norm(hi[q])),
               "relative_to_q114":float(np.linalg.norm(cc-c0)/np.linalg.norm(c0))}
            if step==20000:r["Lamb_vs_BF"]=metric(cc)
            row["radii"][str(q)]=r
        for name,qs in CASES.items():
            wt=radial_weights(qs)
            cc=wt@np.array([cs[q] for q in qs]);ch=wt@np.array([hi[q] for q in qs])
            r={"coeff_QE16":cc.tolist(),"coeff_QE64":ch.tolist(),
               "quadrature_relative":float(np.linalg.norm(cc-ch)/np.linalg.norm(ch)),
               "relative_to_q114":float(np.linalg.norm(cc-c0)/np.linalg.norm(c0))}
            if step==20000:r["Lamb_vs_BF"]=metric(cc)
            row["candidates"][name]=r
        outdata["samples"][str(step)]=row
    outdata["direct_feedback"]=direct_map(src,f,radii)
    out.parent.mkdir(parents=True,exist_ok=True)
    sp.req(not out.exists(),"output exists")
    out.write_text(json.dumps(outdata,indent=2,allow_nan=False))
    print(json.dumps(outdata["samples"]["20000"]["candidates"],indent=2))
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--baseline",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    with threadpool_limits(limits=32):main(a.baseline.resolve(),a.out.resolve())
