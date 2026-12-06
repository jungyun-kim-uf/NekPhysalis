#!/usr/bin/env python3
"""Read-only Stage10R: forced continuum test, not a Re100/BF production comparison."""
import argparse,json,traceback,re
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9R_combined_32 as sr
from audit_Q import surface,native_common,replay,cage
from manufactured_R import fields,COEFF
sp.ACTIVE_HN=5

def dump(path,d):path.write_text(json.dumps(d,indent=2,allow_nan=False))
def ring_grid(lo,hi,nr=32,nm=128):
    x,w=leggauss(nr);m,wm=leggauss(nm)
    s=lo+(x+1)*(hi-lo)/2
    z=(s[:,None]*m).ravel();r=(s[:,None]*np.sqrt(1-m*m)).ravel()
    weight=((w*(hi-lo)/2*s*s)[:,None]*wm).ravel()
    return np.c_[z,r],weight
REGIONS={"physical_1_1p14":(1,1.14),"physical_1p14_1p45":(1.14,1.45),
         "manufactured_cutoff_1p45_2":(1.45,2),"uniform_2_3":(2,3)}
def region_errors(f,c):
    result={}
    for name,(lo,hi) in REGIONS.items():
        xy,w=ring_grid(lo,hi)
        a=f.affine_sample(xy);e=fields(xy[:,0],xy[:,1],c)
        uv=a[:,:2]-e[:,:2];pe=a[:,2]-e[:,2]
        mean=float(np.average(pe,weights=w));pe-=mean
        ep=e[:,2]-np.average(e[:,2],weights=w)
        u=sp.wrms(np.linalg.norm(uv,axis=1),w);u0=sp.wrms(np.linalg.norm(e[:,:2],axis=1),w)
        p=sp.wrms(pe,w);p0=sp.wrms(ep,w)
        div=sp.divergence(a,xy[:,1])
        result[name]={"points":len(w),"velocity_RMS_m_s":u,"reference_velocity_RMS_m_s":u0,
                    "relative_velocity_RMS":u/u0 if u0>1e-14 else None,
                    "pressure_gauge_free_RMS_Pa":p,"reference_pressure_RMS_Pa":p0,
                    "relative_pressure_RMS":p/p0 if p0>1e-14 else None,
                    "pressure_offset_Pa":mean,"physical_divergence_RMS_s_inv":sp.wrms(div,w)}
    return result

def ideal_interpolant(f,c):
    """Native GLL/axis GLJ nodal sampling of exact continuum field.
    Output GLL remap is polynomial interpolation, not a CFD solution or actual cage."""
    from copy import copy
    ans=copy(f)
    ans.V=np.zeros_like(f.V);ans.V[:,0]=1.
    ans.P=np.zeros_like(f.P)
    n=f.n;glj=np.r_[-1.,sp.roots_jacobi(n-2,1,2)[0],1.]
    conv=sp.weights(glj,f.x)
    lo=np.maximum(abs(f.center)/sp.A-.5,0.)
    for k in np.flatnonzero(np.linalg.norm(lo,axis=1)<2.):
        axis=abs(f.center[k,1]/sp.A-.5)<1e-9
        xx=f.center[k,0]/sp.A+f.x[:,None]/2
        yy=f.center[k,1]/sp.A+(glj if axis else f.x)[None,:]/2
        v=fields(xx,yy,c)[...,:3]
        if axis:v=np.einsum("jk,ikc->ijc",conv,v)
        ans.V[k]=v[...,:2].transpose(2,0,1)
        ans.P[k]=v[...,2]
    return ans

def audit_one(d,cfg,mu,w,out):
    sp.verify(d)
    steps=cfg["steps"];c=np.array(cfg["reference_coeff"])
    sp.req((d/"QH_COMPLETE").read_text().strip()==f"{steps} 32","completion mismatch")
    h,raw,com,last,_=sp.coefficient_history(d)
    sp.req(last==steps,"coefficient history coverage")
    beta=h[::5,3,None];sp.req(np.max(abs(beta-cfg["beta"]))<1e-12,"wrong beta")
    sp.req(np.max(abs(com[0]-c))<1e-10,"step-zero seed mismatch")
    if cfg["live_feedback"]:
        e=com[1:]-(1-beta[1:])*com[:-1]-beta[1:]*raw[1:]
        rec=float(np.max(np.linalg.norm(e,axis=1)/np.maximum(1,np.linalg.norm(com[1:],axis=1))))
        sp.req(rec<1e-10,"live recurrence error after exact diagnostic seed")
    else:
        sp.req(np.max(abs(com-c))<1e-10,"frozen diagnostic coefficient changed")
        rec=None
    log=(d/"qh_runtime.log").read_text(errors="replace")
    sp.req(bool(re.search(r"run successful: dying",log,re.I)) and
           bool(re.search(r"Number of MPI ranks\s*:\s*32(?:\s|$)",log)),
           "normal termination/rank confirmation missing")
    a=np.loadtxt(d/"stage37_convergence_history.dat",ndmin=2)
    sp.req(a.shape[1]==13 and np.isfinite(a).all(),"runtime history")
    result={"case":d.name,"config":cfg,"valid_completed_run":True,"runtime_geometry":cage(d,1.14),
            "max_CFL":float(np.max(a[:,10])),"live_recurrence_after_seed":rec,
            "coefficient_replay":replay(d,1.14,raw,steps,qe=16),"fields":{}}
    refnorm=np.linalg.norm(c)
    result["coefficient"]={"raw_final_relative_to_reference":float(np.linalg.norm(raw[-1]-c)/refnorm),
                           "committed_final_relative_to_reference":float(np.linalg.norm(com[-1]-c)/refnorm),
                           "committed_max_relative_to_reference":float(np.max(np.linalg.norm(com-c,axis=1))/refnorm),
                           "final_raw":raw[-1].tolist(),"final_committed":com[-1].tolist(),
                           "raw_mode_absolute_error_norm":np.linalg.norm((raw[-1]-c).reshape(5,2),axis=1).tolist(),
                           "committed_mode_absolute_error_norm":np.linalg.norm((com[-1]-c).reshape(5,2),axis=1).tolist()}
    od=out/d.name;od.mkdir()
    np.savez_compressed(od/"coeff_history.npz",step=np.arange(steps+1),raw=raw,committed=com,reference=c)
    for fp in sorted(d.glob("set0.f[0-9]*")):
        f=sp.Field(fp)
        sp.req(f.affine and f.word==8 and f.n==9 and f.step<=steps and abs(f.time-f.step*cfg["dt"])<1e-8,"checkpoint metadata")
        # compare against fixed continuum reference even in LIVE cases.
        if "ideal_nodal_interpolant" not in result:
            ideal=ideal_interpolant(f,c)
            im,_=surface(ideal,c,mu,w)
            im["regions"]=region_errors(ideal,c)
            im["scope"]="exact continuum sampled on all native nodes, no actual cage/solve; not an error lower bound"
            result["ideal_nodal_interpolant"]=im
            del ideal
        row,wall=surface(f,c,mu,w)
        row["reference"]="fixed independent continuum Lamb at physical wall, not live committed coefficient"
        row["time"]=f.time;row["step"]=f.step;row["sha256"]=sp.sha(fp)
        row["regions"]=region_errors(f,c)
        row["common_native_rows"]=native_common(f)
        row["native_scope"]="same original 400 rows; formerly Q newly pinned subset is NOT pinned in R"
        row["spatial_NS_residual_note"]="unforced spatial snapshot; not actual forced transient PDE residual"
        row["raw_coefficient_relative_to_reference"]=float(np.linalg.norm(raw[f.step]-c)/refnorm)
        row["committed_coefficient_relative_to_reference"]=float(np.linalg.norm(com[f.step]-c)/refnorm)
        result["fields"][str(f.step)]=row
        np.savez_compressed(od/f"wall_{f.step:06d}.npz",mu=mu,w=w,wall=wall,reference=c,committed=com[f.step])
        del f
    sp.req(str(steps) in result["fields"],"missing final checkpoint")
    dump(od/"report.json",result);return result

def main(a):
    root=a.root.resolve();out=a.out.resolve()
    sp.req(not out.exists(),"output exists")
    sp.req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair manifest changed")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    # Reference file supplies only verified angular quadrature, not BF fitting.
    bf=root/"bf_reference_t0p4.npz"
    sp.req(sr.validate_bf(bf)["known_9Q_archive_hash"],"quadrature reference hash mismatch")
    with np.load(bf,allow_pickle=False) as b:mu,w=b["mu"].copy(),b["w"].copy()
    out.mkdir(parents=True)
    report={"scope":__doc__,"cases":{}}
    for name,c in cfg.items():
        try:row=audit_one(root/name,c,mu,w,out)
        except Exception as e:
            row={"case":name,"valid_completed_run":False,"error":str(e),"traceback":traceback.format_exc()}
            print(row["traceback"],flush=True)
        report["cases"][name]=row
        dump(out/"report.json",report)
        print(name,"AUDIT",row["valid_completed_run"],flush=True)
    report["all_completed_and_audited"]=all(c["valid_completed_run"] for c in report["cases"].values())
    dump(out/"report.json",report)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    with threadpool_limits(limits=32):main(p.parse_args())
