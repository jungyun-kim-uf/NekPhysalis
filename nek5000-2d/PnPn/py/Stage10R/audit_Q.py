#!/usr/bin/env python3
"""Read-only actual P8 paired-cage CFD audit. Physical errors, not fitted analytical fields.
BF comparisons only at t=0.4. Failed jobs remain in the report and on disk.
"""
import argparse,json,traceback,re
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9R_combined_32 as sr
from Stage9W_rootcause_audit import wall_derivs,modes,shear_div_modes
from model_O import rule,extract
sp.ACTIVE_HN=5

def dump(path,x):
    path.write_text(json.dumps(x,indent=2,allow_nan=False))

def cage(d,q):
    cols=(d/"stage37_cage_audit.dat").read_text().splitlines()[-1].split()
    sp.req(len(cols)==14 and cols[-1]=="PASS","runtime cage format/gap")
    a=list(map(float,cols[:-1]))
    sp.req(abs(a[1]-q)<1e-10 and a[8]>0 and a[10]>0,"runtime extraction radius")
    gap_h=a[8]*sp.A/a[10]
    sp.req(gap_h>=.15-1e-10,"actual cage separation below .15 hmean")
    return {"q":a[1],"velocity_cage_count_local_copies":int(a[2]),
            "pressure_cage_count_local_copies":int(a[3]),
            "velocity_radius_min_max_a":a[4:6],
            "pressure_radius_min_max_a":a[6:8],
            "gap_over_a":a[8],"hmean_over_a":a[10]/sp.A,
            "gap_over_hmean":gap_h}

def replay(d,q,raw,steps,qe=32):
    n=6*qe
    s=np.loadtxt(d/f"ne_samples_qe{qe}.dat",ndmin=2)
    sp.req(s.shape[1]==11 and len(s)%n==0 and np.isfinite(s).all(),"live QE data")
    x,w=rule(q,qe)
    se=s.reshape(-1,n,11); err=[]; ids=[]
    for b in se:
        k=int(b[0,0])
        sp.req(0<=k<=steps and np.all(b[:,0]==k) and
               np.array_equal(b[:,1],np.arange(1,n+1)) and
               np.max(abs(b[:,3]-x))<1e-12 and np.max(abs(b[:,4]-w))<1e-12,
               "live QE step/node/rule mismatch")
        c=extract(q,b[:,3],b[:,4],b[:,8:11])
        err.append(np.linalg.norm(c-raw[k])/max(np.linalg.norm(raw[k]),1.))
        ids.append(k)
    sp.req(len(set(ids))==len(ids) and max(ids)==steps and max(err)<1e-9,
           "coefficient replay mismatch")
    # qcheck data are the independent native sampler at each logged milestone.
    quad={}
    for k in (8,16,32,64):
        fn=d/f"sp_quad_QE{k}_t{steps:06d}.dat"
        arr=np.loadtxt(fn,ndmin=2);mx,ww=rule(q,k)
        sp.req(arr.shape==(6*k,7) and np.all(arr[:,0]==steps) and
               np.max(abs(arr[:,2]-mx))<1e-12 and np.max(abs(arr[:,3]-ww))<1e-12,
               "independent quadrature rule mismatch")
        quad[k]=extract(q,arr[:,2],arr[:,3],arr[:,4:7])
    e={str(k):float(np.linalg.norm(quad[k]-quad[64])/max(np.linalg.norm(quad[64]),1e-30)) for k in quad}
    return {"live_QE_samples":len(ids),"active_QE":qe,"replay_max_relative":float(max(err)),
            "final_independent_quadrature_relative_to_QE64":e,
            "scope":"native sampled coefficients, not a wall-accuracy test"}

def surface(f,c,mu,w):
    vals=f.wall(mu);v,_=sp.wall_values(vals,mu,w);L,_=sp.lamb_wall(mu,c,w)
    m=sp.wall_metrics(v,L,mu,w)
    # Include pole samples and both one-sided cut-element limits at equator.
    # Maxima are dense numerical sample maxima, not certified analytic maxima.
    dense=np.r_[np.cos(np.linspace(0,np.pi,14401)),-1e-13,1e-13]
    mx=np.zeros(2)
    for k in range(0,len(dense),512):
        a=dense[k:k+512];a=np.clip(a,-1,1)
        vv=sp.rotate(f.wall(a)[:,:2],a)
        mx=np.maximum(mx,np.max(abs(vv),axis=0))
    m["Un_max_dense"]=float(mx[0]);m["Ut_max_dense"]=float(mx[1])
    uv,pg,lap,adv=wall_derivs(f,mu)
    pn=(pg*np.c_[mu,np.sqrt(1-mu*mu)]).sum(1);tau=v[:,3]
    for n in (12,40):
        m[f"wall_compatibility_modes_0_{n}_Pa_m"]=float(np.linalg.norm(
            modes(pn,mu,w,nn=n)+shear_div_modes(tau,mu,w,nn=n)))
    m["spatial_NS_residual_RMS_Pa_m"]=sp.wrms(np.linalg.norm(adv+pg-sp.NU*lap,axis=1),w)
    m["spatial_residual_note"]="rho=1; no temporal derivative in this snapshot metric"
    return m,vals

def field_data(f,c,mu,w,grid,bf,od):
    m,wall=surface(f,c,mu,w)
    data=f.affine_sample(grid[:,:2])
    div=sp.divergence(data,grid[:,1])
    for name,mask in [("physical_near_wall",grid[:,3]==1),("physical_exterior",grid[:,3]>=3)]:
        m[name+"_divergence_RMS_s_inv"]=sp.wrms(div[mask],grid[mask,2])
    m["time"]=f.time;m["step"]=f.step;m["sha256"]=sp.sha(f.path)
    fn=od/f"raw_{f.step:06d}.npz"
    np.savez(fn,grid=grid,data=data,mu=mu,w=w,wall=wall,time=f.time,coeff=c)
    if abs(f.time-.4)<1e-8:
        comp=sp.compare_bf(fn,bf)
        m["BF_matched_t0p4"]=comp
        e=comp["volume_velocity"]["legacy_exterior"]
        n=comp["volume_velocity"]["near_wall_1p001_1p14"]
        m["target_gates"]={"Un_RMS":m["Un_rms"]<=1e-4,
                           "Ut_RMS":m["Ut_rms"]<=1e-4,
                           "Un_max":m["Un_max_dense"]<=1e-3,
                           "Ut_max":m["Ut_max_dense"]<=1e-3,
                           "BF_exterior":e["complete"] and e["relative_vector_rms"]<=.001,
                           "BF_near_wall":n["complete"] and n["relative_vector_rms"]<=.005,
                           "BF_pressure":comp["pressure_relative_RMS"]<=.01,
                           "BF_traction":comp["traction_vector_relative_RMS"]<=.01}
    return m


from manufactured_Q import fields as exact_fields, COEFF
def native_common(f):
    # Reconstructed, not a live MPI residual. Same original rows for all cases.
    with np.load(Path(__file__).parent/"native_common_rows_Q.npz",allow_pickle=False) as n:
        u=f.affine_sample(n["xy"])[:,:2].T.ravel()
        m=n["mass"];add=n["added"][n["common"]]
        result={}
        for key in ("D","G"):
            x=n[key]@u
            for name,sel in (("all_original_free",np.ones(len(m),bool)),("newly_pinned",add),("remaining_free",~add)):
                result[key+"_"+name+"_RMS_s_inv"]=float(np.sqrt(np.sum(x[sel]**2/m[sel])/m[sel].sum())/sp.A)
        return result

def audit_one(d,cfg,bf,grid,mu,w,out):
    name=d.name;steps=cfg["steps"];q=cfg["extraction_radius"]
    sp.verify(d)
    sp.req((d/"QH_COMPLETE").read_text().strip()==f"{steps} 32","incomplete CFD")
    h,raw,com,last,rec=sp.coefficient_history(d)
    sp.req(last==steps,"coefficient history incomplete")
    mms=cfg["manufactured"]
    if mms:
        sp.req(np.max(abs(com[1:]-COEFF))<1e-8,"prescribed MMS coefficients changed")
    else:
        sp.req(rec<1e-9,"live recurrence error")
    result={"valid_completed_run":True,"case":name,"config":cfg,
            "runtime_geometry":cage(d,q),"fields":{},
            "coefficient_recurrence":None if mms else rec,
            "extraction":replay(d,q,raw,steps,qe=16)}
    result["final_raw_committed_mismatch"]=float(np.linalg.norm(raw[-1]-com[-1])/max(np.linalg.norm(com[-1]),1e-30))
    start=cfg["activation_step"]
    if start is not None:
        b=np.loadtxt(d/"sq_outer_p_history.dat",ndmin=2)
        sp.req(b.shape[1]==5 and np.isfinite(b).all(),"paired cage history format")
        sp.req(np.array_equal(b[:,0],np.arange(start,steps+1)),"paired cage step coverage")
        sp.req(np.all(b[:,1]>0) and np.min(b[:,3])>=1-1e-10 and np.max(b[:,4])<q,"paired cage invalid")
        result["paired_pressure_cage"]={"local_copy_count":int(b[-1,1]),"radius_min_max_a":b[-1,3:5].tolist()}
    od=out/name;od.mkdir()
    for fp in sorted(d.glob("set0.f[0-9]*")):
        f=sp.Field(fp)
        sp.req(f.affine and f.n==9 and f.word==8 and 0<=f.step<=steps and abs(f.time-f.step*cfg["dt"])<1e-8,"field metadata mismatch")
        if f.step!=steps and abs(f.time-.4)>1e-8:continue
        row=field_data(f,com[f.step],mu,w,grid,bf,od)
        row["native_patch_common_rows_reconstructed"]=native_common(f)
        if mms:
            actual=f.affine_sample(grid[:,:2]);exact=exact_fields(grid[:,0],grid[:,1])
            row["MMS_exact_errors"]={}
            for tag,sel in (("near_wall",grid[:,3]==1),("exterior",grid[:,3]>=3)):
                weight=grid[sel,2];u=actual[sel,:2]-exact[sel,:2]
                pe=actual[sel,2]-exact[sel,2];pe-=np.average(pe,weights=weight)
                row["MMS_exact_errors"][tag]={"velocity_abs_RMS":sp.wrms(np.linalg.norm(u,axis=1),weight),
                        "pressure_gauge_free_RMS_Pa":sp.wrms(pe,weight)}
            row["spatial_NS_residual_note"]="unforced snapshot residual is not the MMS PDE residual"
        result["fields"][str(f.step)]=row
        del f
    sp.req(str(steps) in result["fields"],"missing final raw field")
    log=(d/"qh_runtime.log").read_text(errors="replace")
    result["runtime_log_normal_end"]=bool(re.search(r"run successful: dying",log,re.I))
    result["runtime_log_32_ranks"]=bool(re.search(r"Number of MPI ranks\s*:\s*32(?:\s|$)",log))
    sp.req(result["runtime_log_normal_end"] and result["runtime_log_32_ranks"],"runtime log completion/ranks")
    a=np.loadtxt(d/"stage37_convergence_history.dat",ndmin=2)
    sp.req(a.shape[1]==13 and np.isfinite(a).all(),"invalid CFL history")
    result["max_CFL"]=float(np.max(a[:,10]))
    dump(od/"report.json",result);return result

def main(x):
    root=x.root.resolve();out=x.out.resolve()
    sp.req(not out.exists(),"analysis output exists; use a new path")
    sp.req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair manifest changed")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    bf=root/"bf_reference_t0p4.npz"
    sp.req(sr.validate_bf(bf)["known_9Q_archive_hash"],"BF reference hash mismatch")
    with np.load(bf,allow_pickle=False) as b:
        grid=b["grid"].copy();mu=b["mu"].copy();w=b["w"].copy()
    out.mkdir(parents=True)
    report={"scope":__doc__,"cases":{},"BF_time":.4}
    for name,c in cfg.items():
        try:row=audit_one(root/name,c,bf,grid,mu,w,out)
        except Exception as e:
            row={"valid_completed_run":False,"case":name,"error":str(e),"traceback":traceback.format_exc()}
            print(row["traceback"],flush=True)
        report["cases"][name]=row
        dump(out/"report.json",report)
        print(name,"AUDIT",row["valid_completed_run"],flush=True)
    report["all_completed_and_audited"]=all(c.get("valid_completed_run") for c in report["cases"].values())
    dump(out/"report.json",report)
if __name__=="__main__":
    p=argparse.ArgumentParser();p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True)
    with threadpool_limits(limits=32):main(p.parse_args())
