#!/usr/bin/env python3
"""Audit actual raw SEM fields and all original-shell radial feedback records."""
import argparse,json,re,traceback
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9R_combined_32 as sr
from audit_Q import cage,field_data,native_common,dump
from radial_T import CASES,radial_weights,sampled_coeff
from model_O import rule,extract,wall_errors,errors
sp.ACTIVE_HN=5

def relative(a,b):
    return float(np.linalg.norm(a-b)/max(1.,np.linalg.norm(b)))

def feedback(d,cfg,base):
    end=cfg["steps"];start=cfg["activation_step"];qs=cfg["shell_radii"]
    wt=radial_weights(qs);n=len(qs)
    sp.req(np.max(abs(wt-cfg["radial_weights"]))<1e-12,"radial weights")
    h,raw,com,last,rec=sp.coefficient_history(d)
    sp.req(last==end and rec<1e-9 and np.max(abs(h[:,3]-.01))<1e-12,"actual recurrence")
    pre=max(relative(raw[k],base["raw"][k]) for k in range(start))
    prec=max(relative(com[k],base["committed"][k]) for k in range(start))
    a=np.loadtxt(d/"tt_shell_coeff.dat",ndmin=2)
    sp.req(a.shape==((end-start+1)*5*n,5) and np.isfinite(a).all(),"shell coefficient shape")
    a=a.reshape(-1,5,n,5)
    sp.req(np.array_equal(a[:,:,:,0],np.broadcast_to(np.arange(start,end+1)[:,None,None],a.shape[:3])) and
           np.array_equal(a[:,:,:,1],np.broadcast_to(np.arange(1,6)[None,:,None],a.shape[:3])) and
           np.array_equal(a[:,:,:,2],np.broadcast_to(np.arange(1,n+1)[None,None,:],a.shape[:3])),"shell coefficient indices")
    rawshell=a[:,:,:,3:5].transpose(0,2,1,3).reshape(-1,n,10)
    weighted=np.einsum("j,kji->ki",wt,rawshell)
    combined=max(relative(weighted[k-start],raw[k]) for k in range(start,end+1))
    sp.req(combined<1e-10,"weighted extraction does not match applied raw")
    # Base shell replay at all saved milestones (before and after activation).
    s=np.loadtxt(d/"ne_samples_qe16.dat",ndmin=2)
    sp.req(s.shape[1]==11 and len(s)%96==0 and np.isfinite(s).all(),"base samples shape")
    mu,w=rule(qs[0],16);err=[];ids=[]
    for b in s.reshape(-1,96,11):
        k=int(b[0,0])
        sp.req(0<=k<=end and np.all(b[:,0]==k) and np.array_equal(b[:,1],np.arange(1,97)) and
               np.max(abs(b[:,3]-mu))<1e-12 and np.max(abs(b[:,4]-w))<1e-12,"base shell sample metadata")
        ref=raw[k] if k<start else rawshell[k-start,0]
        err.append(relative(extract(qs[0],b[:,3],b[:,4],b[:,8:11]),ref));ids.append(k)
    sp.req(len(set(ids))==len(ids) and end in ids and max(err)<1e-9,"base shell replay")
    extra=np.loadtxt(d/"tt_shell_samples.dat",ndmin=2)
    sp.req(extra.shape[1]==9 and len(extra)%96==0 and np.isfinite(extra).all(),"extra shell samples shape")
    err2=[];seen=set()
    for b in extra.reshape(-1,96,9):
        k=int(b[0,0]);j=int(b[0,1])-1
        sp.req(start<=k<=end and 1<=j<n and np.all(b[:,0]==k) and np.all(b[:,1]==j+1) and
               np.array_equal(b[:,2],np.arange(1,97)) and np.max(abs(b[:,3]-qs[j]))<1e-12,"extra shell sample indices")
        mu,w=rule(qs[j],16)
        sp.req(np.max(abs(b[:,4]-mu))<1e-12 and np.max(abs(b[:,5]-w))<1e-12,"extra shell rule")
        sp.req((k,j) not in seen,"duplicate shell sample")
        seen.add((k,j));err2.append(relative(extract(qs[j],b[:,4],b[:,5],b[:,6:9]),rawshell[k-start,j]))
    expected={(k,j) for k in range(start,end+1,100) for j in range(1,n)}
    sp.req(seen==expected and max(err2)<1e-9,"extra shell coverage/replay")
    # Final coefficient mismatch, corrections, and drift from archived 9R.
    corr=np.linalg.norm(weighted-rawshell[:,0],axis=1)/np.maximum(1.,np.linalg.norm(rawshell[:,0],axis=1))
    report={"recurrence_relative":rec,"preactivation_raw_max_relative":pre,
            "preactivation_committed_max_relative":prec,"preactivation_matched":max(pre,prec)<1e-8,
            "original_shell_replay_max_relative":max(err),"additional_shell_replay_max_relative":max(err2),
            "combined_raw_replay_max_relative":combined,"additional_shell_sample_blocks":len(seen),
            "max_correction_relative_to_original_q114":float(corr.max()),
            "final_correction_relative_to_original_q114":float(corr[-1]),
            "final_committed_vs_baseline":relative(com[-1],base["committed"][-1]),
            "final_raw_committed_relative":relative(raw[-1],com[-1]),
            "final_shell_coefficients":rawshell[-1].tolist(),"final_committed":com[-1].tolist()}
    return report,com

def main(root,out):
    sp.req(not out.exists(),"analysis output exists")
    sp.req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair manifest changed")
    sp.req(sp.sha(root/"T_BASELINE_COEFF.npz")== (root/"T_BASELINE_COEFF.sha256").read_text().strip(),"baseline trajectory changed")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    bf=root/"bf_reference_t0p4.npz"
    sp.req(sr.validate_bf(bf)["known_9Q_archive_hash"],"BF reference hash mismatch")
    with np.load(bf,allow_pickle=False) as b:
        grid=b["grid"].copy();mu=b["mu"].copy();w=b["w"].copy()
        bv,_=sp.wall_values(b["wall"],mu,w);bfwall=bv[:,2:5]
        bdata=b["data"].copy()
    out.mkdir(parents=True)
    ref=json.loads((Path(__file__).resolve().parent/"validation/9R_raw_t0p4.json").read_text())
    report={"scope":__doc__,"cases":{},"BF_time":.4,"archived_raw_9R_reference":ref,
            "warning":"frozen estimator preflight and live CFD field accuracy are different. No production promotion."}
    with np.load(root/"T_BASELINE_COEFF.npz",allow_pickle=False) as base:
        for name,c in cfg.items():
            try:
                d=root/name;end=c["steps"]
                sp.verify(d)
                sp.req((d/"QH_COMPLETE").read_text().strip()==f"{end} 32","incomplete CFD")
                sp.req(tuple(c["shell_radii"])==CASES[name],"case radii changed")
                row={"valid_completed_run":True,"config":c,"runtime_geometry":cage(d,1.14)}
                row["feedback"],com=feedback(d,c,base)
                od=out/name;od.mkdir()
                # Each saved checkpoint is actual SEM. BF is compared only at exact time .4.
                row["fields"]={}
                for fp in sorted(d.glob("set0.f[0-9]*")):
                    f=sp.Field(fp)
                    sp.req(f.affine and f.n==9 and f.word==8 and 0<=f.step<=end and
                           abs(f.time-f.step*2e-5)<1e-8,"field metadata")
                    r=field_data(f,com[f.step],mu,w,grid,bf,od)
                    r["native_patch_common_rows_reconstructed"]=native_common(f)
                    if abs(f.time-.4)<1e-8:
                        L,_=sp.lamb_wall(mu,com[f.step],w)
                        r["Lamb_vs_BF"]=wall_errors(bfwall,L,w)
                        sel=grid[:,3]==1
                        r["Lamb_vs_BF"]["near_wall"]=errors(bdata[sel,:3],sp.lamb(*grid[sel,:2].T,com[f.step],True),grid[sel,2])
                        metrics=("Un_rms","Ut_rms","Un_max_dense","Ut_max_dense","div_rms","wall_compatibility_modes_0_12_Pa_m",
                                 "physical_near_wall_divergence_RMS_s_inv")
                        r["relative_to_archived_9R"]={k:float(r[k]/max(ref[k],1e-30)) for k in metrics}
                        rr=r["BF_matched_t0p4"];bb=ref["BF_matched_t0p4"]
                        for k in ("pressure_relative_RMS","traction_vector_relative_RMS"):
                            r["relative_to_archived_9R"][k]=float(rr[k]/max(bb[k],1e-30))
                        for k in ("legacy_exterior","near_wall_1p001_1p14"):
                            r["relative_to_archived_9R"][k]=float(rr["volume_velocity"][k]["relative_vector_rms"]/max(bb["volume_velocity"][k]["relative_vector_rms"],1e-30))

                    if f.step==end:
                        qs=c["shell_radii"];wt=radial_weights(qs)
                        a=np.array([sampled_coeff(f,q,16) for q in qs]);b=np.array([sampled_coeff(f,q,64) for q in qs])
                        r["checkpoint_radial_estimator_QE16_vs_QE64"]=relative(wt@a,wt@b)
                        r["checkpoint_coeff_vs_logged_raw"]=relative(wt@a,np.array(row["feedback"]["final_shell_coefficients"]).T@wt)
                        r["checkpoint_coeff_note"]="checkpoint phase may differ from coefficient sampling phase; do not force equality"
                    row["fields"][str(f.step)]=r
                sp.req(str(end) in row["fields"],"final field absent")
                a=np.loadtxt(d/"stage37_convergence_history.dat",ndmin=2)
                sp.req(a.shape[1]==13 and np.isfinite(a).all(),"CFL history")
                row["max_CFL"]=float(a[:,10].max())
                log=(d/"qh_runtime.log").read_text(errors="replace")
                sp.req(re.search(r"run successful: dying",log,re.I) and re.search(r"Number of MPI ranks\s*:\s*32(?:\s|$)",log),"runtime completion/ranks")
                dump(od/"report.json",row)
            except Exception as e:
                row={"valid_completed_run":False,"case":name,"error":str(e),"traceback":traceback.format_exc()}
                print(row["traceback"],flush=True)
            report["cases"][name]=row
            dump(out/"report.json",report)
            print(name,"AUDIT",row["valid_completed_run"],flush=True)
    report["all_completed_and_audited"]=all(r["valid_completed_run"] for r in report["cases"].values())
    dump(out/"report.json",report)

if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",required=True,type=Path)
    p.add_argument("--out",required=True,type=Path)
    a=p.parse_args()
    with threadpool_limits(limits=32):main(a.root.resolve(),a.out.resolve())
