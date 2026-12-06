#!/usr/bin/env python3
"""Postprocess Stage10M raw SEM checkpoint fields and compare at matched times.
Does not alter run directories, and refuses to treat incomplete cases as successful.
"""
import argparse,json,re
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import Stage10A as a
import operators_M as op

def read_case(root,name,cfg,dest):
    d=root/name
    ans={"case":name,"complete":False,"checkpoints":{}}
    steps=int(cfg["steps"])
    if not d.is_dir():
        ans["error"]="case missing";return ans
    marker=d/"QH_COMPLETE"
    ans["complete"]=marker.is_file() and marker.read_text().strip()==f"{steps} 32"
    ans["input_manifest_verified"]=False
    try:
        sp.verify(d)
        ans["input_manifest_verified"]=True
    except Exception as exc:
        ans["input_manifest_error"]=str(exc)
    if (d/"qh_runtime.log").is_file():
        log=(d/"qh_runtime.log").read_text(errors="replace")
        ans["rank32"]=bool(re.search(r"Number of MPI ranks\s*:\s*32(?:\s|$)",log))
        ans["normal_termination"]="run successful: dying" in log.lower()
    if (d/"ne_coeff_history.dat").is_file():
        h,raw,com,last,rec=sp.coefficient_history(d)
        ans.update(coefficient_steps=last,coefficient_recurrence_rel=rec)
        if last==steps:
            ans["original_beta_max_error"]=float(np.max(np.abs(h[:,3]-.01)))
            ans["final_extraction_rel"]=float(np.linalg.norm(raw[-1]-com[-1])/max(1.,np.linalg.norm(com[-1])))
    else:
        ans["error"]="coefficient history unavailable";return ans
    for fname,ncol in (("sm_pressure_history.dat",7),("sm_pressure_cage_history.dat",7),
                       ("sm_velocity_history.dat",3),("sm_core_history.dat",5)):
        if (d/fname).is_file():
            h0=np.loadtxt(d/fname,ndmin=2)
            ans[fname]={"rows":len(h0),"all_finite":bool(np.isfinite(h0).all()),
                         "expected_columns":h0.shape[1]==ncol}
            if np.isfinite(h0).all() and h0.shape[1]==ncol:
                ans[fname]["max_abs"]=np.max(abs(h0),axis=0).tolist()
                if fname=="sm_pressure_history.dat":
                    ans[fname]["residual_gate"]=bool(np.all(h0[:,3]<=h0[:,6]) and np.max(h0[:,5])<=1e-9)
    if (d/"stage37_convergence_history.dat").is_file():
        h0=np.loadtxt(d/"stage37_convergence_history.dat",ndmin=2)
        if h0.shape[1]>10 and np.isfinite(h0).all():
            ans["CFL_max"]=float(np.max(h0[:,10]))
    if name!="M0_CONTROL" and (d/"SMX_RHS_HISTORY.dat").is_file():
        h0=np.loadtxt(d/"SMX_RHS_HISTORY.dat",ndmin=2)
        ans["modified_RHS_history"]={"rows":len(h0),"all_finite":bool(np.isfinite(h0).all()),
          "expected_coverage":bool(h0.shape[1]==4 and np.array_equal(h0[:,0],np.arange(1,steps+1))),
          "max_abs_weak_RHS_logged":float(np.max(abs(h0[:,2]))),
          "meaning":"increment RHS for M4/M5; change to original volume RHS for M2/M3"}
    if name!="M0_CONTROL" and (d/"SMX_POST_HISTORY.dat").is_file():
        h1=np.loadtxt(d/"SMX_POST_HISTORY.dat",ndmin=2)
        expected=np.r_[1,2,3,np.arange(100,steps+1,100)]
        ans["post_history"]={"rows":len(h1),"all_finite":bool(np.isfinite(h1).all()),
            "expected_coverage":bool(h1.shape[1]==6 and np.array_equal(h1[:,0],expected)),
            "columns":["step","time","native_weak_zero_flux_mass_dual_s_inv",
              "hybrid_weak_zero_flux_mass_dual_s_inv","analytic_corrected_weak_mass_dual_s_inv",
              "momentum_assembled_free_residual_native_pressure_style_norm"],
            "final":h1[-1].tolist()}
    P,bs=op.make(48); N,C=op.assemble(P,bs); grid=sp.common_grid()
    bfpath=root/"bf_reference_t0p4.npz"
    if bfpath.is_file():
        with np.load(bfpath,allow_pickle=False) as ref:
            rg,rm,rw=ref["grid"].copy(),ref["mu"].copy(),ref["w"].copy()
        mu0,w0=sp.gauss_wall()
        for x,y in ((grid,rg),(mu0,rm),(w0,rw)):
            if x.shape!=y.shape or not np.allclose(x,y,rtol=0.,atol=1.e-12):
                raise RuntimeError("BF grid differs from configured quadrature")
        grid=rg
        sp.gauss_wall=lambda: (rm.copy(),rw.copy())
    import Stage10C as tc
    D=tc.div_matrix(P,"fluid",48)
    G=np.vstack([C["Gz"],C["Gr"]]);GG=np.vstack([N["Gz"],N["Gr"]])
    GNfull=P.assemble("fluid",48)
    Gfull=np.vstack([GNfull["Gz"],GNfull["Gr"]])
    interior=(~P.outer)&(~P.inside)
    test_mass=np.diag(N["M"])[interior]
    def weak_rms(v):
        return float(np.sqrt(np.sum(v[interior]**2/test_mass)/np.sum(test_mass))/a.A)
    # Actual extraction-shell quadrature matches the original run.
    # From original Stage9P code, rule for sampling actual velocity and pressure:
    # patch wall_metrics only needs q,w for extraction, which is already reported above.
    # Use checkpoint wall and grid directly; independent pressure derivative below.
    q,wt=np.polynomial.legendre.leggauss(96)
    dest.mkdir(parents=True,exist_ok=True)
    for step,path in sorted(sp.read_checkpoints(d,8,float(cfg["dt"])).items()):
        if step>last:continue
        fld=sp.Field(path);c=com[step]
        met,_,_=sp.field_audit(fld,c.reshape(sp.ACTIVE_HN,2),grid,dest,f"t{step:06d}")
        # Evaluate polynomial pressure/velocity on patch nodes, not extrapolated
        # Lamb values. Stage10A P.sample reconstructs the local P8 polynomial.
        vals=fld.affine_sample(P.xy)[:,:3]
        pmet=a.wall_metrics(P,vals,c,q,wt)
        met["physical_wall_compat_Pa_m"]=pmet["wall_compat_0_12_Pa_m"]
        met["mean_normal_pressure_gradient_Pa_m"]=pmet["mean_normal_gradient_Pa_m"]
        # Native and physical patch divergence from P8 matrices, consistent with K metrics:
        # Use Stage10A raw derivatives with independently integrated fluid quadrature.
        integ=mass=0.
        for el in P.els:
            z,r,ww=P.quad(el,"fluid",48);B,DZ,DR=P.basis(el,z,r)
            u=vals[el["ids"],:2]
            div=DZ@u[:,0]+DR@u[:,1]+B@u[:,1]/r
            integ+=float(np.dot(ww,div*div));mass+=float(np.sum(ww))
        met["physical_patch_divergence_RMS_s_inv"]=float(np.sqrt(integ/mass)/a.A)
        # Physical weak continuity of actual field: D_f u includes the
        # numerical sphere flux; alternative G_f^T u uses prescribed zero
        # sphere normal target, and is evaluated only on interior patch tests.
        vel=vals[:,:2].T.ravel()
        met["physical_weak_projected_native_mass_RMS_s_inv"]=weak_rms(D@vel)
        met["physical_zero_wall_flux_test_RMS_s_inv"]=weak_rms(Gfull.T@vel)
        met["hybrid_zero_wall_flux_test_RMS_s_inv"]=weak_rms(G.T@vel)
        met["native_C D T P_patch_test_RMS_s_inv".replace(" ","")]=weak_rms(GG.T@vel)
        met["step"]=step;met["time"]=fld.time;met["file_sha256"]=sp.sha(path)
        cp=dest/f"native_t{step:06d}.npz"
        if abs(fld.time-.4)<1e-8 and (root/"bf_reference_t0p4.npz").is_file():
            met["BF"]=sp.compare_bf(cp,root/"bf_reference_t0p4.npz")
        ans["checkpoints"][str(step)]=met
    ans["valid_completed_run"]=bool(ans["complete"] and ans.get("rank32") and
        ans.get("normal_termination") and ans["input_manifest_verified"] and last==steps
        and str(steps) in ans["checkpoints"]
        and ans.get("sm_pressure_history.dat",{}).get("residual_gate",False)
        and (name=="M0_CONTROL" or (ans.get("modified_RHS_history",{}).get("expected_coverage",False)
              and ans.get("modified_RHS_history",{}).get("all_finite",False)
              and ans.get("post_history",{}).get("expected_coverage",False)
              and ans.get("post_history",{}).get("all_finite",False))))
    return ans

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--root",type=Path,required=True)
    p.add_argument("--out",type=Path)
    x=p.parse_args(); root=x.root.resolve()
    dest=x.out or root/"stage10m_analysis"
    if dest.exists():raise FileExistsError(dest)
    dest.mkdir(parents=True)
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    rep={"scope":"Actual raw global SEM fields; BF comparison only t=0.4; compare against matched M0; no automatic production promotion.",
         "cases":{},"matched_control":{}}
    for name in op.MODES:
        try: rep["cases"][name]=read_case(root,name,cfg[name],dest/name)
        except Exception as exc:rep["cases"][name]={"error":repr(exc),"complete":False}
    ctl=rep["cases"].get("M0_CONTROL",{}).get("checkpoints",{})
    for name,case in rep["cases"].items():
        if name=="M0_CONTROL":continue
        matched={}
        for step,met in case.get("checkpoints",{}).items():
            if step not in ctl:continue
            keys=("Un_rms","Ut_rms","vector_rms","div_rms","physical_wall_compat_Pa_m","physical_patch_divergence_RMS_s_inv","Un_sample_max","Ut_sample_max")
            matched[step]={key:{"candidate":met[key],"control":ctl[step][key],
                 "ratio":met[key]/max(abs(ctl[step][key]),1e-30)} for key in keys if key in met and key in ctl[step]}
        rep["matched_control"][name]=matched
    a.dump(dest/"stage10m_audit.json",rep)
    print(dest/"stage10m_audit.json")
if __name__=="__main__": main()
