#!/usr/bin/env python3
"""
P6 / U20 16-MPI cold-start diagnostic analysis, source-driven.
Requires pandas, numpy, matplotlib; read-only; cannot reconstruct
an unrecorded solver state nor establish causal contamination.
"""
import argparse
import csv
import json
import math
import re
from pathlib import Path

import numpy as np
import pandas as pd

PHASES_V = ["PRE_PLAN3", "BC_APPLIED", "PCORR_BEFORE",
            "PCORR_AFTER", "POST_PLAN3", "POST_COEFF_UPDATE"]
PHASES_P = ["PRE_PLAN3_P", "P_CAGE_BEFORE", "P_CAGE_AFTER",
            "POST_PLAN3_P", "POST_COEFF_P"]
KEYS = ["step", "rank", "local_element", "i", "j", "k"]
UINF = 1.0


def raw_files(root, prefix):
    return sorted(root.glob(prefix + "_rank????.csv"))


def read_rank_files(files):
    if not files:
        return pd.DataFrame()
    dfs = []
    for fn in files:
        t = pd.read_csv(fn, skipinitialspace=True)
        if not t.empty:
            dfs.append(t)
    return pd.concat(dfs, ignore_index=True) if dfs else pd.DataFrame()


def stats(x):
    a = np.asarray(x, dtype=float)
    a = a[np.isfinite(a)]
    if len(a) == 0:
        return {"count": 0, "rms": np.nan, "maxabs": np.nan, "mean": np.nan}
    return {"count": int(len(a)),
            "rms": float(np.sqrt(np.mean(a*a))),
            "maxabs": float(np.max(np.abs(a))),
            "mean": float(np.mean(a))}


def dedupe(d):
    if d.empty:
        return d
    # In case BCDIRVC is called twice within the same timestep, use last trace;
    # retain duplicate diagnostics in manifest.
    return d.drop_duplicates(subset=["phase"] + KEYS, keep="last")


def v_metrics(df):
    out = []
    for (step, phase, zone), g in df.groupby(["step","phase","zone"],sort=True):
        residual = np.sqrt(np.square(g["dz"])+np.square(g["dr"])+np.square(g["dw"]))
        speed = np.sqrt(np.square(g["uz"])+np.square(g["ur"])+np.square(g["uw"]))
        s = stats(residual)
        r = {"step":int(step), "phase":phase, "zone":int(zone), "n":len(g),
             "rms_bc_error_Uinf":s["rms"]/UINF,
             "max_bc_error_Uinf":s["maxabs"]/UINF,
             "rms_velocity_Uinf":stats(speed)["rms"]/UINF,
             "max_velocity_Uinf":stats(speed)["maxabs"]/UINF,
             "rms_normal_Uinf":stats(g["u_n"])["rms"]/UINF,
             "rms_tangential_Uinf":stats(g["u_t"])["rms"]/UINF,
             "min_s_a":float(g["s_a"].min()), "max_s_a":float(g["s_a"].max())}
        if zone == 3:
            # No BC prescribed at free fluid GLL points. Do NOT call error.
            r["rms_bc_error_Uinf"] = np.nan
            r["max_bc_error_Uinf"] = np.nan
        out.append(r)
    return pd.DataFrame(out)


def pressure_metrics(df):
    records=[]
    for (step,phase,zone), g in df.groupby(["step","phase","zone"],sort=True):
        dp=np.asarray(g["p_diff"],dtype=float)
        gmean=float(np.mean(dp))
        raw=stats(dp)
        gauge=stats(dp-gmean)
        records.append({"step":int(step),"phase":phase,"zone":int(zone),
                        "n":len(dp),"mean_pressure_offset":gmean,
                        "pressure_raw_RMS":raw["rms"],
                        "pressure_gaugefree_RMS":gauge["rms"],
                        "pressure_gaugefree_maxabs":gauge["maxabs"]})
    return pd.DataFrame(records)


def paired_delta(df, phase_before, phase_after, kind):
    a=df[df["phase"]==phase_before].copy()
    b=df[df["phase"]==phase_after].copy()
    cols = ["uz","ur","uw","uz_bc","ur_bc","uw_bc"] if kind=="velocity" else ["p","p_bc"]
    if a.empty or b.empty:
        return pd.DataFrame(), pd.DataFrame()
    cols2 = KEYS+["zone"]+cols
    a=a[cols2].rename(columns={c:c+"_before" for c in cols})
    b=b[cols2].rename(columns={c:c+"_after" for c in cols})
    ab=a.merge(b,on=KEYS+["zone"],how="inner",validate="one_to_one")
    if kind=="velocity":
        for c in ["uz","ur","uw"]:
            ab["delta_"+c] = ab[c+"_after"]-ab[c+"_before"]
        ab["delta_speed"]=np.sqrt(sum(ab["delta_"+c]**2 for c in ["uz","ur","uw"]))
        ab["resid_before"]=np.sqrt(sum((ab[c+"_before"]-ab[c+"_bc_before"])**2
                                         for c in ["uz","ur","uw"]))
        ab["resid_after"]=np.sqrt(sum((ab[c+"_after"]-ab[c+"_bc_after"])**2
                                        for c in ["uz","ur","uw"]))
        col="delta_speed"
    else:
        ab["delta_p"]=ab["p_after"]-ab["p_before"]
        col="delta_p"
    agg=[]
    for (step,zone),g in ab.groupby(["step","zone"]):
        rr={"step":int(step),"zone":int(zone),"n":len(g),
            "phase_before":phase_before,"phase_after":phase_after,
            "rms_change":stats(g[col])["rms"],
            "max_change":stats(g[col])["maxabs"]}
        if kind=="velocity":
            rr["rms_bc_before"]=stats(g["resid_before"])["rms"]
            rr["rms_bc_after"]=stats(g["resid_after"])["rms"]
            rr["max_bc_after"]=stats(g["resid_after"])["maxabs"]
        agg.append(rr)
    return pd.DataFrame(agg),ab


def analyze_rings(root,out):
    cols=["ringID","thetaID","step","time","s_a","mu","w","z_a",
          "R_a","Uz_SEM","Ur_SEM","p_SEM","Uz_Lamb","Ur_Lamb",
          "p_Lamb","dUz_dz","dUz_dR","dUr_dz","dUr_dR","rc"]
    files=sorted(root.glob("stage38_rings_r*_t*.dat"))
    if not files:
        return {"status":"NO_STAGE38_FILES"}
    rec=[]
    for f in files:
        try:
            x=pd.read_csv(f,comment="#",sep=r"\s+",header=None,names=cols)
            x=x.loc[(x["rc"]==0)&np.isfinite(x["Uz_SEM"]) & np.isfinite(x["Uz_Lamb"])]
            if len(x): rec.append(x)
        except (ValueError,TypeError) as exc:
            print("WARNING ring file",f.name,str(exc))
    if not rec:
        return {"status":"STAGE38_NO_VALID_SAMPLES","files":len(files)}
    x=pd.concat(rec,ignore_index=True)
    x=x.drop_duplicates(["step","ringID","thetaID"],keep="last")
    x["dU2"]=(x["Uz_SEM"]-x["Uz_Lamb"])**2+(x["Ur_SEM"]-x["Ur_Lamb"])**2
    ret=[]
    for (step,sa),g in x.groupby(["step","s_a"]):
        ww=np.maximum(g["w"].to_numpy(),0)
        ret.append({"step":int(step),"s_a":float(sa),"n":len(g),
                    "rms_SEM_Lamb":float(np.sqrt(np.sum(ww*g["dU2"])/max(np.sum(ww),1.e-30)))})
    pd.DataFrame(ret).to_csv(out/"Q6diag_stage38_SEM_Lamb_rings.csv",index=False)
    return {"status":"EXTRACTED","files":len(files),"samples":len(x),
            "note":"Stage38 ring mismatch is NOT expected to vanish outside cage GLL nodes."}


def plot_metric(tab, filt, xx, yy, outfile, title):
    if tab.empty: return
    s=tab.query(filt) if filt else tab
    s=s[np.isfinite(s[yy])]
    if s.empty:return
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(figsize=(10,5.7))
    if "phase" in s.columns:
        for phase,g in s.groupby("phase"):
            ax.plot(g[xx],g[yy],marker="o",markersize=3,label=str(phase))
        ax.legend(fontsize=9)
    else:
        ax.plot(s[xx],s[yy],marker="o",markersize=3)
    ax.set(xlabel=xx, ylabel=yy,title=title)
    ax.grid(alpha=.25)
    fig.tight_layout()
    fig.savefig(outfile,dpi=210)
    plt.close(fig)


def main(root,out):
    out.mkdir(parents=True,exist_ok=True)
    vfiles=raw_files(root,"Q6diag_vel")
    pfiles=raw_files(root,"Q6diag_pressure")
    if not vfiles or not pfiles:
        raise SystemExit("Missing Q6diag rank CSV; this script must run after the diagnostic solver.")
    v_raw=read_rank_files(vfiles)
    p_raw=read_rank_files(pfiles)
    if v_raw.empty or p_raw.empty:
        raise SystemExit("No diagnostic samples in rank files.")
    dup_v=int(v_raw.duplicated(["phase"]+KEYS).sum())
    dup_p=int(p_raw.duplicated(["phase"]+KEYS).sum())
    v=dedupe(v_raw); p=dedupe(p_raw)
    assert v["step"].min()>=1 and p["step"].min()>=1
    vm=v_metrics(v); pm=pressure_metrics(p)
    vm.to_csv(out/"Q6diag_velocity_phase_metrics.csv",index=False)
    pm.to_csv(out/"Q6diag_pressure_phase_metrics.csv",index=False)
    # Actual GLL masks from PRE_PLAN3, as constructed by the solver.
    m=v[(v["phase"]=="PRE_PLAN3") & (v["step"]==v["step"].min()) & v["zone"].isin([1,2])]
    m[KEYS+["zone","inside_u","cage_u","z_a","R_a","s_a",
            "uz_bc","ur_bc","uw_bc"]].to_csv(out/"Q6diag_actual_velocity_GLL_map.csv",index=False)
    pmask=p[(p["phase"]=="PRE_PLAN3_P") & (p["step"]==p["step"].min()) & p["zone"].isin([1,2])]
    pmask[KEYS+["zone","inside_p","cage_p","z_a","R_a","s_a","p_bc"]].to_csv(
        out/"Q6diag_actual_pressure_GLL_map.csv",index=False)
    all_aggs=[]
    for before,after in [("PCORR_BEFORE","PCORR_AFTER"),
                         ("PRE_PLAN3","POST_PLAN3"),
                         ("POST_PLAN3","POST_COEFF_UPDATE"),
                         ("BC_APPLIED","PCORR_AFTER")]:
        ag,detail=paired_delta(v,before,after,"velocity")
        if not ag.empty: all_aggs.append(ag)
        if before=="PCORR_BEFORE":
            detail.loc[detail["zone"].isin([1,2])].to_csv(
                out/"Q6diag_PCORR_actual_node_changes.csv",index=False)
    if all_aggs:
        effect=pd.concat(all_aggs,ignore_index=True)
        effect.to_csv(out/"Q6diag_velocity_stage_changes.csv",index=False)
    else:
        effect=pd.DataFrame()
    pp,ppdetail=paired_delta(p,"P_CAGE_BEFORE","P_CAGE_AFTER","pressure")
    pp.to_csv(out/"Q6diag_pressure_enforcement_changes.csv",index=False)
    near=v[(v["phase"]=="POST_PLAN3") & (v["zone"]==3)].copy()
    near.to_csv(out/"Q6diag_near_exterior_GLL.csv",index=False)
    ring_status=analyze_rings(root,out)
    # Optional independent baseline solver diagnostics: include raw paths, don't
    # pretend saved stage37 is the same as end-of-timestep post-update cage.
    statuses={
        "source":"NekPhysalis P6 U20 original run, diagnostic instrumentation",
        "mpi_rank_files":{"velocity":len(vfiles),"pressure":len(pfiles),
                          "expected":64},
        "velocity_rows_before_dedupe":len(v_raw),"pressure_rows_before_dedupe":len(p_raw),
        "duplicate_phase_node_velocity_rows":dup_v,
        "duplicate_phase_node_pressure_rows":dup_p,
        "steps_captured":sorted({int(q) for q in v["step"]}),
        "velocity_phases":sorted(v["phase"].unique().tolist()),
        "pressure_phases":sorted(p["phase"].unique().tolist()),
        "cage_velocity_GLL_count_step1":int((m["zone"]==2).sum()),
        "inside_velocity_GLL_count_step1":int((m["zone"]==1).sum()),
        "cage_pressure_GLL_count_step1":int((pmask["zone"]==2).sum()),
        "stage38":ring_status,
        "stage37_history":(root/"stage37_convergence_history.dat").exists(),
        "stage27_postsolve":(root/"stage27_postsolve_diag.dat").exists(),
        "pressure_correction_intermediate":"RECORDED at PCORR_BEFORE and PCORR_AFTER",
        "notes":[
          "Counts include element-local GLL copies; verify assembled unique-node counts separately.",
          "POST_COEFF_UPDATE uses potentially NEW Lamb coefficients; do not treat as same BC as POST_PLAN3.",
          "Normal velocity at s/a>1 is physical flow, not leakage.",
          "Solid-interior SEM velocity is not itself physical leakage.",
          "Gauge-free P-cage error is a pointwise numerical matching diagnostic.",
          "Exterior contamination causality cannot be proved from observational data alone.",
          "No data from external BF reference is assumed here."
        ]
    }
    (out/"Q6diag_validation.json").write_text(json.dumps(statuses,indent=2,ensure_ascii=False))
    plot_metric(vm,"zone==2","step","rms_bc_error_Uinf",out/"Figure_Q6_cage_velocity_RMS_vs_step.png",
                "Actual velocity-cage mismatch by solver stage (P6)")
    plot_metric(vm,"zone==1","step","rms_velocity_Uinf",out/"Figure_Q6_inside_GLL_speed_vs_step.png",
                "Interior GLL numerical speed by solver stage")
    plot_metric(pm,"zone==2","step","pressure_gaugefree_RMS",
                out/"Figure_Q6_pressure_cage_gaugefree_vs_step.png",
                "Pressure-cage gauge-free mismatch by stage")
    if not effect.empty:
        plot_metric(effect[effect.phase_before=="PCORR_BEFORE"],"zone==2",
                    "step","rms_change",out/"Figure_Q6_PCORR_delta_cage_vs_step.png",
                    "Pressure-correction change in constrained cage velocity")
    print("Q6 POSTPROCESS COMPLETE:",out)
    print("Actual cage/inside counts (element-local):",
          int((m.zone==2).sum()),int((m.zone==1).sum()))
    print("Pressure cage:",int((pmask.zone==2).sum()))
    print("Rank files:",len(vfiles),len(pfiles),"capture steps:",len(statuses["steps_captured"]))
    return statuses


def self_test():
    # Not a simulation; verifies pairing, column-based residual, pressure gauge.
    vv=pd.DataFrame([
      dict(phase=p,step=1,rank=0,local_element=1,i=1,j=1,k=1,zone=2,
           uz=a,ur=0.,uw=0.,uz_bc=0.,ur_bc=0.,uw_bc=0.,
           dz=a,dr=0.,dw=0.,u_n=a,u_t=0.,s_a=1.1)
      for p,a in [("PCORR_BEFORE",0.),("PCORR_AFTER",.5)]])
    a,d=paired_delta(vv,"PCORR_BEFORE","PCORR_AFTER","velocity")
    assert len(a)==1 and np.isclose(a.iloc[0]["rms_change"],.5)
    pp=pd.DataFrame([dict(step=1,phase="AFTER",zone=2,p_diff=v) for v in [2,4]])
    pm=pressure_metrics(pp)
    assert np.isclose(pm.iloc[0]["mean_pressure_offset"],3)
    assert np.isclose(pm.iloc[0]["pressure_gaugefree_RMS"],1.)
    print("SELFTEST PASSED: phase pairing, cage delta and gauge removal")


if __name__=="__main__":
    ap=argparse.ArgumentParser()
    ap.add_argument("--root",default=".")
    ap.add_argument("--out",default="Q6_DIAGNOSTIC_ANALYSIS")
    ap.add_argument("--self-test",action="store_true")
    a=ap.parse_args()
    if a.self_test:
        self_test()
    else:
        main(Path(a.root).resolve(),(Path(a.root)/a.out).resolve())
