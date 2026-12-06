#!/usr/bin/env python3
"""Summarize candidate results; fail closed on absent samples or regressions.
No local result can pass production promotion, even if the numerical screen passes.
"""
import argparse,json,math
from pathlib import Path
CASES=("J1_STRONG_E5_VP","J2_WEAK_BASE","J3_WEAK_E5","J4_WEAK_E5_VP","J5_HYBRID_E5_VP")
METRICS=("Un_RMS","Ut_RMS","max_Un","max_Ut","wall_compat_0_12_Pa_m",
         "physical_div_RMS_s_inv","physical_cut_div_RMS_s_inv",
         "OPDIV_RMS_s_inv","CDTP_RMS_s_inv","wall_divergence_RMS_s_inv")
TARGETS={"Un_RMS":1e-4,"Ut_RMS":1e-4,"max_Un":1e-3,"max_Ut":1e-3}
BF=("pressure_relative","traction_relative","shear_relative")
def summarize(root, prefix):
    out={}
    for case in CASES:
        path=root/(prefix+case)/"report.json"
        if not path.is_file():
            out[case]={"local_screen":False,"production_promotion":False,"error":"missing report"};continue
        data=json.loads(path.read_text())
        record={"local_screen":bool(data.get("actual_capture")),"production_promotion":False,"actual_capture":data.get("actual_capture"),"samples":{}}
        for step in ("20000","40000"):
            if step not in data["samples"]:
                record["local_screen"]=False;continue
            s=data["samples"][step];m=s["metrics"];b=s["initial_metrics"]
            checks={k:math.isfinite(m[k]) and m[k]<=b[k]*(1+1e-6) for k in METRICS}
            checks.update({"target_"+k:m[k]<=v for k,v in TARGETS.items()})
            if step=="20000":
                for k in BF:
                    checks["BF_"+k]=m["BF_wall_metrics"][k]<=b["BF_wall_metrics"][k]*(1+1e-6)
                loc=s.get("BF_local_velocity",{});bl=s.get("BF_local_velocity_baseline",{})
                for k in ("near_wall","extraction","exterior_patch_only"):
                    checks["BF_velocity_"+k]=k in loc and k in bl and loc[k]["relative"]<=bl[k]["relative"]*(1+1e-6)
                checks["target_BF_near_wall_velocity"]=loc.get("near_wall",{}).get("relative",float("inf"))<=.005
                for k in ("pressure_relative","traction_relative"):
                    checks["target_BF_"+k]=m["BF_wall_metrics"][k]<=.01
            checks["native_momentum_net_reported"]=math.isfinite(s.get("native_momentum_after",{}).get("relative_net",float("nan")))
            checks["stationary"]=s["status"]=="stationary"
            checks["feedback"]=s["coefficient_relative"]<1e-10
            checks["jacobian"]=s["jacobian_fd_relative"]<1e-7
            record["samples"][step]={"checks":checks,"metrics":{k:m[k] for k in METRICS},
                                     "BF":m.get("BF_wall_metrics"),"BF_local_velocity":s.get("BF_local_velocity"),"native_momentum_after":s.get("native_momentum_after"),"coefficient_relative":s["coefficient_relative"]}
            record["local_screen"] &= all(checks.values())
        out[case]=record
    return {"scope":"Local patch screen only; exterior BF velocity, global nonlinear time integration and p-convergence are not tested.","cases":out}
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__);p.add_argument("--root",type=Path,required=True)
    p.add_argument("--prefix",default="");p.add_argument("--out",type=Path,required=True)
    x=p.parse_args()
    with x.out.open("x") as f:json.dump(summarize(x.root,x.prefix),f,indent=2)
