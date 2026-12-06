#!/usr/bin/env python3
"""Same-restart A/B test. Never labels manufactured tests or self-reference BF."""
import argparse, csv, json, math, statistics, struct
from array import array
from pathlib import Path
import sys

PHYS=["normal_rms","slip_rms","max_penetration","max_slip","absolute_leakage",
      "cd_pressure","cd_viscous","cd_lamb_pressure","cd_lamb_viscous","coefficient_closure",
      "pressure_map_rms","traction_map_rms"]
# Proposed numerical regression limits, NOT BF accuracy tolerances.
ABS=[1e-8,1e-8,1e-7,1e-7,1e-11,1e-7,1e-7,1e-7,1e-7,1e-8,1e-7,1e-7]
PERF=["advance_s","fgmres_s","precondition_s","port_action_s","monitor_s","history_s","checkpoint_s",
      "inner_solve_calls","patch_lu_calls"]
BLOCK=["local_apply_s","apply_gs_s","local_schwarz_s","coarse_reduce_s","coarse_lu_s","schwarz_gs_s",
       "weighted_inner_s","pcg_apply_calls","schwarz_calls","inner_dot_calls"]

def finite(v):
    if not all(math.isfinite(x) for x in v): raise ValueError("nonfinite")
    return v

def load_run(d,start,end):
    text=(d/"trajectory.log").read_text(errors="replace").splitlines()
    metrics={}; steps={}; timings={}; profiles={}; blocks={}; cfl={}
    for line in text:
        q=line.split()
        if not q: continue
        if q[0]=="STEP":
            k=int(q[1])
            if start<k<=end:
                if int(q[5])!=0 or int(q[7])!=0: raise ValueError("solver failure")
                rel,patch=finite([float(q[9]),float(q[11])])
                if rel>1e-11 or patch>1e-8: raise ValueError("BDF gate")
                if k in steps: raise ValueError("duplicate step")
                steps[k]=[int(q[3]),rel,patch]
        elif q[0] in ("EXACT_WALL_FORCE_CLOSURE","PERF_STEP","PERF_ADVANCE","PERF_BLOCK","EXTERIOR_NODAL_CFL_BOUND"):
            k=int(q[1])
            if not start<k<=end: continue
            target={"EXACT_WALL_FORCE_CLOSURE":metrics,"PERF_STEP":timings,"PERF_ADVANCE":profiles,
                    "PERF_BLOCK":blocks,"EXTERIOR_NODAL_CFL_BOUND":cfl}[q[0]]
            if k in target: raise ValueError("duplicate metric")
            target[k]=finite([float(x) for x in q[2:]])
    expected=set(range(start+1,end+1))
    if not all(set(z)==expected for z in (metrics,steps,timings,profiles,blocks,cfl)):
        raise ValueError("missing accepted step records")
    if "STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS" not in [x.strip() for x in text]:
        raise ValueError("no final gate")
    for k in expected:
        v=metrics[k]
        if len(v)!=12 or max(v[:2])>1e-4 or max(v[2:4])>1e-3 or v[9]>1e-8:
            raise ValueError("surface gate")
        if len(cfl[k])!=2 or abs(cfl[k][0]-k*2e-5)>1e-10 or not 0<=cfl[k][1]<=.2:
            raise ValueError("exterior CFL outside upper limit")
        if len(timings[k])!=1 or timings[k][0]<=0 or len(profiles[k])!=9 or len(blocks[k])!=10:
            raise ValueError("invalid timing")
    rows=[]
    for k in sorted(expected):
        rows.append([k,*steps[k],*metrics[k],cfl[k][1],timings[k][0],*profiles[k],*blocks[k]])
    with (d/"performance_history.csv").open("w",newline="") as f:
        w=csv.writer(f)
        w.writerow(["step","iterations","global_relres","patch_relres",*PHYS,"exterior_cfl","step_s",*PERF,*BLOCK])
        w.writerows(rows)
    # Median over last >=6 steps includes the 3 checkpoint writes.
    times=[timings[k][0] for k in sorted(expected)]
    tail=times[len(times)//3:]
    return {"metrics":metrics,"steps":steps,"cfl":cfl,
            "median_step_s":statistics.median(tail),"mean_step_s":statistics.mean(tail),
            "max_step_s":max(tail),"mean_iterations":statistics.mean(v[0] for v in steps.values()),
            "total_inner_calls":sum(v[-2] for v in profiles.values()),
            "total_patch_calls":sum(v[-1] for v in profiles.values())}

def compare_payload(base,cand,end,nranks=32):
    # Header verified by audit_mpi_gate before calling this script.
    # Count patch once; exterior replica-weighting is NOT a physical L2 norm.
    out={}
    for k in range(end-2,end+1):
        sumd=[0.0]*3;sumr=[0.0]*3;n=[0]*3;maxd=[0.0]*3
        for rank in range(nranks):
            q0=(base/f"s32.step{k}.rank{rank}.bin").read_bytes()
            q1=(cand/f"s32.step{k}.rank{rank}.bin").read_bytes()
            h=struct.unpack("<5i",q0[:20])
            if q0[:20]!=q1[:20] or len(q0)!=len(q1) or len(q0)!=20+8*sum(h[:3]):
                raise ValueError("state layout mismatch")
            x=array("d");y=array("d");x.frombytes(q0[20:]);y.frombytes(q1[20:])
            if sys.byteorder!="little":x.byteswap();y.byteswap()
            at=0
            for j,nn in enumerate(h[:3]):
                lo=at;at+=nn
                if j==0 and rank!=0: continue
                for i in range(lo,at):
                    diff=y[i]-x[i]
                    if not math.isfinite(diff): raise ValueError("nonfinite state")
                    sumd[j]+=diff*diff;sumr[j]+=x[i]*x[i];n[j]+=1
                    maxd[j]=max(maxd[j],abs(diff))
        rms=[math.sqrt(s/c) for s,c in zip(sumd,n)]
        rel=[math.sqrt(s/max(r,1e-300)) for s,r in zip(sumd,sumr)]
        # Raw coordinate regression only: use RMS absolute and relative checks
        # for near-zero modes. Pressure retains same gauge/space as Stage15U.
        if (rel[0]>1e-6 and rms[0]>1e-9) or rms[1]>1e-8 or (rel[2]>1e-6 and rms[2]>1e-9):
            raise ValueError(f"state regression failed at {k}: rms={rms}, rel={rel}")
        out[str(k)]={"raw_rms":rms,"raw_relative":rel,"raw_max":maxd}
    return out

def compare_metrics(base,cand):
    errs=[0.]*12
    for k,b in base["metrics"].items():
        c=cand["metrics"][k]
        for j in range(12):errs[j]=max(errs[j],abs(b[j]-c[j]))
    if any(e>tol for e,tol in zip(errs,ABS)):
        raise ValueError(f"physical regression failed: {dict(zip(PHYS,errs))}")
    if max(abs(base["cfl"][k][1]-cand["cfl"][k][1]) for k in base["cfl"])>1e-6:
        raise ValueError("CFL regression")
    return dict(zip(PHYS,errs))

def main():
    p=argparse.ArgumentParser()
    p.add_argument("directory",type=Path)
    p.add_argument("--start",type=int,required=True)
    p.add_argument("--end",type=int,required=True)
    p.add_argument("--elapsed",type=float,required=True)
    p.add_argument("--min-speedup",type=float,default=1.10)
    a=p.parse_args();out=a.directory
    if not (a.end>=a.start+6 and a.end<=40000 and a.elapsed>=0 and a.min_speedup>=1):raise SystemExit("bad gate parameters")
    report={"start":a.start,"end":a.end,"remaining_job_walltime_s":345600-a.elapsed,
            "regression_abs_limits":dict(zip(PHYS,ABS)),"min_speedup":a.min_speedup,"modes":{},"selected":None}
    def save():
        (out/"selection.json").write_text(json.dumps(report,indent=2)+"\n")
    base=None
    for mode in ["legacy","exact","triangular"]:
        d=out/mode
        try:
            if not (d/"RUN_OK").is_file():raise ValueError("MPI run or checkpoint audit failed")
            r=load_run(d,a.start,a.end)
            row={k:v for k,v in r.items() if k not in ("metrics","steps","cfl")}
            if mode=="legacy":
                base=r;row["regression"]="reference"
                # Archive history is a separate comparison, not external BF.
                hist=Path(__file__).with_name("stage15u_reference_history.csv")
                if hist.exists():
                    ref={int(x["step"]):x for x in csv.DictReader(hist.open())}
                    common=[k for k in r["metrics"] if k in ref]
                    if common:
                        err=[max(abs(r["metrics"][k][j]-float(ref[k][key])) for k in common) for j,key in enumerate(PHYS)]
                        row["historical_max_abs_difference"]=dict(zip(PHYS,err))
                        if any(e>tol for e,tol in zip(err,ABS)):raise ValueError("historical Stage15U monitor mismatch")
            else:
                if base is None:raise ValueError("no valid legacy reference")
                row["monitor_max_abs_difference"]=compare_metrics(base,r)
                row["checkpoint_regression"]=compare_payload(out/"legacy",d,a.end)
                row["regression"]="PASS"
                row["speedup"]=base["median_step_s"]/r["median_step_s"]
                # 20% timing margin, plus 30 minutes for setup/restart and I/O.
                row["projected_remaining_s"]=1.2*max(r["median_step_s"],r["mean_step_s"])*(40000-a.end)+1800
                row["fits_allocation"]=row["projected_remaining_s"]<=345600-a.elapsed
                row["eligible"]=row["fits_allocation"] and row["speedup"]>=a.min_speedup
            report["modes"][mode]=row
        except Exception as e:
            report["modes"][mode]={"regression":"FAIL","reason":str(e)}
            if mode=="legacy":base=None
    elig=[m for m in ("exact","triangular") if report["modes"][m].get("eligible")]
    if elig:report["selected"]=min(elig,key=lambda m:report["modes"][m]["median_step_s"])
    save()
    if report["selected"]:
        (out/"selected_mode.txt").write_text(report["selected"]+"\n")
    print(json.dumps(report,indent=2))
    return 0 if report["selected"] else 2
if __name__=="__main__":
    raise SystemExit(main())
