#!/usr/bin/env python3
"""Read-only snapshots of the benchmark/full logs; no CFD or source modifications."""
import argparse,csv,json,math,re,shutil,subprocess,sys,statistics
from pathlib import Path
import select_candidate as gate
p=argparse.ArgumentParser()
p.add_argument("job",type=int)
p.add_argument("--output",type=Path,default=None)
a=p.parse_args()
root=Path(__file__).resolve().parent
run=root/f"results_p8_{a.job}"
if not run.is_dir():raise SystemExit(f"Missing {run}")
out=a.output or root/f"analysis_p8_{a.job}"
out=out.resolve();out.mkdir(parents=True,exist_ok=True)
if out==run.resolve() or run.resolve() in out.parents:raise SystemExit("analysis must be outside solver result directory")
def complete_lines(path):
    if not path.exists():return []
    with path.open("rb") as f:
        data=f.read()
    return data[:data.rfind(b"\n")+1].decode(errors="replace").splitlines()
def snapshot(d,tag):
    target=out/tag;target.mkdir(exist_ok=True)
    lines=complete_lines(d/"trajectory.log")
    accepted=set()
    for l in lines:
        q=l.split()
        if len(q)==3 and q[0]=="PERF_STEP":accepted.add(int(q[1]))
    if not accepted:return None
    # Retain only completed monitored timesteps and unrelated context;
    # exclude replay-only and possibly unfinished records.
    keys={"STEP","EXACT_WALL_FORCE_CLOSURE","EXTERIOR_NODAL_CFL_BOUND","PERF_STEP","PERF_ADVANCE","PERF_BLOCK",
          "INCREMENT_RHS","INCREMENT_RESIDUAL","CHECKPOINT_WRITES_COMPLETED"}
    cut=[]
    for l in lines:
        q=l.split()
        if q and q[0] in keys and int(q[1]) not in accepted:continue
        cut.append(l)
    (target/"trajectory.log").write_text("\n".join(cut)+"\n")
    for f in d.glob("s32.surface.step*.csv"):
        m=re.fullmatch(r"s32\.surface\.step(\d+)\.csv",f.name)
        if not m or int(m.group(1)) not in accepted:continue
        raw=f.read_bytes()
        if raw.endswith(b"\n") and len(raw.splitlines())==1025:
            (target/f.name).write_bytes(raw)
    for name in ("RUN_OK","performance_history.csv"):
        if (d/name).is_file():shutil.copy2(d/name,target/name)
    subprocess.run([sys.executable,str(root/"postprocess.py"),str(target)],check=True)
    profile(target)
    return target
def profile(d):
    tables={}
    keys={"PERF_ADVANCE":gate.PERF,"PERF_BLOCK":gate.BLOCK,"PERF_STEP":["step_s"]}
    for l in (d/"trajectory.log").read_text().splitlines():
        q=l.split()
        if q and q[0] in keys:
            k=int(q[1]);v=[float(s) for s in q[2:]]
            if len(v)!=len(keys[q[0]]) or not all(math.isfinite(x) for x in v):raise ValueError("invalid profile")
            tables.setdefault(k,{}).update(zip(keys[q[0]],v))
    cols=["step","step_s",*gate.PERF,*gate.BLOCK]
    rows=[{"step":k,**v} for k,v in sorted(tables.items()) if "step_s" in v]
    if not rows:return
    with (d/"timing_profile.csv").open("w",newline="") as f:
        w=csv.DictWriter(f,fieldnames=cols);w.writeheader();w.writerows(rows)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    for title,cols0 in [
        ("step_and_solver_time",["step_s","fgmres_s","precondition_s"]),
        ("non_solver_time",["monitor_s","history_s","checkpoint_s","port_action_s"]),
        ("block_costs",gate.BLOCK[:7]),
        ("solver_call_counts",["inner_solve_calls","patch_lu_calls","pcg_apply_calls","schwarz_calls"])]:
        fig,ax=plt.subplots(figsize=(8,5))
        for key in cols0:
            ax.plot([r["step"] for r in rows],[r.get(key,float("nan")) for r in rows],label=key)
        ax.set_xlabel("Time step");ax.set_ylabel("Calls" if title.endswith("counts") else "Seconds (max over ranks)")
        ax.legend(fontsize=7);fig.tight_layout();fig.savefig(d/(title+".png"),dpi=150);plt.close(fig)
    print(d.name, "LAST_STEP", rows[-1]["step"],"MEAN_STEP_S",statistics.mean(r["step_s"] for r in rows))
paths={}
for mode in ("legacy","exact","triangular"):
    if (run/"benchmark"/mode).exists():
        paths[mode]=snapshot(run/"benchmark"/mode,mode)
if (run/"full").exists():paths["full"]=snapshot(run/"full","full")
if not any(paths.values()):raise SystemExit("No complete steps captured yet")
selection=run/"benchmark"/"selection.json"
if selection.exists():
    shutil.copy2(selection,out/"selection.json")
    sel=json.loads(selection.read_text())
    mode=sel.get("selected")
    # Join accepted benchmark and production physical histories, preserving raw logs.
    if mode and paths.get(mode):
        first=paths[mode];combined=out/"selected_trajectory";combined.mkdir(exist_ok=True)
        hist=[];fields=None
        for d in [first,paths.get("full")]:
            if d is None:continue
            with (d/"physical_history.csv").open() as f:
                reader=csv.DictReader(f)
                if fields is not None and fields!=reader.fieldnames:raise ValueError("history schema mismatch")
                fields=reader.fieldnames;hist+=list(reader)
        ids=[int(x["step"]) for x in hist]
        if ids!=list(range(ids[0],ids[-1]+1)):raise ValueError("selected history gap or duplicate")
        with (combined/"physical_history.csv").open("w",newline="") as f:
            w=csv.DictWriter(f,fieldnames=fields);w.writeheader();w.writerows(hist)
        import matplotlib.pyplot as plt
        for name,keys in [
            ("surface_rms",["normal_rms","slip_rms"]),
            ("surface_max",["max_penetration","max_slip"]),
            ("drag",["cd_total","cd_lamb_total","cd_pressure","cd_viscous"]),
            ("exterior_cfl",["exterior_nodal_cfl_bound"]),
            ("closure",["coefficient_closure"])]:
            fig,ax=plt.subplots()
            for key in keys:ax.plot([float(q["time_s"]) for q in hist],[float(q[key]) for q in hist],label=key)
            ax.set_xlabel("Physical time [s]");ax.legend(fontsize=8);fig.tight_layout()
            fig.savefig(combined/(name+".png"),dpi=150);plt.close(fig)
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
    vals=[(k,v["median_step_s"]) for k,v in sel["modes"].items() if "median_step_s" in v]
    if vals:
        fig,ax=plt.subplots();ax.bar([k for k,v in vals],[v for k,v in vals])
        ax.set_ylabel("Median seconds per step");fig.tight_layout();fig.savefig(out/"benchmark_speed.png",dpi=150);plt.close(fig)
print("POSTPROCESSING_DONE",out)
