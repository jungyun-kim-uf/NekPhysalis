#!/usr/bin/env python3
"""Collect 5 Reynolds-number cases without touching simulation files."""
import argparse, csv, re
from pathlib import Path
root=Path(__file__).resolve().parent
ap=argparse.ArgumentParser()
ap.add_argument("--tail-window",type=int,default=100,help="Number of final CV records to average")
args=ap.parse_args()
if args.tail_window<=0:ap.error("tail-window must be positive")
manifest=list(csv.DictReader((root/"manifest.csv").open()))
out=root/"results";out.mkdir(exist_ok=True)
summary=[]
history=[]
for item in manifest:
    case=root/"cases"/item["case"]
    cv=case/"stage4b1_cv_balance.csv"
    rows=[]
    if cv.is_file():
        with cv.open(newline="") as f:
            rows=list(csv.DictReader(f))
    # prevent duplicate timestamps from accidental restarts
    for row in rows:
        row=dict(row)
        row.update(Re_D=item["Re_D"],U_inf=item["U_inf"],case=item["case"])
        history.append(row)
    stdout="\n".join(p.read_text(errors="replace") for p in sorted(case.glob("gpu_*.out")))
    stderr="\n".join(p.read_text(errors="replace") for p in sorted(case.glob("gpu_*.err")))
    done="[RE_SWEEP5] Done " in stdout
    cflerror="Unreasonable FLUID CFL" in stdout+"\n"+stderr
    status="COMPLETED" if done and rows and int(rows[-1]["step"])>=int(item["num_steps"]) else (
        "FAILED_CFL" if cflerror else ("PARTIAL_OR_RUNNING" if rows or stdout else "NOT_STARTED")
    )
    final=rows[-1] if rows else {}
    last=rows[-args.tail_window:]
    def mean(key):
        if not last:return ""
        vals=[]
        for x in last:
            try: vals.append(float(x[key]))
            except (ValueError,KeyError):pass
        return sum(vals)/len(vals) if vals else ""
    summary.append({
      "Re_D":item["Re_D"],"U_inf":item["U_inf"],"case":item["case"],"status":status,
      "expected_steps":item["num_steps"],"expected_time":item["final_time"],"dt":item["dt"],"convective_time_target":item["convective_time"],
      "last_step":final.get("step",""),"last_time":final.get("time",""),
      "Cd_CV_last":final.get("Cd_CV_fictitious_domain_candidate",""),
      "Cd_Lamb_last":final.get("Cd_Lamb_candidate",""),
      "Cd_CV_tail_mean":mean("Cd_CV_fictitious_domain_candidate"),
      "Cd_Lamb_tail_mean":mean("Cd_Lamb_candidate"),
      "tail_window_used":len(last),
      "divergence_l2_last":final.get("divergence_l2",""),
      "mass_flux_last":final.get("mass_flux_signed",""),
      "cfl_failure":str(cflerror)
    })
with (out/"summary_Re5.csv").open("w",newline="") as f:
    w=csv.DictWriter(f,fieldnames=list(summary[0]));w.writeheader();w.writerows(summary)
with (out/"drag_history_Re5.csv").open("w",newline="") as f:
    fields=["Re_D","U_inf","case","step","time","Cd_CV_fictitious_domain_candidate",
            "Cd_Lamb_candidate","mass_flux_signed","divergence_l2"]
    w=csv.DictWriter(f,fieldnames=fields,extrasaction="ignore");w.writeheader();w.writerows(history)
print("Created",out/"summary_Re5.csv", "and",out/"drag_history_Re5.csv")
for item in summary:
    print(f"Re={item['Re_D']:>4} {item['status']:<18} step={item['last_step']}")
