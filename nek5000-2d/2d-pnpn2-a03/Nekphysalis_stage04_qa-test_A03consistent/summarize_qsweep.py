#!/usr/bin/env python3
from pathlib import Path
import csv,json,statistics,math
R=Path(__file__).resolve().parent
BF=1.0885416
rows=[]
def rptp(v):
    if not v:return float("nan")
    m=statistics.mean(v)
    return 100*(max(v)-min(v))/max(abs(m),1e-300)
for d in sorted(R.glob("U06_*_32MPI")):
    meta=json.loads((d/"CASE_META.json").read_text())
    f=d/"stage35AR_forces.dat"; dat=[]
    if f.exists():
        for ln in f.read_text(errors="ignore").splitlines():
            if not ln or ln.startswith("#"):continue
            q=ln.split()
            if len(q)>=8:
                try:dat.append([float(x.replace("D","E").replace("d","e")) for x in q[:8]])
                except:pass
    tail=[x for x in dat if x[1]>=0.60-1e-12]
    if tail:
        cv=[x[2] for x in tail];cl=[x[3] for x in tail];hh=[x[5] for x in tail]
        cvm=statistics.mean(cv);clm=statistics.mean(cl);hm=statistics.mean(hh)
        ecv=100*(cvm-BF)/BF;el=100*(clm-BF)/BF
        eg=100*abs(cvm-clm)/max((abs(cvm)+abs(clm))/2,1e-300)
        score=math.sqrt(ecv*ecv+el*el+eg*eg)
        hint="STEADY_HINT" if max(rptp(cv),rptp(cl),rptp(hh))<0.1 and tail[-1][1]>=0.999 else "CHECK_TAIL"
    else:
        cvm=clm=hm=ecv=el=eg=score=float("nan");hint="NO_TAIL"
    rows.append([meta["topology"],meta["q_over_a"],meta["cv_control_surface_q_over_a"],cvm,clm,hm,ecv,el,eg,score,hint,d.name])
fields=["topology","q_over_a","cv_radius_over_a","Cd_CV","Cd_Lamb","H10","e_CV_pct","e_Lamb_pct","gap_pct","score","tail_hint","case"]
with (R/"A03_QSWEEP_SUMMARY.csv").open("w",newline="") as fh:
    w=csv.writer(fh);w.writerow(fields);w.writerows(rows)
for r in rows:
    print(f"{r[0]:<5} q={r[1]:.3f} CdCV={r[3]:.6g} CdL={r[4]:.6g} score={r[9]:.4g} {r[10]}")
