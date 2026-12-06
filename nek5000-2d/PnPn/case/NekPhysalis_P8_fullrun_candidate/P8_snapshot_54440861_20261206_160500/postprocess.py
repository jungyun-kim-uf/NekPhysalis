#!/usr/bin/env python3
import argparse,csv,math,re
from pathlib import Path
ap=argparse.ArgumentParser()
ap.add_argument("results",type=Path)
a=ap.parse_args()
out=a.results
records={};cfl={}
for line in (out/"trajectory.log").read_text(errors="replace").splitlines():
    tok=line.split()
    if len(tok)==14 and tok[0]=="EXACT_WALL_FORCE_CLOSURE":
        k=int(tok[1]);v=[float(s.replace("D","E")) for s in tok[2:]]
        if not all(map(math.isfinite,v)):raise ValueError("nonfinite exact monitor")
        if k in records:raise ValueError("duplicate monitor step")
        records[k]=v
    if len(tok)==4 and tok[0]=="EXTERIOR_NODAL_CFL_BOUND":
        k=int(tok[1]);t,c=map(float,tok[2:])
        if not (math.isfinite(c) and abs(t-k*2e-5)<1e-10):raise ValueError("bad CFL record")
        cfl[k]=c
if not records:raise SystemExit("No physical monitor records")
# The original monitor is printed before acceptance checks. A CFL record is emitted
# only after advance_session returns successfully. Exclude replay-only and rejected rows.
records={k:v for k,v in records.items() if k in cfl}
if not records:raise SystemExit("No confirmed completed advancement records")
area=4*math.pi*0.005**2
keys=["normal_rms","slip_rms","max_penetration","max_slip","absolute_leakage","cd_pressure","cd_viscous","cd_lamb_pressure","cd_lamb_viscous","coefficient_closure","pressure_map_rms","traction_map_rms"]
with (out/"physical_history.csv").open("w",newline="") as f:
    w=csv.writer(f);w.writerow(["step","time_s",*keys,"cd_total","cd_lamb_total","exterior_nodal_cfl_bound","penetration_L2_surface","slip_L2_surface"])
    for k,v in sorted(records.items()):
        w.writerow([k,k*2e-5,*v,v[5]+v[6],v[7]+v[8],cfl[k],math.sqrt(area)*v[0],math.sqrt(area)*v[1]])
print("LAST_MONITOR_STEP",max(records),"LAST_EXTERIOR_CFL_STEP",max(cfl,default=0))
try:
    import matplotlib
    matplotlib.use("Agg")
    import matplotlib.pyplot as plt
except ImportError:
    raise SystemExit("CSV saved; matplotlib not installed")
ks=sorted(records);ts=[k*2e-5 for k in ks]
for title,series in [
 ("surface_rms",{"normal":[records[k][0] for k in ks],"slip":[records[k][1] for k in ks]}),
 ("surface_max",{"penetration":[records[k][2] for k in ks],"slip":[records[k][3] for k in ks]}),
 ("drag",{"composite":[sum(records[k][5:7]) for k in ks],"Lamb":[sum(records[k][7:9]) for k in ks]}),
 ("closure",{"closure":[records[k][9] for k in ks]}),
 ("exterior_cfl_bound",{"exterior nodal bound":[cfl.get(k,float("nan")) for k in ks]})]:
    fig,ax=plt.subplots()
    for name,y in series.items():ax.plot(ts,y,label=name)
    if title=="exterior_cfl_bound":
        ax.axhline(.1,ls="--");ax.axhline(.2,ls="--")
    ax.set_xlabel("time (s)");ax.set_ylabel(title);ax.legend();fig.tight_layout()
    fig.savefig(out/(title+".png"),dpi=150);plt.close(fig)
# Validate the most recent exact surface quadrature file and plot distributions.
surf=[]
for f in out.glob("s32.surface.step*.csv"):
    m=re.fullmatch(r"s32\.surface\.step(\d+)\.csv",f.name)
    if m and int(m.group(1)) in records:surf.append((int(m.group(1)),f))
if surf:
    k,f=max(surf)
    with f.open(newline="") as h: data=list(csv.DictReader(h))
    if len(data)!=1024:raise ValueError("Surface quadrature point count")
    weights=[float(q["area_weight_fraction"]) for q in data]
    if abs(sum(weights)-1)>1e-12:raise ValueError("Surface quadrature weights")
    th=[float(q["theta_upstream_deg"]) for q in data]
    if sorted(th)!=th:raise ValueError("Angle order")
    with (out/"surface_integrals.csv").open("w",newline="") as h:
        w=csv.writer(h);w.writerow(["step","signed_leakage_m3_s","normal_L2_surface","slip_L2_surface"])
        w.writerow([k,area*sum(w*float(q["un_m_s"]) for w,q in zip(weights,data)),math.sqrt(area)*records[k][0],math.sqrt(area)*records[k][1]])
    for title,keys in [("surface_velocity",["uz_m_s","ur_m_s","un_m_s","ut_m_s"]),
        ("surface_pressure",["p_surface_gauge_map"]),("surface_traction",["tz_surface_gauge_map","tr_surface_gauge_map"])]:
        fig,ax=plt.subplots()
        for name in keys:ax.plot(th,[float(q[name]) for q in data],label=name)
        ax.set_xlabel("angle from upstream (deg)");ax.legend();ax.set_title(f"Step {k}");fig.tight_layout()
        fig.savefig(out/(title+".png"),dpi=150);plt.close(fig)
print("POSTPROCESSING_DONE")
