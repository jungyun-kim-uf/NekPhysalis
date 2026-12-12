#!/usr/bin/env python3
from pathlib import Path
import csv, json, statistics, math

R = Path(__file__).resolve().parent
BF = 1.0885416
rows = []

def rptp(v):
    if not v:
        return float("nan")
    m = statistics.mean(v)
    return 100.0 * (max(v)-min(v)) / max(abs(m), 1e-300)

for d in sorted(R.glob("U13_U6400_P6_HN*_GL64_S1S1_Q1140_32MPI_CVFIX")):
    meta = json.loads((d/"CASE_META.json").read_text())
    f = d/"stage35AR_forces.dat"
    dat = []
    if f.exists():
        for ln in f.read_text(errors="ignore").splitlines():
            if not ln or ln.startswith("#"):
                continue
            q = ln.split()
            if len(q) >= 8:
                try:
                    dat.append([
                        float(x.replace("D","E").replace("d","e"))
                        for x in q[:8]
                    ])
                except ValueError:
                    pass

    tail = [x for x in dat if x[1] >= 0.80-1e-12]
    if tail:
        cv = [x[2] for x in tail]
        cl = [x[3] for x in tail]
        hh = [x[5] for x in tail]
        cvm = statistics.mean(cv)
        clm = statistics.mean(cl)
        hm = statistics.mean(hh)
        ecv = 100.0*(cvm-BF)/BF
        el = 100.0*(clm-BF)/BF
        eg = 100.0*abs(cvm-clm)/max((abs(cvm)+abs(clm))/2.0,1e-300)
        score = math.sqrt(ecv*ecv + el*el + eg*eg)
        hint = (
            "STEADY_HINT"
            if max(rptp(cv),rptp(cl),rptp(hh)) < 0.1
            and tail[-1][1] >= 0.999
            else "CHECK_TAIL"
        )
    else:
        cvm=clm=hm=ecv=el=eg=score=float("nan")
        hint="NO_TAIL"

    rows.append({
        "harmonic_N": meta["harmonic_degree_N"],
        "q_harmonic": meta["harmonic_sampling_q_over_a"],
        "q_CV": meta["cv_control_surface_q_over_a"],
        "Cd_CV": cvm,
        "Cd_Lamb": clm,
        "H10": hm,
        "e_CV_pct": ecv,
        "e_Lamb_pct": el,
        "gap_pct": eg,
        "score": score,
        "tail_hint": hint,
        "last_force_time": dat[-1][1] if dat else float("nan"),
        "field_output_complete": (d/"RUN_COMPLETE.json").is_file(),
        "case": d.name
    })

rows.sort(key=lambda x: x["harmonic_N"])

if rows:
    fields = list(rows[0].keys())
    with (R/"Stage05_NSWEEP_Q1140_SUMMARY.csv").open("w", newline="") as fh:
        w = csv.DictWriter(fh, fieldnames=fields)
        w.writeheader()
        w.writerows(rows)

print("N qHarm qCV   Cd_CV      Cd_Lamb    H10        score   tail")
for r in rows:
    def fm(x,n=5):
        return "-" if not isinstance(x,float) or not math.isfinite(x) else f"{x:.{n}f}"
    print(
        f"{r['harmonic_N']:>1} "
        f"{r['q_harmonic']:.2f}  {r['q_CV']:.2f} "
        f"{fm(r['Cd_CV']):>10} {fm(r['Cd_Lamb']):>10} "
        f"{fm(r['H10'],2):>10} {fm(r['score'],3):>7} "
        f"{r['tail_hint']}"
    )
