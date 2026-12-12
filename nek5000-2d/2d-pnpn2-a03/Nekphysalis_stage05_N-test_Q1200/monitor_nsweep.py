#!/usr/bin/env python3
from pathlib import Path
import re, math

R = Path(__file__).resolve().parent
pat = re.compile(
    r"Step\s+(\d+).*?t\s*=\s*([0-9EeDd+.\-]+).*?"
    r"C\s*=\s*([0-9EeDd+.\-]+)", re.I
)

done = run = err = nolog = 0
print("case                                             step       t      CFL status")

for d in sorted(R.glob("U13_U6400_P6_HN*_GL64_S1S1_Q1200_32MPI_CVFIX")):
    outs = sorted(
        list(d.glob("slurm_*.log")) + list(d.glob("slurm-*.out")),
        key=lambda p: p.stat().st_mtime
    )
    errs = sorted(
        list(d.glob("slurm_*.err")),
        key=lambda p: p.stat().st_mtime
    )
    step = 0
    t = 0.0
    cfl = float("nan")
    status = "NOLOG"
    txt = ""
    etxt = ""

    if outs:
        txt = outs[-1].read_text(errors="ignore")
        status = "RUN"
        for m in pat.finditer(txt):
            step = int(m.group(1))
            try:
                t = float(m.group(2).replace("D","E").replace("d","e"))
                cfl = float(m.group(3).replace("D","E").replace("d","e"))
            except ValueError:
                pass

    if errs:
        etxt = errs[-1].read_text(errors="ignore")

    low = (txt + "\n" + etxt).lower()
    bad = [
        "emergency exit", "cfl runaway", "segmentation fault",
        "fatal", "out of memory", "oom_kill", "an error occured",
        "an error occurred", "s35bm error"
    ]
    if any(x in low for x in bad):
        status = "ERROR"
    elif (d/"RUN_COMPLETE.json").is_file():
        status = "DONE"
    elif step >= 20000 or t >= 0.999999:
        status = "CHECK"

    if status == "DONE":
        done += 1
    elif status in ("RUN", "CHECK"):
        run += 1
    elif status == "ERROR":
        err += 1
    else:
        nolog += 1

    cs = "-" if not math.isfinite(cfl) else f"{cfl:.4f}"
    print(f"{d.name:<48} {step:6d} {t:7.3f} {cs:>8} {status}")

print(
    f"\nSUMMARY done={done} run={run} error={err} "
    f"nolog={nolog} total={done+run+err+nolog}"
)
