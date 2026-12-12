#!/usr/bin/env python3
from pathlib import Path
import csv,re,collections
R=Path(__file__).resolve().parent
pat=re.compile(r"Step\s+(\d+).*?t\s*=\s*([0-9EeDd+.\-]+).*?C\s*=\s*([0-9EeDd+.\-]+)",re.I)
counts=collections.Counter()
print(f"{'case':48s} {'step':>8s} {'t':>10s} {'CFL':>10s} status")
for r in csv.DictReader((R/'cases.csv').open()):
 d=R/r['case'];logs=sorted(d.glob('slurm_*.log'),key=lambda p:p.stat().st_mtime);step=t=cfl='-';status='NOLOG'
 if logs:
  p=logs[-1];txt=p.read_text(errors='replace');err=p.with_suffix('.err');low=(txt+(err.read_text(errors='replace') if err.exists() else '')).lower();last=None
  for match in pat.finditer(txt):last=match
  if last:step,t,cfl=last.groups()
  status='UNVERIFIED'
  if any(x in low for x in ('emergency exit','cfl runaway','segmentation fault','fatal','an error occurred','an error occured')):status='ERROR'
 if (d/'RUN_COMPLETE.json').is_file():status='OUTPUT_COMPLETE'
 counts[status]+=1;print(f"{d.name:48s} {step:>8s} {t:>10s} {cfl:>10s} {status}")
print(dict(counts))
