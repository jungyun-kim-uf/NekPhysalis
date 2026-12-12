#!/usr/bin/env python3
"""Collect small diagnostics and input decks; optionally include fields."""
import argparse,csv,tarfile
from pathlib import Path
p=argparse.ArgumentParser();p.add_argument('--fields',action='store_true');p.add_argument('--output',default='Stage07_Re_validation_Q1200_results.tar.gz');a=p.parse_args();r=Path(__file__).resolve().parent
with tarfile.open(a.output,'x:gz') as t:
 for n in ['cases.csv','PREPARED.json','README.md']:
  if (r/n).is_file():t.add(r/n,arcname=n)
 for m in csv.DictReader((r/'cases.csv').open()):
  d=r/m['case'];names=['CASE_META.json','SIZE','set.par','set.box','set.slurm','set.usr','INPUT_SHA256SUMS.txt','RUN_STARTED','RUN_COMPLETE.json'];fs=[d/n for n in names]+list(d.glob('*.dat'))+list(d.glob('*.log'))+list(d.glob('*.err'))
  if a.fields:fs+=list(d.glob('set0.f*'))
  for f in sorted(set(fs)):
   if f.is_file():t.add(f,arcname=str(f.relative_to(r)))
