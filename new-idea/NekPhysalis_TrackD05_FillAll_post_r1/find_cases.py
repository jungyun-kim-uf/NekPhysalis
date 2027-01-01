#!/usr/bin/env python3
"""Scan the run tree for finished TrackD05 Paper-A cases and pick one source per case.

A candidate is a directory with CASE_META.json, a set0.f* field at t=1 and the two
dtaset0.f* fields at steps N-2, N-1.  Smoke/pilot/large-domain directories are skipped.
If several complete copies exist (original + rerun), the one whose t=1 field is
newest is chosen.  Writes manifest.csv (all candidates) and chosen.txt (case<TAB>dir).
Edit chosen.txt by hand if you want a different copy.
"""
import argparse, json, csv, os, sys
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
from field_tools import header

def expected():
    h = [('h100', 6), ('h050', 6), ('h025', 6), ('h0125', 6), ('h025', 3), ('h025', 9), ('h025', 12)]
    names = [f'{g}_P{p}_{v}' for v in ('A', 'B', 'C', 'D', 'A2', 'B2', 'C2', 'D2', 'A3', 'B3', 'C3', 'D3', 'E') for g, p in h]
    names += [f'F2L_{g}_P{p}' for g, p in h]
    names += ['F2L_01_h025_P6_L4_Ne64_previous', 'F2L_02_h025_P6_L4_Ne64_zero', 'F2L_03_h025_P6_L6_Ne64_previous',
              'F2L_04_h025_P6_L8_Ne64_previous', 'F2L_05_h025_P6_L12_Ne64_previous', 'F2L_06_h025_P6_L4_Ne32_previous',
              'F2L_07_h025_P6_L4_Ne128_previous']
    return names

def check(d):
    meta = json.loads((d / 'CASE_META.json').read_text())
    sets = []
    for q in d.glob('set0.f[0-9][0-9][0-9][0-9][0-9]'):
        try: h = header(q); sets.append((h['step'], h['t'], q))
        except Exception: pass
    if not sets: return meta, 'no set0 field', None
    step, t, q = max(sets)
    if abs(t - 1) > 1e-8: return meta, f'final field t={t:g}', None
    dta = set()
    for x in d.glob('dtaset0.f[0-9][0-9][0-9][0-9][0-9]'):
        try: dta.add(header(x)['step'])
        except Exception: pass
    if not {step - 2, step - 1} <= dta: return meta, f'dtaset steps {sorted(dta)} lack {step-2},{step-1}', None
    return meta, 'COMPLETE_t1' + ('' if (d / 'RUN_COMPLETE.json').exists() else '_noRUN_COMPLETE'), q.stat().st_mtime

def main():
    p = argparse.ArgumentParser(description=__doc__)
    p.add_argument('base', type=Path, nargs='+'); a = p.parse_args()
    want = expected(); cand = []
    for base in a.base:
        for root, dirs, files in os.walk(base):
            dirs[:] = [x for x in dirs if not any(k in x.lower() for k in ('smoke', 'pilot', 'large_', '00post', 'fill_out', 'core_', 'obj'))]
            if 'CASE_META.json' not in files: continue
            d = Path(root)
            try: meta, status, mt = check(d)
            except Exception as e: meta, status, mt = {}, 'ERROR ' + repr(e), None
            name = meta.get('case', d.name)
            if name not in want: continue
            cand.append(dict(case=name, dir=str(d), status=status, mtime=mt or ''))
            print(f'{name:36s} {status:28s} {d}', flush=True)
    chosen = {}
    for c in cand:
        if c['mtime'] == '': continue
        if c['case'] not in chosen or c['mtime'] > chosen[c['case']]['mtime']: chosen[c['case']] = c
    for c in cand: c['chosen'] = chosen.get(c['case']) is c
    with open('manifest.csv', 'w', newline='') as fp:
        w = csv.DictWriter(fp, fieldnames=['case', 'chosen', 'status', 'mtime', 'dir']); w.writeheader(); w.writerows(cand)
    with open('chosen.txt', 'w') as fp:
        for n in want:
            if n in chosen: fp.write(f"{n}\t{chosen[n]['dir']}\n")
    miss = [n for n in want if n not in chosen]
    print(f'\nchosen {len(chosen)}/{len(want)} cases -> chosen.txt ; all candidates -> manifest.csv')
    print('no complete t=1 copy found for:', ' '.join(miss) if miss else 'none')

if __name__ == '__main__': main()
