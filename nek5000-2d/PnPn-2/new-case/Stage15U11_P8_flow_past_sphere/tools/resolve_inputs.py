#!/usr/bin/env python3
"""Resolve existing U11 inputs; never generate/replace scientific inputs.
stdout is shell-quoted exports, stderr is diagnostic output. A user-supplied
path is authoritative (never silently substituted). Auto-search is bounded
and refuses ambiguity. Actual fixture SHA and BDF replay remain batch gates.
"""
import hashlib
import os
from pathlib import Path
import shlex
import socket
import sys
from prepare_solver import HELPERS

DEFAULT_NEK='/blue/bala1s/jungyun.kim/Nek5000_physalis_2d'
CASE_SUB='run/2d-pnpn2-stage1-Temporal_constraint_preservation'
NAMES={'ST':('Stage15ST',), 'GATE_DIR':('Stage14Q_MPI_trajectory_gate',),
       'FAST_DIR':('NekPhysalis_Stage15U_P8_fast','Stage15U8_P8_flow_past_sphere'),
       'CHECKPOINT_DIR':('compact',)}
REQUIRED={'ST':['data_SHA256.txt','fixture_SHA256.txt','initial_s32.bin','exact_monitor.bin','graddiv.bin','factor4.bin'],
          'GATE_DIR':['mpi_fixture.bin','pre_compact.bin','history_exterior.bin','patch_history.bin'],
          'FAST_DIR':list(HELPERS),
          'CHECKPOINT_DIR':[f's32.step{k}.rank{r}.bin' for k in (3998,3999,4000) for r in range(32)]}

def log(s): print(s,file=sys.stderr,flush=True)
def nonempty(p):
    try: return p.is_file() and p.stat().st_size>0
    except OSError: return False

def missing(key,p):
    if not p.is_dir():return ['directory not accessible']
    bad=[n for n in REQUIRED[key] if not nonempty(p/n)]
    if key=='FAST_DIR' and not bad:
        for n,h in HELPERS.items():
            try:
                if hashlib.sha256((p/n).read_bytes()).hexdigest()!=h: bad.append(n+' (SHA256 mismatch)')
            except OSError: bad.append(n+' (cannot read)')
    if key=='CHECKPOINT_DIR':
        report=p.parent/'u10r_report.json'
        if not (p/'RUN_OK').is_file():bad.append('U10R RUN_OK missing')
        if not nonempty(report) or hashlib.sha256(report.read_bytes()).hexdigest()!='a0d87ccbe2cb30e3803fa13d92d4337ab7c4bb4ece5063239c05885a18e78b0d':bad.append('U10R Job 54527849 exact report SHA256 mismatch')
        if not bad:
            for line in (Path(__file__).resolve().parent/'u10r_restart_SHA256SUMS.txt').read_text().splitlines():
                h,n=line.split()
                if hashlib.sha256((p/n).read_bytes()).hexdigest()!=h:bad.append(n+' (U10R accepted checkpoint SHA256 mismatch)')
    return bad

def scan(roots):
    result={k:set() for k in NAMES}
    def onerror(e):log('INPUT SEARCH WARNING: '+str(e))
    for root in roots:
        if not root.is_dir():continue
        for current,dirs,_ in os.walk(root,followlinks=False,onerror=onerror):
            p=Path(current)
            depth=len(p.relative_to(root).parts)
            for d in dirs:
                for k,names in NAMES.items():
                    if d in names:result[k].add((p/d).resolve())
            if depth>=5:dirs[:]=[]
            else:dirs[:]=[d for d in dirs if not d.startswith(('.', 'physalis_obj')) and d not in ('native_layout','core','3rd_party','__pycache__')]
    return result

def resolve(env,case):
    nek=Path(env.get('NEK_BASE') or DEFAULT_NEK).expanduser().resolve()
    root=Path(env.get('CASE_ROOT') or nek/CASE_SUB).expanduser().resolve()
    gs=Path(env.get('GS_LIB') or nek/'3rd_party/gslib/lib/libgs.a').expanduser().resolve()
    values={'NEK_BASE':nek,'CASE_ROOT':root,'GS_LIB':gs}
    log(f'INPUT HOST: {socket.gethostname()} | cwd={case} | job={env.get("SLURM_JOB_ID","login")}')
    for k,p in values.items():log(f'INPUT PATH: {k}={p}')
    if not nek.is_dir() or not root.is_dir() or not nonempty(nek/'bin/makenek') or not nonempty(nek/'3rd_party/gslib/lib/libgs.a') or not nonempty(gs):
        raise ValueError('Nek5000/CASE_ROOT/GSLIB not accessible; set NEK_BASE, CASE_ROOT, GS_LIB explicitly')
    defaults={k:root/n[0] for k,n in NAMES.items()}
    defaults['CHECKPOINT_DIR']=root/'Stage15U10R_P8_flow_past_sphere'/'benchmark_54527849'/'compact'
    unresolved=[]; errors=[]
    for k,p in defaults.items():
        explicit=bool(env.get(k)); p=Path(env[k]).expanduser().resolve() if explicit else p.resolve()
        bad=missing(k,p)
        if not bad: values[k]=p
        elif explicit:
            errors.append(f'{k}={p}: {len(bad)} missing/invalid entries: {", ".join(bad[:4])}')
        else:
            unresolved.append(k);log(f'INPUT DEFAULT UNAVAILABLE: {k}={p}: {len(bad)} missing/invalid entries: {", ".join(bad[:4])}')
    if errors:raise ValueError('Explicit inputs unavailable (no automatic substitution):\n  '+'\n  '.join(errors))
    if unresolved:
        # Prefer scoped search roots. Only unique, complete named candidates accepted.
        roots=list(dict.fromkeys([root,case.parent.resolve(),(nek/'run').resolve()]+([Path(env['INPUT_SEARCH_ROOT']).expanduser().resolve()] if env.get('INPUT_SEARCH_ROOT') else [])))
        log('INPUT SEARCH ROOTS (bounded depth): '+', '.join(map(str,roots)))
        found=scan(roots)
        for k in unresolved:
            good=sorted(p for p in found[k] if not missing(k,p))
            # FAST helper bytes are hash-pinned; prefer original named FAST directory.
            if k=='FAST_DIR':
                original=[p for p in good if p.name==NAMES[k][0]]
                if original:good=original
            if len(good)!=1:
                errors.append(f'{k}: {len(good)} complete candidates; set {k} explicitly. Candidates: '+', '.join(map(str,good)))
            else:values[k]=good[0];log(f'INPUT RESOLVED: {k}={good[0]}')
    if errors:raise ValueError('\n  '.join(errors))
    for k in ('NEK_BASE','CASE_ROOT','GS_LIB','ST','GATE_DIR','FAST_DIR','CHECKPOINT_DIR'):log(f'INPUT PASS: {k}={values[k]}')
    log('INPUT PREFLIGHT PASS (file presence + FAST helper SHA256; original fixture SHA and MPI BDF replay required in batch)')
    return values

if __name__=='__main__':
    try:
        for k,p in resolve(os.environ,Path(__file__).resolve().parent.parent).items():print(f'export {k}={shlex.quote(str(p))}')
    except (ValueError,OSError) as e:
        log('FATAL: '+str(e));sys.exit(2)
