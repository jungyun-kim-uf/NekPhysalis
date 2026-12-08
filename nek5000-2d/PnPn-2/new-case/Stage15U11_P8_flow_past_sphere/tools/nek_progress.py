#!/usr/bin/env python3
"""Read-only Stage15U2 progress view; one row per completed PERF_STEP.
No CFL recomputation, no solver input or state changes. Python standard library.
"""
import argparse, math, re, sys

p=argparse.ArgumentParser(description=__doc__)
p.add_argument('log',nargs='?',help='existing raw log; omit to read stdin (tail -F)')
p.add_argument('--start',type=int,default=4000)
p.add_argument('--end',type=int,default=40000)
p.add_argument('--dt',type=float,default=2e-5)
a=p.parse_args()
if not (a.start<a.end and a.dt>0):p.error('invalid step window or dt')

def say(s): print(s,flush=True)
def num(s):
    v=float(s.replace('D','E').replace('d','e'))
    if not math.isfinite(v): raise ValueError('nonfinite record')
    return v

source=open(a.log,encoding='utf-8',errors='replace') if a.log else sys.stdin
rows={}; mode='unidentified'; n=0; total=0.; layout=False; host=False; last=None
say('Stage15U11 | completed timesteps | C_ext = exterior nodal CFL bound (not native CFL)')
say(f'Window: restart {a.start}, end {a.end}, DT={a.dt:.7E}; C_ext limit=0.2')
for raw in source:
    if not raw.endswith('\n'): continue
    line=raw.strip(); q=line.split()
    if not q: continue
    if line=='U2_NATIVE_LAYOUT_EXPORTED':
        layout=True; host=False; say('Native mesh layout exported (not CFD completion).');continue
    if line=='U2_NATIVE_MESH_PASS':
        host=True; say('Native mesh check passed.');continue
    m=re.match(r'^U8_MODE\s*(reference|trace|reaction|compact)(?:\s|$)',line)
    if m:
        if mode!='unidentified' and last is not None and last<a.end:
            say(f'Previous {mode}: last completed step {last}; end not observed.')
        mode=m.group(1)
        if mode=='reference':mode='U7 XXT reference'
        rows={};n=0;total=0.;last=None
        say('\n'+'='*78);say(f'MODE: {mode} | restart {a.start} -> {a.end}');say('='*78);continue
    k0=q[0]
    try:
        if k0=='STEP' and len(q)==12:
            k=int(q[1]);d=rows.setdefault(k,{})
            d.update(it=int(q[3]),status=int(q[5]),subfail=int(q[7]),rel=num(q[9]),patch=num(q[11]))
            if d['status'] or d['subfail']:say(f'WARNING {mode} step {k}: solver status={d["status"]}, subfail={d["subfail"]}')
        elif k0=='EXACT_WALL_FORCE_CLOSURE' and len(q)==14:
            rows.setdefault(int(q[1]),{})['wall']=[num(x) for x in q[2:]]
        elif k0=='EXTERIOR_NODAL_CFL_BOUND' and len(q)==4:
            rows.setdefault(int(q[1]),{}).update(t=num(q[2]),cfl=num(q[3]))
        elif k0=='U10R_TRIAL_AUDIT' and len(q)==7:
            rows.setdefault(int(q[1]),{})['trial']=[num(x) for x in q[2:]]
        elif k0=='PERF_STEP' and len(q)==3:
            k=int(q[1]);v=num(q[2]);d=rows.pop(k,{})
            if last is not None and k<=last:
                say(f'WARNING duplicate/nonmonotone step {k}; ignored');continue
            if not all(x in d for x in ('t','cfl','it','status','subfail','rel','patch','wall','trial')):
                say(f'WARNING step {k}: incomplete diagnostic records; raw PERF_STEP={v:.4f}s');continue
            if abs(d['t']-k*a.dt)>1e-10:say(f'WARNING step {k}: physical time inconsistent with supplied DT')
            n+=1;total+=v;last=k
            progress=f'{k}/{a.end}' if a.start<k<=a.end else str(k)
            wall=d['wall'];ok=(d['status']==d['subfail']==0 and d['rel']<=1e-11 and d['patch']<=1e-8 and max(wall[:2])<=1e-4 and max(wall[2:4])<=1e-3 and wall[9]<=1e-8 and 0<=d['cfl']<=.2 and max(d['trial'][:4])<=1e-12 and d['trial'][4]==0)
            say(f'Step {progress:>11}, t={d["t"]:.7E}, DT={a.dt:.7E}, C_ext={d["cfl"]:.6f}, step={v:7.3f}s, avg={total/n:7.3f}s')
            say(f'    {k:6d} Coupled FGMRES {d["it"]:3d}  RelRes={d["rel"]:.2E}  PatchRes={d["patch"]:.2E}')
            say(f'    {k:6d} Surface  NormalRMS={wall[0]:.2E}  SlipRMS={wall[1]:.2E}  Cd={sum(wall[5:7]):.6f}')
            say(f'    {k:6d} Trial  U={d["trial"][0]:.2E}  P={d["trial"][1]:.2E}')
            say(f'    {k:6d} Fluid done  {v:.3f}s  {"OK" if ok else "CHECK RAW GATES"}')
            rows={j:z for j,z in rows.items() if j>k}
        elif k0=='U3_INVERSE_SETUP_SECONDS':say(f'    Patch inverse cache setup: {num(q[1]):.3f}s (not timestep time)')
        elif k0 in ('U4_STARTUP_AUDIT','U4_SETUP_SECONDS','U4_COARSE_POLICY','U7_COARSE_TOPOLOGY','U7_COARSE_ASSEMBLY','U7_XXT_AUDIT','U7_PRESSURE_PRE_AUDIT','U7_PATCH_AUDIT','U7_XXT_SETUP_SECONDS','U7_PATCH_SETUP_SECONDS','U8_PORT_LAYOUT','U8_PORT_AUDIT'):say(line)
        elif k0=='PERF_FIELD_IO' and len(q)==3:
            say(f'    Native field output: step {q[1]}, I/O={num(q[2]):.3f}s (separate from PERF_STEP)')
        elif line=='STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS':
            say(f'[{mode}] solver gates PASS; {n} recorded steps, mean={total/n:.3f}s/step' if n else f'[{mode}] solver gates PASS; no complete timing records in view')
        elif line=='U2_NATIVE_HOST_FINISHED':say('Native host finished; field/checkpoint audits may follow.')
        elif k0=='ACCEPTED_DIAGNOSTICS':say(line)
        elif k0=='MPI_STATE_LAYOUT_REPLICA_PASS':say(line)
        elif 'Compilation successful!' in line:say('Native compilation successful.')
        elif line.startswith(('Prepared verified U11','U11 END-TIME VALIDATION FINISHED','U11_RESTART_XUP_PASS','Initialization successfully completed','BENCHMARK FINISHED','ALL_U2_','U8_NATIVE_REJECT','FATAL:','ERROR','Error','error stop','Traceback','MPI_ABORT','CFL_BOUND_ABOVE_TARGET')):say(line)
        elif line.startswith('"regression":') or line.startswith('"status":'):say(line)
    except (ValueError,IndexError) as e:
        say(f'WARNING unparsed diagnostic: {line} ({e})')
if a.log:source.close()
if last is not None and last<a.end:say(f'Last completed: {mode}, step {last}; no completion beyond that in supplied log.')
