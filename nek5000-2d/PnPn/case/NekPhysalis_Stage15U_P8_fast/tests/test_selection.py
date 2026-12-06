#!/usr/bin/env python3
import tempfile,sys,struct,csv,math
from pathlib import Path
sys.path.insert(0,str(Path(__file__).resolve().parents[1]))
import select_candidate as g

def make(d,scale,perturb=0):
    d.mkdir()
    lines=[]
    for k in range(125,137):
        v=[1e-7+perturb,8e-8,5e-7,8e-7,1e-10,.1,.17,.1,.17,1e-11,.04,.05]
        lines.extend([
          f"STEP {k} ITERATIONS 40 STATUS 0 SUBFAIL 0 RELRES 1e-15 PATCH_RES 1e-13",
          "EXACT_WALL_FORCE_CLOSURE "+str(k)+" "+" ".join(map(str,v)),
          f"EXTERIOR_NODAL_CFL_BOUND {k} {k*2e-5:.12f} 0.093",
          f"PERF_ADVANCE {k} {scale} {scale*.8} {scale*.6} .01 .01 .01 .01 320 80",
          f"PERF_BLOCK {k} .01 .01 .01 .01 .01 .01 .01 100 100 100",
          f"PERF_STEP {k} {scale}"])
    lines+=["STAGE15_SESSION_LINEAR_PHYSICAL_GATES_PASS"]
    (d/"trajectory.log").write_text("\n".join(lines)+"\n")
    for k in range(134,137):
        for rank in range(2):
            (d/f"s32.step{k}.rank{rank}.bin").write_bytes(struct.pack("<5i7d",2,3,2,rank+1,rank+1,1,2,.4,.5,.6,.7,.8))
with tempfile.TemporaryDirectory() as t:
    t=Path(t)
    make(t/"legacy",20);make(t/"exact",3);make(t/"bad",2,2e-6)
    b=g.load_run(t/"legacy",124,136);c=g.load_run(t/"exact",124,136)
    assert b["median_step_s"]==20 and c["median_step_s"]==3
    assert max(g.compare_metrics(b,c).values())==0
    assert len(g.compare_payload(t/"legacy",t/"exact",136,nranks=2))==3
    bad=g.load_run(t/"bad",124,136)
    try:g.compare_metrics(b,bad)
    except ValueError:pass
    else:raise AssertionError("bad physics should fail")
    raw=(t/"exact/s32.step136.rank1.bin").read_bytes()
    q=list(struct.unpack("<5i7d",raw));q[7]+=1e-3
    (t/"exact/s32.step136.rank1.bin").write_bytes(struct.pack("<5i7d",*q))
    try:g.compare_payload(t/"legacy",t/"exact",136,nranks=2)
    except ValueError:pass
    else:raise AssertionError("bad raw state should fail")
    print("MANUFACTURED_SELECTION_PARSER_AND_REJECTION_TESTS_PASS")
