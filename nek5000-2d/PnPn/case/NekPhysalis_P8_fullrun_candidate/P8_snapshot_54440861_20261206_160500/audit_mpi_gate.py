#!/usr/bin/env python3
"""Check accepted rank files (headers, finite payload, bitwise replicated patch).
Does not test the MPI operator itself or shared-node label consistency.
"""
import sys, pathlib, struct, array, math
out=pathlib.Path(sys.argv[1]);steps=list(map(int,sys.argv[2:]))
ne,nu,nn,nx,nproc=6382,162,49,3465,32
for step in steps:
 patch=None
 for rank in range(nproc):
  lo=rank*ne//nproc;hi=(rank+1)*ne//nproc
  f=out/f's32.step{step}.rank{rank}.bin'
  raw=f.read_bytes()
  expected=(nx,nu*(hi-lo),nn*(hi-lo),lo+1,hi)
  if len(raw)!=20+8*sum(expected[:3]) or struct.unpack('<5i',raw[:20])!=expected:
   raise SystemExit(f'FAIL header/payload {f}')
  q=raw[20:20+8*nx]
  if patch is None:patch=q
  elif q!=patch:raise SystemExit(f'FAIL replicated patch {f}')
  vals=array.array('d');vals.frombytes(raw[20:])
  if sys.byteorder!='little':vals.byteswap()
  if not all(map(math.isfinite,vals)):raise SystemExit(f'FAIL nonfinite {f}')
 print('MPI_STATE_LAYOUT_REPLICA_PASS',step,nproc,flush=True)
