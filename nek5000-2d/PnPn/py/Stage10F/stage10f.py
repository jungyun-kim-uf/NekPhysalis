#!/usr/bin/env python3
"""Research kernel: local linearized monolithic system, not a Nek runtime patch."""
import argparse, json, hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import solve, svdvals
def norm(x): return float(np.linalg.norm(x))
def assemble(a, mode):
    H,G,D,S,U,P,E,F = [a[k] for k in ('H','G','D','S','U','P','E','F')]
    n,m,k=H.shape[0],D.shape[0],U.shape[1]
    # U/P are total coefficient derivatives of momentum/continuity residuals
    # E/F are extraction derivatives on free fields; T is direct constrained contribution.
    T=a['T']; beta=float(a['beta'])
    if mode=='native': D,S,P=a['Dn'],a['Sn'],a['Pn']
    if mode=='adjoint': G=-D.T
    if mode=='frozen': U=np.zeros_like(U); P=np.zeros_like(P)
    A=np.block([[H,G,U],[D,S,P],[-E,-F,np.eye(k)-T]])
    return A
def run(a,mode):
    A=assemble(a,mode)
    b=np.concatenate([a['rm'],a['rdn'] if mode=='native' else a['rd'],a['rc']])
    sig=svdvals(A); cond=float(sig[0]/sig[-1]) if sig[-1]>0 else float('inf')
    if not np.isfinite(cond) or cond>1e12: raise ValueError(f'ill-conditioned: {cond}')
    x=solve(A,b)
    n=a['H'].shape[0]; m=a['D'].shape[0]
    u,p,c=x[:n],x[n:n+m],x[n+m:]
    return x,dict(mode=mode,condition=cond,relative_residual=norm(A@x-b)/max(norm(b),1e-30),
      original_momentum=norm(a['H']@u+a['G']@p+a['U']@c-a['rm']),
      physical_continuity=norm(a['D']@u+a['S']@p+a['P']@c-a['rd']),
      native_continuity=norm(a['Dn']@u+a['Sn']@p+a['Pn']@c-a['rdn']),
      coefficient_residual=norm(c-a['E']@u-a['F']@p-a['T']@c-a['rc']),
      adjoint_defect=norm(a['G']+a['D'].T)/max(norm(a['G']),1e-30))
def fixture():
    rng=np.random.default_rng(10); n,m,k=12,4,3
    X=rng.normal(size=(n,n)); H=X.T@X+5*np.eye(n)
    D=rng.normal(size=(m,n)); G=-D.T; S=np.zeros((m,m))
    U=rng.normal(size=(n,k))*.1; P=rng.normal(size=(m,k))*.1
    E=rng.normal(size=(k,n))*.02; F=rng.normal(size=(k,m))*.02
    T=np.eye(k)*.1
    # algebraic control ONLY, not manufactured PDE
    a=dict(H=H,G=G,D=D,S=S,U=U,P=P,E=E,F=F,T=T,beta=.01,
      Dn=D+.03*rng.normal(size=D.shape),Sn=S,Pn=P)
    x=rng.normal(size=n+m+k); b=assemble(a,'coupled')@x
    a.update(rm=b[:n],rd=b[n:n+m],rdn=b[n:n+m],rc=b[n+m:])
    return a,x
def main():
    p=argparse.ArgumentParser(); p.add_argument('--input',type=Path); p.add_argument('--mode',choices=['native','adjoint','frozen','coupled'],default='coupled'); p.add_argument('--out',type=Path,required=True); p.add_argument('--self-test',action='store_true'); args=p.parse_args()
    if args.out.exists(): raise FileExistsError(args.out)
    if args.self_test:
        a,ref=fixture(); x,r=run(a,args.mode); r['evidence']='synthetic algebraic only'; r['reference_error']=norm(x-ref)
        if args.mode in ('coupled','adjoint'): assert r['reference_error']<1e-10
        assert r['relative_residual']<1e-10
    else:
        if args.input is None: p.error('--input required')
        with np.load(args.input,allow_pickle=False) as z: a={k:z[k] for k in z.files}
        if not all(np.isfinite(v).all() for v in a.values()): raise ValueError('nonfinite input')
        x,r=run(a,args.mode); r['evidence']='supplied matrix response; provenance not independently verified'
        r['input_sha256']=hashlib.sha256(args.input.read_bytes()).hexdigest()
    args.out.mkdir(parents=True)
    (args.out/'report.json').write_text(json.dumps(r,indent=2,allow_nan=False))
    np.save(args.out/'increment.npy',x)
    print(json.dumps(r,indent=2))
if __name__=='__main__': main()
