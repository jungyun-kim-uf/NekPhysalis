#!/usr/bin/env python3
"""Stage9P: matched-dt PNPN p-order study from immutable 9N HARMONIC.

Experimental P3/P4/P6/P8/P10/P12/P16 equal-order; mixed MPI resources, uniform 6400
elements, dt=5e-6, t=0.8. Same HN3/QE16/GRAD_MOD and harmonic
pressure continuation. No grad-div, exact trace, IBM forcing, or
post-solve modification. NumPy/SciPy required. No external Python
generator dependencies. Existing case inputs are verified and copied.
The actual full Nek5000 MPI build and new CFD runs must be validated on HPC.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(k,"1")
import argparse, hashlib, json, re, shutil, subprocess, tarfile, traceback
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi
from scipy.interpolate import BarycentricInterpolator
from scipy.spatial import cKDTree
from scipy.optimize import brentq
from numpy.polynomial.legendre import Legendre, leggauss

A=0.005
NU=1e-4
CUT=.5
LAM=(.001,.01)
DT=5e-6
STEPS=160000
INTERVAL=40000
RANKS=32
ACTIVE_HN=3 # offline analyzer default; improvement driver may select HN5
BETA=-np.expm1(.25*np.log1p(-.01))
ORDERS=(3,4,6,8,10,12,16)
RANK_MAP={3:8,4:8,6:32,8:32,10:32,12:64,16:64}
def ranks_for(p): return RANK_MAP[p]
MILESTONES=(1,2,3,10,25,100,400,4000,10000,20000,40000,80000,120000,160000)
BASE_MANIFEST="b29f3a0704f5477b8c2cf110fa34780b06fb4faf9dc7b95b3acccb2b022baccf"
BASE_BINARY_SHA={20000:"85391836c37e4c3f2aac4e9f5eb0df46b02fba827a3be8214bd97275192f3b3e",
                 40000:"42e46f127150f658befc84a356ba3dbe6f12c3f629d2902780b90184738d27cb"}
BF_CD={"Cd_pressure":0.5119577047717532,"Cd_viscous":0.5766151366409902,"Cd":1.0885728414127434}

def req(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()
def dump(p,x):
    Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")
def once(s,a,b):
    req(s.count(a)==1,"source anchor not unique: "+repr(a[:100]))
    return s.replace(a,b,1)
def readmanifest(p):
    rows=[]
    for line in Path(p).read_text().splitlines():
        h,s=line.split("  ",1)
        q=Path(s)
        req(re.fullmatch("[0-9a-f]{64}",h) and not q.is_absolute()
            and ".." not in q.parts,"invalid manifest entry: "+s)
        rows.append((h,s))
    req(len({s for h,s in rows})==len(rows),"duplicate manifest entries")
    return rows
def verify(d):
    rows=readmanifest(d/"QH_INPUT_SHA256.txt")
    for h,s in rows:
        req((d/s).is_file() and sha(d/s)==h,"missing/changed input: "+str(d/s))
    return rows
def write_manifest(d,paths):
    req(len(set(paths))==len(paths),"duplicate manifest output")
    (d/"QH_INPUT_SHA256.txt").write_text("".join(sha(d/s)+"  "+s+"\n" for s in sorted(paths)))
def case_name(p): return f"P{p}_HARMONIC_MATCHED_DT"

def lamb(z,r,c,pressure=False):
    """Direct translation of verified s35ad_axisym8_vel/press.
       z,r dimensionless by a. Never evaluate singular solution at center."""
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    s=np.hypot(z,r)
    req(np.all(s>1e-12),"singular Lamb evaluation")
    mu=z/s; st=r/s
    ur=np.zeros_like(s); ut=ur.copy(); pr=ur.copy()
    for n,(P,F) in enumerate(np.asarray(c).reshape(-1,2),1):
        L=Legendre.basis(n)
        norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(mu); dY=-norm*st*L.deriv()(mu)
        a1=n*(n+3)/(2*(2*n+3))*s**(n+1)
        a2=.25*n*(n-2)*s**(-n)
        a3=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        b1=n*(n+1)*s**(n-1)
        b2=.5*n*(n-2)*(2*n+1)*s**(-n)
        b3=-.5*n*n*(2*n-1)*s**(-n-2)
        ar=a1/(n+3)-a3/n-.25*n*s**(-n)
        br=b1/(n+1)-b3/n-.5*n*(2*n+1)*s**(-n)
        at=(a1+a2+a3)/(n*(n+1))
        bt=(b1+b2+b3)/(n*(n+1))
        ur+=NU/A*(ar*P+br*F)*Y
        ut+=NU/A*(at*P+bt*F)*dY
        pr+=NU**2/A**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P
                    -n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    out=np.stack((ur*mu-ut*st,ur*st+ut*mu),axis=-1)
    return np.concatenate((out,pr[...,None]),axis=-1) if pressure else out


def nodes(p):
    x=np.r_[-1.,roots_jacobi(p-1,1,1)[0],1.]
    # GLJ(alpha=0,beta=1); Lobatto interior roots alpha+1,beta+1.
    y=(np.r_[-1.,roots_jacobi(p-1,1,2)[0],1.]+1)/2
    z=np.r_[(x+1)/2-1,(x[1:]+1)/2]
    return z,y


def weights(x,q):
    return BarycentricInterpolator(x,np.eye(len(x)),axis=0)(q)


def grid(order):
    x,w=leggauss(order)
    return np.r_[(x-1)/2,(x+1)/2],np.tile(w/2,2)


def trace_matrix(z,y,mu):
    p=len(y)-1; nx=len(z)
    M=np.zeros((len(mu),nx*len(y)))
    r=np.sqrt(np.maximum(0,1-mu*mu))
    for start,mask in [(0,mu<0),(p,mu>=0)]:
        iz=np.arange(start,start+p+1)
        ids=(iz[:,None]*len(y)+np.arange(len(y))[None,:]).ravel()
        M[np.ix_(mask,ids)]=np.einsum("qi,qj->qij",
              weights(z[iz],mu[mask]),weights(y,r[mask])).reshape(mask.sum(),-1)
    return M


def rotate(v,mu):
    r=np.sqrt(np.maximum(0,1-mu*mu))
    return np.c_[v[:,0]*mu+v[:,1]*r,-v[:,0]*r+v[:,1]*mu]


def rms(v,w):
    return np.sqrt(np.sum(w[:,None]*v*v,axis=0)/sum(w))


def radial_trace_matrix(z,y,mu):
    """Derivative with respect to s/a at the physical wall, from the same SEM polynomial."""
    p=len(y)-1
    M=np.zeros((len(mu),len(z)*len(y)))
    r=np.sqrt(np.maximum(0,1-mu*mu))
    for start,mask in [(0,mu<0),(p,mu>=0)]:
        iz=np.arange(start,start+p+1)
        ids=(iz[:,None]*len(y)+np.arange(len(y))[None,:]).ravel()
        x=mu[mask]; rr=r[mask]
        X=BarycentricInterpolator(z[iz],np.eye(len(iz)),axis=0)
        Y=BarycentricInterpolator(y,np.eye(len(y)),axis=0)
        d=np.einsum("qi,qj,q->qij",X.derivative(x),Y(rr),x)
        d+=np.einsum("qi,qj,q->qij",X(x),Y.derivative(rr),rr)
        M[np.ix_(mask,ids)]=d.reshape(mask.sum(),-1)
    return M


def lamb_radial(mu,c):
    """Dimensionless radial derivative a*dU/ds, one-sided fourth-order stencil."""
    r=np.sqrt(np.maximum(0,1-mu*mu))
    h=1e-4
    return sum(k*lamb(mu*(1+i*h),r*(1+i*h),c)
               for i,k in enumerate([-25,48,-36,16,-3]))/(12*h)


def model(p,lam):
    z,y=nodes(p)
    Z,R=np.meshgrid(z,y,indexing="ij")
    s=np.hypot(Z,R).ravel()
    zf=Z.ravel(); rf=R.ravel()
    ext=s>1+1e-12
    interior=(s>=CUT)&(s<1-1e-12)
    E=np.zeros((len(s),2,6))
    for k in range(6):
        c=np.eye(6)[k].reshape(3,2)
        E[ext,:,k]=lamb(zf[ext],rf[ext],c)
    G=np.zeros_like(E)
    if lam is not None:
        reg,eta=lam
        q,w=grid(256); M=trace_matrix(z,y,q); W=np.sqrt(w/2)
        D=radial_trace_matrix(z,y,q)
        exact=np.stack([lamb_radial(q,c) for c in np.eye(6)],axis=-1)
        for comp in range(2):
            ids=np.flatnonzero(interior&((rf>1e-12)|(comp==0)))
            B=np.vstack([M[:,ids]*W[:,None],
                         eta*D[:,ids]*W[:,None],
                         reg*np.eye(len(ids))])
            rhs=np.vstack([-(M@E[:,comp,:])*W[:,None],
                eta*(exact[:,comp,:]-D@E[:,comp,:])*W[:,None],
                np.zeros((len(ids),6))])
            G[ids,comp,:]=np.linalg.lstsq(B,rhs,rcond=None)[0]
    req(np.max(abs(G[~interior]))==0,"ghost support")
    req(np.max(abs(G[rf<1e-12,1,:]))==0,"axis radial velocity")
    return z,y,E,G


def model_metrics(p,lam,c):
    z,y,E,G=model(p,lam)
    V=(E+G)@np.asarray(c).ravel()
    q,w=grid(512); M=trace_matrix(z,y,q)
    d=rotate(M@V,q)
    qd=np.cos(np.linspace(np.pi,0,4097))
    dense=rotate(trace_matrix(z,y,qd)@V,qd)
    return dict(Un_rms=float(rms(d,w)[0]),Ut_rms=float(rms(d,w)[1]),
                Un_sample_max=float(np.max(abs(dense[:,0]))),
                Ut_sample_max=float(np.max(abs(dense[:,1]))),
                max_abs_ghost=float(np.max(abs(G@np.asarray(c).ravel()))),
                radial_derivative_error_Un_Ut=rms(rotate(radial_trace_matrix(z,y,q)@V-lamb_radial(q,c),q),w).tolist())


def extraction_matrix(n,r):
    a=1/r
    ap=(1-.5*n*(2*n-1)/(n+1)*a**(2*n+1))*r**n
    bp=-n*(2*n-1)*(2*n+1)/(n+1)*a**(n+1)
    au=.25*n*(2*(n+3)/(2*n+3)+(n-2-n*(2*n+1)/(2*n+3)*a*a)*a**(2*n+1))*r**(n+1)
    bu=n*(n+1+.5*((n-2)*(2*n+1)*r*r-n*(2*n-1))*a**(2*n+1))*r**(n-1)
    return np.array([[ap,bp],[au,bu]])


def split_rule(order):
    q=1.14
    t=np.sqrt(1-1/q**2)
    edges=(-1.,-1/q,-t,0.,t,1/q,1.)
    x,w=leggauss(order)
    return np.vstack([np.c_[.5*(a+b)+.5*(b-a)*x,.5*(b-a)*w]
                      for a,b in zip(edges[:-1],edges[1:])])


def raw_from_rule(x,w,z,r,p):
    ut=-z*np.sqrt(np.maximum(0,1-x*x))+r*x
    pp=p-np.average(p,weights=w)
    cc=[]
    for n in range(1,ACTIVE_HN+1):
        L=Legendre.basis(n);norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(x);dY=-norm*np.sqrt(np.maximum(0,1-x*x))*L.deriv()(x)
        rhs=2*np.pi*np.array([A*A/NU**2*np.dot(w*Y,pp),A/NU*np.dot(w*dY,ut)])
        cc.extend(np.linalg.solve(extraction_matrix(n,1.14),rhs))
    return np.array(cc)


def fnum(x):
    return f"{float(x):.17e}".replace("e","d")


def fdata(name,vals):
    vals=list(vals)
    return "      data "+name+" /\n"+''.join(
       "     $ "+fnum(v)+(" /\n" if i==len(vals)-1 else ",\n")
       for i,v in enumerate(vals))


def drag(c):
    q,w=leggauss(128); r=np.sqrt(1-q*q)
    p=lamb(q,r,c,True)[:,2]
    p-=np.average(p,weights=w)
    h=5e-5
    grad=sum(k*lamb(q*(1+i*h),r*(1+i*h),c)
        for i,k in enumerate([-25,48,-36,16,-3]))/(12*h*A)
    tau=NU*(-r*grad[:,0]+q*grad[:,1])
    normal=2*NU*(q*grad[:,0]+r*grad[:,1])
    cp=float(4*np.dot(w,-p*q)); cv=float(4*np.dot(w,normal*q-tau*r))
    return {"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}


def get_sub(s,name):
    start=s.index("      subroutine "+name)
    m=re.search(r"(?im)^      (?:subroutine|(?:real|integer|logical) function|function) \w+",s[start+10:])
    req(m is not None,"subroutine end not found: "+name)
    end=start+10+m.start()
    return start,end,s[start:end]

def stored_map(usr):
    _,_,s=get_sub(usr,"sn_apply_ghost")
    M=np.zeros((17,9,2,6)); seen=set()
    for m in re.finditer(r"data \(sn_map\(i,(\d+),(\d+),(\d+)\),i=1,17\) /\n(.*?) /",s,re.S):
        j,k,l=map(int,m.groups()[:3])
        v=[float(x.replace("d","e")) for x in re.findall(r"[+-]?\d+\.\d+d[+-]\d+",m.group(4),re.I)]
        req(len(v)==17 and (j,k,l) not in seen,"baseline map data")
        M[:,j-1,k-1,l-1]=v;seen.add((j,k,l))
    req(len(seen)==9*2*6,"baseline map coverage")
    return M

def cage_geometry(z,r):
    # Geometry preflight for the unique two-cut-element GLL/GLJ union.
    Z,R=np.meshgrid(z,r,indexing="ij"); S=np.hypot(Z,R)
    I=S<1-1.e-12
    cross=np.zeros_like(I)
    cross[:-1,:]|=I[:-1,:]!=I[1:,:];cross[1:,:]|=I[:-1,:]!=I[1:,:]
    cross[:,:-1]|=I[:,:-1]!=I[:,1:];cross[:,1:]|=I[:,:-1]!=I[:,1:]
    U=S[cross&~I]; P=S[cross&I]
    req(len(U)>0 and len(P)>0 and P.min()>0 and P.max()<1,
        "invalid graph-shell preflight")
    return {"unique_patch_velocity_cage_nodes":int(len(U)),
            "unique_patch_pressure_cage_nodes":int(len(P)),
            "velocity_radius_min_max_a":[float(U.min()),float(U.max())],
            "pressure_radius_min_max_a":[float(P.min()),float(P.max())],
            "extraction_outside_cage":bool(U.max()<1.14),
            "scope":"two cut elements, exact geometric classification; runtime masks remain authoritative"}

def patch_usr(usr,p):
    n=p+1; nz=2*p+1
    z,r,E,G=model(p,LAM)
    M=G.reshape(nz,n,2,6)
    if p==8:
        # Keep the exact stored P8 map (the dt-refined control).
        req(np.max(abs(M-stored_map(usr)))<1.e-10,"P8 ghost map regression")
    else:
        start,end,s=get_sub(usr,"sn_apply_ghost")
        s=once(s,"      real sn_z(17),sn_r(9),sn_map(17,9,2,6)",
               f"      real sn_z({nz}),sn_r({n}),sn_map({nz},{n},2,6)")
        i=s.index("      data sn_z /")
        j=s.index("      sn_tol=1.0d-8",i)
        new=fdata("sn_z",z)+fdata("sn_r",r)
        for k in range(6):
            for comp in range(2):
                for jj in range(n):
                    new+=fdata(f"(sn_map(i,{jj+1},{comp+1},{k+1}),i=1,{nz})",
                               M[:,jj,comp,k])
        req(all(len(l)<=72 for l in new.splitlines()),"new fixed-form DATA line length")
        s=s[:i]+new+"\n"+s[j:]
        req(s.count("sn_i+8*(sn_patch(sn_e)-1)")==2,"ghost index anchors")
        s=s.replace("sn_i+8*(sn_patch(sn_e)-1)",f"sn_i+{p}*(sn_patch(sn_e)-1)")
        usr=usr[:start]+s+usr[end:]
        # Only the three verified order-specific guards, seven operands.
        usr=once(usr,"lx2.ne.lx1.or.lx1.ne.9) then",
                 f"lx2.ne.lx1.or.lx1.ne.{n}) then")
        usr=once(usr,"      if (lx1.ne.9.or.ly1.ne.9.or.lx2.ne.9\n     $ .or.ly2.ne.9.or..not.ifaxis.or..not.ifsplit.or.ifstrs)",
                 f"      if (lx1.ne.{n}.or.ly1.ne.{n}.or.lx2.ne.{n}\n"
                 f"     $ .or.ly2.ne.{n}.or..not.ifaxis.or..not.ifsplit.or.ifstrs)")
        usr=once(usr,"     $ lx1.ne.9.or.lx2.ne.9.or.lz1.ne.1) call exitt",
                 f"     $ lx1.ne.{n}.or.lx2.ne.{n}.or.lz1.ne.1) call exitt")
        req(not re.search(r"\b(?:lx1|ly1|lx2|ly2)\.ne\.9\b",usr,re.I),
            "unported hardcoded P8 guard")
    usr=once(usr,"      beta_coeff       = 0.01000000",
             "      beta_coeff       = "+fnum(BETA))
    # Keep four physical-time output milestones; preserve early-step checks.
    st=usr.index("      logical function sf_want(sf_step)")
    en=usr.index("      subroutine sf_safety_check",st)
    old=usr[st:en]
    req(old.count("sf_step.eq.")==13,"milestone anchors")
    new=("      logical function sf_want(sf_step)\n"
         "      integer sf_step\n"
         "      sf_want=.false.\n"+
         "".join(f"      if (sf_step.eq.{k}) sf_want=.true.\n" for k in MILESTONES)+
         "      return\n      end\n\n")
    usr=usr[:st]+new+usr[en:]
    anchor="mod(istep,10000).eq.0 .or. lastep.eq.1))"
    req(usr.count(anchor)==3,"common-grid output cadence anchor")
    usr=usr.replace(anchor,"mod(istep,40000).eq.0 .or. lastep.eq.1))")
    req(r"\n" not in usr,"literal newline escape in Fortran")
    req("subroutine so_prepare_graddiv" not in usr,"wrong base: grad-div active")
    return usr,z,r,E,G

def patch_texts(size,par,sl,p):
    n=p+1
    size=once(size,"parameter (lx1=9)  ! GLL nodes: P=8",
              f"parameter (lx1={n})  ! GLL nodes: P={p}")
    size=once(size,"parameter (lxd=18)   ! legacy 2*lx1 workspace",
              f"parameter (lxd={2*n})   ! legacy 2*lx1 workspace")
    req("parameter (lx2=lx1)" in size and "parameter (lpmin=32)" in size,
        "PNPN / 32-rank SIZE mismatch")
    par=once(par,"dt = 2.00000000e-05","dt = 5.00000000e-06")
    par=once(par,"writeInterval = 10000","writeInterval = 40000")
    par=once(par,"numSteps = 40000","numSteps = 160000")
    sl=once(sl,"#SBATCH --job-name=SN9N32_HARMONIC",f"#SBATCH --job-name=SN9P_P{p}")
    sl=once(sl,'echo "SN9N P8_CORE_HARMONIC cold-start, ranks=32"',
            f'echo "SN9P {case_name(p)} cold-start, ranks=32"')
    req(sl.count("40000")==3,"SLURM step-count anchors")
    sl=sl.replace("40000","160000")
    ranks=ranks_for(p)
    size=once(size,"parameter (lpmin=32)",f"parameter (lpmin={ranks})")
    # Update every rank-related occurrence in the audited 9N SLURM template.
    sl=sl.replace("32",str(ranks)) # verified template has no unrelated literal 32
    if p in (3,4):
        sl=once(sl,"#SBATCH --nodes=1",
                "#SBATCH --nodes=1\n#SBATCH --account=ccmt\n#SBATCH --qos=ccmt")
    req(f"#SBATCH --ntasks={ranks}" in sl and
        f"#SBATCH --ntasks-per-node={ranks}" in sl,"rank SLURM mismatch")
    return size,par,sl

def patch_inputs(src,p,c):
    usr,z,r,E,G=patch_usr((src/"set.usr").read_text(),p)
    size,par,sl=patch_texts((src/"SIZE").read_text(),(src/"set.par").read_text(),
                           (src/"set.slurm").read_text(),p)
    geometry=cage_geometry(z,r)
    pf={"order":p,"dt":DT,"beta":float(BETA),"geometry":geometry,
        "fixed_coefficient_model":model_metrics(p,LAM,c),
        "scope":"offline Lamb-dependent target map, NOT numerical CFD convergence"}
    return {"set.usr":usr,"SIZE":size,"set.par":par,"set.slurm":sl},z,r,E,G,pf

def prepare(args):
    src=args.previous/"P8_CORE_HARMONIC"
    req(args.out.resolve()!=args.previous.resolve(),"output cannot equal source")
    req(not args.out.exists(),"output exists: never overwrite")
    req(sha(src/"QH_INPUT_SHA256.txt")==BASE_MANIFEST,"not the verified 9N32 HARMONIC input manifest")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 32","9N baseline incomplete")
    rows=verify(src);req(len(rows)==165,"unexpected baseline input count")
    req(set(args.orders).issubset(ORDERS) and len(set(args.orders))==len(args.orders),"orders")
    for k,h in BASE_BINARY_SHA.items():
        req(sha(src/f"set0.f{k//10000:05d}")==h,"baseline binary checksum")
    hist=np.loadtxt(src/"ne_coeff_history.dat",ndmin=2)
    req(hist.shape==(120003,8) and np.isfinite(hist).all(),"9N coefficient history")
    c=hist[-3:,6:8]
    # Run all pure patches and geometry preflights before making a directory.
    patches={p:patch_inputs(src,p,c) for p in args.orders}
    args.out.mkdir(parents=True)
    configs={}
    for p,(texts,z,r,E,G,pf) in patches.items():
        d=args.out/case_name(p);d.mkdir()
        paths=[s for _,s in rows]
        for _,s in rows:
            dst=d/s;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/s,dst)
        for name,txt in texts.items(): (d/name).write_text(txt)
        if p!=8:
            # Offline provenance, not a runtime input to the Fortran map.
            np.savez(d/"sp_ghost_map.npz",z=z,r=r,E=E,G=G,
                     sn_map=G.reshape(2*p+1,p+1,2,6),
                     regularization=np.array(LAM),order=p)
        dump(d/"sp_porder_preflight.json",pf);paths.append("sp_porder_preflight.json")
        cfg=json.loads((d/"sf_config.json").read_text())
        cfg.update(order=p,pressure_order=p,dt=DT,steps=STEPS,ranks=ranks_for(p),
                   ccmt=(p in (3,4)),
                   geometry_preflight=pf["geometry"],
                   primary_convergence_eligible=pf["geometry"]["extraction_outside_cage"],
                   beta=float(BETA),write_interval=INTERVAL,milestones=list(MILESTONES),
                   source_case="9N32 P8_CORE_HARMONIC",
                   stage9p_variant=case_name(p),stage9n_variant="HARMONIC",
                   pressure_rhs="unmodified 9N PLAN4 curl-curl (no 9O correction)",
                   status="experimental_p_order_port_MPI_unvalidated")
        dump(d/"sf_config.json",cfg)
        (d/"QH_READY").write_text("Stage9P original-coupling PNPN matched-dt p-order test\n")
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        write_manifest(d,paths)
        configs[case_name(p)]=cfg
        print(case_name(p),json.dumps(pf["geometry"]))
        if not pf["geometry"]["extraction_outside_cage"]:
            print("WARNING: cage/extraction overlap; diagnostic case, not primary convergence evidence")
    dump(args.out/"QH_PAIR.json",configs)
    # Freeze independent common-coordinate and surface samples of existing 9N.
    grid=common_grid()
    refs=[]
    for k in BASE_BINARY_SHA:
        field=Field(src/f"set0.f{k//10000:05d}")
        req(field.step==k,"9N checkpoint step")
        w=field.wall(gauss_wall()[0])
        data=field.affine_sample(grid[:,:2])
        f=args.out/f"sp_reference_9N_t{k*4:06d}.npz"
        np.savez(f,grid=grid,samples=data,wall=w,coeff=hist[hist[:,0]==k,6:8],
                 time=field.time)
        refs.append(sha(f)+"  "+f.name+"\n")
    (args.out/"SP_REFERENCE_SHA256.txt").write_text("".join(refs))
    (args.out/"QH_PAIR_READY").write_text(sha(args.out/"QH_PAIR.json")+"\n")
    check(args.out)

def check(root):
    req(sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(bool(cfg),"empty cases")
    for h,s in readmanifest(root/"SP_REFERENCE_SHA256.txt"):
        req(sha(root/s)==h,"reference sample checksum")
    for name,c in cfg.items():
        req(name==case_name(c["order"]) and c["order"] in ORDERS
            and c["steps"]==STEPS and c["ranks"]==ranks_for(c["order"])
            and c["dt"]==DT and c["ccmt"]==(c["order"] in (3,4)),"case configuration")
        d=root/name;verify(d)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        print(name,"CHECKSUM PASS")
    return cfg

# -------- Independent binary-field validation --------
# Nek output is a GLL polynomial representation, including the axis
# elements in the already audited 9N/9O FP64 XUP outputs.
def gauss_wall():
    q,w=leggauss(512)
    return np.r_[(q-1)/2,(q+1)/2],np.tile(w/4,2)

def common_grid():
    # columns z/a, r/a, dimensionless volume weights (2*pi cancels),
    # region code. Legacy common grid plus distinct near-wall shells.
    z,r=np.meshgrid(-5+(np.arange(120)+.5)*.125,
                    (np.arange(40)+.5)*.125,indexing="ij")
    mask=np.hypot(z,r)>=1.3
    z=z[mask];r=r[mask]
    req(len(z)==4634,"common-grid count")
    reg=np.where(np.hypot(z,r)<3,3,np.where((z>=0)&(r<=2),4,5))
    rows=[np.c_[z,r,r*.125**2,reg]]
    x,w=leggauss(24);mu,wm=leggauss(128)
    # Exclude the 0.001a strip from the BF volume sample because its
    # stored sphere geometry can differ by about 0.00053a. Wall
    # quantities are evaluated independently on the physical sphere.
    for lo,hi,reg in [(1.001,1.14,1),(1.14,1.3,2)]:
        R=(lo+hi)/2+(hi-lo)/2*x
        wr=w*(hi-lo)/2
        S,M=np.meshgrid(R,mu,indexing="ij")
        W=wr[:,None]*wm[None,:]*S**2
        rows.append(np.c_[(S*M).ravel(),(S*np.sqrt(1-M*M)).ravel(),
                          W.ravel(),np.full(S.size,reg)])
    return np.vstack(rows)

class Field:
    def __init__(self,path):
        import struct
        self.path=Path(path)
        b=self.path.read_bytes();h=b[:132].decode("ascii").split()
        req(len(h)>=12 and h[0]=="#std","unsupported Nek field header")
        word,n,ny,nz,nel,nelg=map(int,h[1:7])
        req(word in (4,8) and n==ny and n>=3 and nz==1 and nel==nelg,
            "requires one 2-D field containing all elements")
        req(h[9:12]==["0","1","XUP"],"requires single-file XUP (no extra scalars)")
        self.n=n;self.ne=nel;self.word=word
        self.time=float(h[7]);self.step=int(h[8])
        ends=[e for e in ("<",">") if abs(struct.unpack(e+"f",b[132:136])[0]-6.54321)<1.e-4]
        req(len(ends)==1,"invalid endian marker")
        e=ends[0];nn=n*n;off=136+4*nel
        req(len(b)==off+nel*nn*5*word,"unsupported field byte layout")
        self.ids=np.frombuffer(b,dtype=e+"i4",count=nel,offset=136).copy()
        req(np.array_equal(np.sort(self.ids),np.arange(1,nel+1)),"global element IDs")
        a=np.frombuffer(b,dtype=e+f"f{word}",offset=off)
        req(np.isfinite(a).all(),"nonfinite field")
        self.X=a[:nel*2*nn].reshape(nel,2,n,n).transpose(0,1,3,2)
        self.V=a[nel*2*nn:nel*4*nn].reshape(nel,2,n,n).transpose(0,1,3,2)
        self.P=a[nel*4*nn:].reshape(nel,n,n).transpose(0,2,1)
        self.x=np.r_[-1.,roots_jacobi(n-2,1,1)[0],1.]
        self.B=BarycentricInterpolator(self.x,np.eye(n),axis=0)
        self.center=(self.X[:,:,0,0]+self.X[:,:,-1,-1])/2
        self.tree=cKDTree(self.center)
        self.affine=(nel==6400 and np.max(abs(self.X[:,0]-self.center[:,0,None,None]
                  -A/2*self.x[None,:,None]))<1.e-9 and
                  np.max(abs(self.X[:,1]-self.center[:,1,None,None]
                  -A/2*self.x[None,None,:]))<1.e-9)
        self.lookup={int(k):i for i,k in enumerate(self.ids)}

    def _affine_eval(self,k,z,r):
        # z,r in physical coordinates, all points in the specified element.
        k=np.asarray(k,int);q=2*(np.c_[z,r]-self.center[k])/A
        req(np.max(abs(q))<=1+1.e-8,"point outside selected affine element")
        q=np.clip(q,-1,1)
        wz,wr=self.B(q[:,0]),self.B(q[:,1])
        dz,dr=self.B.derivative(q[:,0])*2/A,self.B.derivative(q[:,1])*2/A
        v=self.V[k]
        val=np.einsum("qi,qj,qcij->qc",wz,wr,v)
        zz=np.einsum("qi,qj,qcij->qc",dz,wr,v)
        rr=np.einsum("qi,qj,qcij->qc",wz,dr,v)
        pp=np.einsum("qi,qj,qij->q",wz,wr,self.P[k])
        # column order: uz,ur,p,duz/dz,duz/dr,dur/dz,dur/dr
        return np.c_[val,pp,zz[:,0],rr[:,0],zz[:,1],rr[:,1]]

    def affine_sample(self,xy):
        req(self.affine,"expected verified uniform affine mesh")
        xy=np.asarray(xy,float)*A
        _,k=self.tree.query(xy)
        return self._affine_eval(k,xy[:,0],xy[:,1])

    def wall(self,mu):
        req(self.affine,"expected uniform sphere patch")
        mu=np.asarray(mu,float)
        st=np.sqrt(np.maximum(0,1-mu*mu))
        k=np.where(mu<0,self.lookup[72],self.lookup[73])
        req(np.max(abs(self.center[k,0]-np.where(mu<0,-A/2,A/2)))<1.e-10
            and np.max(abs(self.center[k,1]-A/2))<1.e-10,"cut element geometry")
        return self._affine_eval(k,A*mu,A*st)

    def _eval_ref(self,k,xi,eta,with_field=False):
        # Curved isoparametric element; physical derivatives use J^{-1}.
        wx=self.B(float(xi));wy=self.B(float(eta))
        dx=self.B.derivative(float(xi));dy=self.B.derivative(float(eta))
        X=self.X[k]
        val=np.einsum("i,j,cij->c",wx,wy,X)
        J=np.column_stack([np.einsum("i,j,cij->c",dx,wy,X),
                           np.einsum("i,j,cij->c",wx,dy,X)])
        if not with_field:return val,J
        V=self.V[k]
        u=np.einsum("i,j,cij->c",wx,wy,V)
        D=np.column_stack([np.einsum("i,j,cij->c",dx,wy,V),
                           np.einsum("i,j,cij->c",wx,dy,V)])
        det=np.linalg.det(J)
        req(np.isfinite(det) and abs(det)>1.e-20,"singular BF mapping")
        D=D@np.linalg.inv(J)
        p=np.einsum("i,j,ij->",wx,wy,self.P[k])
        return val,J,np.r_[u,p,D.ravel()]

    def _inverse(self,k,target):
        tol=2.e-11 if self.word==8 else 1.e-9
        x=np.zeros(2)
        # Damped Newton, do not accept an extrapolated exterior point.
        for it in range(24):
            X,J=self._eval_ref(k,*x);err=X-target
            norm=np.linalg.norm(err)
            if norm<tol and np.max(abs(x))<=1+2.e-7:
                return np.clip(x,-1,1)
            try: step=np.linalg.solve(J,err)
            except np.linalg.LinAlgError:return None
            if not np.isfinite(step).all():return None
            ok=False
            for damping in (1.,.5,.25,.125,.0625):
                q=x-damping*step
                if np.max(abs(q))>1.5:continue
                val,_=self._eval_ref(k,*q)
                if np.linalg.norm(val-target)<norm:
                    x=q;ok=True;break
            if not ok:return None
        return None

    def curved_sample(self,xy):
        # Optional BF reference; fail closed per point, never silently
        # extrapolate. The output retains an explicit valid mask.
        if self.affine:
            return self.affine_sample(xy),np.ones(len(xy),bool)
        xy=np.asarray(xy,float)*A
        lo=self.X.min(axis=(2,3));hi=self.X.max(axis=(2,3))
        margin=1.e-6*A
        out=np.full((len(xy),7),np.nan);valid=np.zeros(len(xy),bool)
        for j,q in enumerate(xy):
            cand=np.flatnonzero(np.all(q>=lo-margin,axis=1)&np.all(q<=hi+margin,axis=1))
            if not len(cand):
                # Curved polynomial extrema can be between output nodes.
                _,cand=self.tree.query(q,k=min(16,self.ne));cand=np.atleast_1d(cand)
            cand=cand[np.argsort(np.linalg.norm(self.center[cand]-q,axis=1))]
            for k in cand:
                xi=self._inverse(int(k),q)
                if xi is None:continue
                val,J,v=self._eval_ref(int(k),*xi,with_field=True)
                if np.isfinite(v).all():
                    out[j]=v;valid[j]=True;break
        return out,valid

    def bf_wall(self,mu):
        # Find actual conforming boundary faces whose nodes lie on the
        # stored sphere. Compare on the same theta, using radial normal.
        # Geometry deviation is measured and reported, not hidden.
        key_tol=A*(1.e-8 if self.word==8 else 2.e-6)
        faces={}
        def face(k,side):
            X=self.X[k]
            return (X[:,0,:] if side==0 else X[:,-1,:] if side==1
                    else X[:,:,0] if side==2 else X[:,:,-1])
        def coords(side,x):
            return (-1.,x) if side==0 else (1.,x) if side==1 else (x,-1.) if side==2 else (x,1.)
        for k in range(self.ne):
            for side in range(4):
                v=face(k,side)
                a,b=(tuple(np.rint(q/key_tol).astype(np.int64)) for q in (v[:,0],v[:,-1]))
                key=tuple(sorted((a,b)))
                faces.setdefault(key,[]).append((k,side))
        wall=[]
        for copies in faces.values():
            if len(copies)!=1:continue
            k,side=copies[0];v=face(k,side)
            if np.max(abs(np.linalg.norm(v,axis=0)/A-1))>0.002:continue
            theta=np.arctan2(v[1],v[0])
            req(np.all(theta>=-1.e-5) and np.all(theta<=np.pi+1.e-5),
                "BF wall outside expected upper meridional plane")
            theta=np.clip(theta,0,np.pi)
            d=np.diff(theta)
            req(np.all(d>=-1.e-8) or np.all(d<=1.e-8),"nonmonotone BF wall face")
            if abs(theta[-1]-theta[0])>1.e-8:
                wall.append((min(theta[0],theta[-1]),max(theta[0],theta[-1]),k,side))
        req(len(wall)>0,"no sphere boundary faces identified; BF geometry not certified")
        wall.sort()
        req(wall[0][0]<1.e-5 and abs(wall[-1][1]-np.pi)<1.e-5,
            "incomplete BF sphere boundary")
        req(all(abs(wall[i][1]-wall[i+1][0])<1.e-5 for i in range(len(wall)-1)),
            "BF wall face gaps/overlaps")
        hi=np.array([x[1] for x in wall]);data=[];radius=[];normal_angle=[]
        for t in np.arccos(np.clip(mu,-1,1)):
            idx=min(int(np.searchsorted(hi,t,side="left")),len(wall)-1)
            lo,up,k,side=wall[idx]
            req(lo-1.e-5<=t<=up+1.e-5,"BF wall sample coverage")
            def fun(q):
                X,_=self._eval_ref(k,*coords(side,q))
                return np.arctan2(X[1],X[0])-t
            l,r=fun(-1),fun(1)
            if abs(l)<1.e-9:q=-1.
            elif abs(r)<1.e-9:q=1.
            else:
                req(l*r<0,"cannot bracket BF theta")
                q=brentq(fun,-1,1,xtol=1.e-13)
            X,J,v=self._eval_ref(k,*coords(side,q),with_field=True)
            rr=np.linalg.norm(X)/A
            radius.append(rr)
            tangent=J[:,1] if side in (0,1) else J[:,0]
            tangent/=np.linalg.norm(tangent)
            radial=np.array([np.cos(t),np.sin(t)])
            normal_angle.append(np.degrees(np.arcsin(np.clip(abs(tangent@radial),0,1))))
            data.append(v)
        radius=np.asarray(radius)
        req(np.max(abs(radius-1))<=.002,"BF surface geometry tolerance")
        return np.asarray(data),{"boundary_faces":len(wall),
                "max_radius_error_a":float(np.max(abs(radius-1))),
                "max_normal_angle_deg":float(max(normal_angle)),
                "scope":"stored curved BF wall evaluated at same polar angle; radial sphere normal and ideal sphere measure"}

def divergence(data,rhat):
    rr=np.asarray(rhat)*A
    term=np.divide(data[:,1],rr,out=data[:,6].copy(),where=abs(rr)>1.e-14)
    return data[:,3]+data[:,6]+term

def wall_values(d,mu,w=None,gauge=None):
    st=np.sqrt(np.maximum(0,1-mu*mu))
    un=d[:,0]*mu+d[:,1]*st;ut=-d[:,0]*st+d[:,1]*mu
    p=d[:,2]
    if gauge is None:gauge=float(w@p) if w is not None else 0.
    p=p-gauge
    szz=2*NU*d[:,3];srr=2*NU*d[:,6];szr=NU*(d[:,4]+d[:,5])
    snz=szz*mu+szr*st;snr=szr*mu+srr*st
    tau=-st*snz+mu*snr
    nv=mu*snz+st*snr
    return np.c_[un,ut,p,tau,nv-p,divergence(d,st),nv],gauge

def lamb_wall(mu,c,w=None,gauge=None):
    st=np.sqrt(np.maximum(0,1-mu*mu))
    p=lamb(mu,st,c,True)[:,2]
    if gauge is None:gauge=float(w@p) if w is not None else 0.
    p-=gauge
    d=lamb_radial(mu,c)/A
    tau=NU*(-st*d[:,0]+mu*d[:,1])
    nv=2*NU*(mu*d[:,0]+st*d[:,1])
    return np.c_[p,tau,nv-p],gauge

def wrms(v,w):
    return float(np.sqrt(np.sum(w*np.asarray(v)**2)/sum(w)))

def wall_metrics(v,L,mu,w):
    st=np.sqrt(np.maximum(0,1-mu*mu))
    du=np.sqrt(v[:,0]**2+v[:,1]**2)
    cp=float(8*w@(-v[:,2]*mu));cv=float(8*w@(v[:,6]*mu-v[:,3]*st))
    d=v[:,2:5]-L
    return dict(Un_rms=wrms(v[:,0],w),Ut_rms=wrms(v[:,1],w),
                vector_rms=wrms(du,w),mean_Un=float(w@v[:,0]),
                div_rms=wrms(v[:,5],w),pressure_mismatch_rms=wrms(d[:,0],w),
                shear_mismatch_rms=wrms(d[:,1],w),
                normal_traction_mismatch_rms=wrms(d[:,2],w),
                traction_vector_mismatch_rms=wrms(np.hypot(d[:,1],d[:,2]),w),
                pressure_relative_RMS=wrms(d[:,0],w)/max(wrms(L[:,0],w),1.e-30),
                shear_relative_RMS=wrms(d[:,1],w)/max(wrms(L[:,1],w),1.e-30),
                traction_relative_RMS=wrms(np.hypot(d[:,1],d[:,2]),w)/max(wrms(np.hypot(L[:,1],L[:,2]),w),1.e-30),
                net_flux_m3_s=float(4*np.pi*A*A*(w@v[:,0])),
                raw_Cd={"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv})

def region_errors(grid,a,b,valid=None):
    if valid is None:valid=np.ones(len(grid),bool)
    result={}
    for name,mask in [("legacy_exterior",grid[:,3]>=3),
            ("near_wall_1p001_1p14",grid[:,3]==1),("extraction_shell_1p14_1p3",grid[:,3]==2),
            ("near_field_1p3_3",grid[:,3]==3),("wake",grid[:,3]==4),
            ("far_field",grid[:,3]==5)]:
        m=mask&valid; w=grid[m,2]
        entry={"count":int(m.sum()),"requested":int(mask.sum()),
               "complete":bool(np.all(valid[mask]))}
        if len(w):
            du=a[m,:2]-b[m,:2]
            entry.update(axial_rms=wrms(du[:,0],w),radial_rms=wrms(du[:,1],w),
                         vector_rms=wrms(np.linalg.norm(du,axis=1),w),
                         reference_vector_rms=wrms(np.linalg.norm(b[m,:2],axis=1),w),
                         relative_vector_rms=wrms(np.linalg.norm(du,axis=1),w)/
                             max(wrms(np.linalg.norm(b[m,:2],axis=1),w),1.e-30))
        result[name]=entry
    return result

def field_audit(field,c,grid,out=None,tag=""):
    mu,w=gauss_wall()
    wd=field.wall(mu);v,gauge=wall_values(wd,mu,w)
    L,gL=lamb_wall(mu,c,w)
    metrics=wall_metrics(v,L,mu,w)
    # Uniform theta profile plus explicit two-side quadrature for norms.
    theta=np.linspace(0,np.pi,14401);m=np.cos(theta)
    vv,_=wall_values(field.wall(m),m,gauge=gauge)
    ll,_=lamb_wall(m,c,gauge=gL)
    metrics.update(Un_sample_max=float(np.max(abs(vv[:,0]))),
                   Ut_sample_max=float(np.max(abs(vv[:,1]))),
                   Un_peak_theta_deg=float(np.degrees(theta[np.argmax(abs(vv[:,0]))])),
                   Ut_peak_theta_deg=float(np.degrees(theta[np.argmax(abs(vv[:,1]))])))
    data=field.affine_sample(grid[:,:2])
    div=divergence(data,grid[:,1])
    for name,mask in [("legacy_exterior",grid[:,3]>=3),("near_wall",grid[:,3]==1),
                      ("extraction_shell",grid[:,3]==2)]:
        metrics[name+"_div_rms"]=wrms(div[mask],grid[mask,2])
    if out is not None:
        np.savetxt(out/f"surface_{tag}.csv",np.c_[np.degrees(theta),m,vv,ll],
                   delimiter=",",comments="",
                   header="theta_deg,mu,Un,Ut,p_meanfree,shear,Tn_meanfree,div,viscous_Tn,p_Lamb_meanfree,shear_Lamb,Tn_Lamb_meanfree")
        np.savez(out/f"native_{tag}.npz",grid=grid,data=data,mu=mu,w=w,
                 wall=wd,coeff=c,time=field.time)
    return metrics,data,wd


def coefficient_history(d):
    h=np.loadtxt(d/"ne_coeff_history.dat",ndmin=2)
    req(h.shape[1]==8 and len(h)%ACTIVE_HN==0 and np.isfinite(h).all(),"coefficient history format")
    steps=len(h)//ACTIVE_HN-1
    req(np.array_equal(h[:,0],np.repeat(np.arange(steps+1),ACTIVE_HN)) and
        np.array_equal(h[:,1],np.tile(np.arange(1,ACTIVE_HN+1),steps+1)),"coefficient history coverage")
    raw=h[:,4:6].reshape(-1,2*ACTIVE_HN);com=h[:,6:8].reshape(-1,2*ACTIVE_HN)
    prev=np.vstack([np.zeros((1,2*ACTIVE_HN)),com[:-1]])
    beta=h[::ACTIVE_HN,3,None]
    req(np.max(abs(h[:,3]-np.repeat(beta[:,0],ACTIVE_HN)))<1.e-14,"nonuniform mode beta")
    rec=float(np.max(np.linalg.norm(com-(1-beta)*prev-beta*raw,axis=1)/
                         np.maximum(1,np.linalg.norm(com,axis=1))))
    return h,raw,com,steps,rec

def histories(d,steps,expected_dt,expected_beta,ranks=32):
    h,raw,com,last,rec=coefficient_history(d)
    req(last==steps,"incomplete coefficient history")
    req(np.max(abs(h[:,3]-expected_beta))<1.e-13,"beta mismatch")
    req(np.max(abs(h[:,2]-h[:,0]*expected_dt))<1.e-8,"coefficient physical time mismatch")
    out={"steps":last,"beta":float(h[0,3]),"coefficient_recurrence_rel":rec}
    b=np.loadtxt(d/"ne_samples_qe16.dat",ndmin=2)
    ck=sorted(set(range(min(10,last)+1))|set(range(100,last+1,100)))
    req(b.shape==(96*len(ck),11) and np.isfinite(b).all(),"extraction history coverage")
    errs=[]
    for k,bb in zip(ck,b.reshape(-1,96,11)):
        bb=bb[bb[:,1].argsort()]
        req(np.all(bb[:,0]==k) and np.array_equal(bb[:,1],np.arange(1,97)),"extraction checkpoint")
        c=raw_from_rule(*bb[:,[3,4,8,9,10]].T)
        errs.append(float(np.linalg.norm(c-raw[k])/max(1,np.linalg.norm(raw[k]))))
    out.update(extraction_checkpoints=len(ck),extraction_replay_max_rel=max(errs))
    req(rec<1.e-10 and max(errs)<1.e-10,"coefficient recurrence / replay failed")
    qr={}
    for k in (steps//2,steps):
        qq={}
        for n in (8,16,32,64):
            b=np.loadtxt(d/f"sp_quad_QE{n}_t{k:06d}.dat",ndmin=2)
            req(b.shape==(6*n,7) and np.isfinite(b).all(),"quadrature sample")
            qq[n]=raw_from_rule(*b[:,2:7].T)
        qr[str(k)]={str(n):float(np.linalg.norm(qq[n]-qq[64])/max(1,np.linalg.norm(qq[64]))) for n in qq}
    out["quadrature_relative_to_QE64"]=qr
    for name,ncol in [("sm_pressure_history.dat",7),("sm_pressure_cage_history.dat",7),
                      ("sm_velocity_history.dat",3),("sm_core_history.dat",5)]:
        b=np.loadtxt(d/name,ndmin=2)
        req(b.shape==(steps,ncol) and np.isfinite(b).all() and
            np.array_equal(b[:,0],np.arange(1,steps+1)),name+" coverage")
        out[name]={"last":b[-1].tolist(),"max_abs":np.max(abs(b),axis=0).tolist()}
        if name=="sm_pressure_history.dat":
            req(np.all(b[:,3]<=b[:,6]) and np.max(b[:,5])<=1.e-9,"pressure residual validation")
    b=np.loadtxt(d/"stage37_convergence_history.dat",ndmin=2)
    req(len(b)==steps and np.array_equal(b[:,0],np.arange(1,steps+1)) and
        np.isfinite(b).all(),"step history coverage")
    req(np.max(abs(b[:,2]-expected_dt))<1.e-12,"time-step mismatch")
    out["CFL_max"]=float(np.max(b[:,10]))
    log=(d/"qh_runtime.log").read_text(errors="replace")
    m=re.findall(r"^\s*(\d+)\s+PRES gmres\s+(\d+)",log,re.M)
    # Stage9U: one predictor followed by a fixed number of corrector solves.
    req(len(m)>0 and len(m)%steps==0,"GMRES coverage")
    ng=len(m)//steps
    gm=np.asarray(m,int).reshape(steps,ng,2)
    req(np.array_equal(gm[:,:,0],np.broadcast_to(np.arange(1,steps+1)[:,None],(steps,ng))),"GMRES step coverage")
    out["GMRES_solves_per_step"]=ng
    out["GMRES_median_p95_max"]=np.percentile(gm[:,0,1],[50,95,100]).tolist()
    out["GMRES_predictor_median_p95_max"]=out["GMRES_median_p95_max"]
    if ng>1:
        out["GMRES_corrector_median_p95_max"]=[np.percentile(gm[:,i,1],[50,95,100]).tolist() for i in range(1,ng)]
    out["runtime_success"]="run successful: dying" in log.lower()
    out["expected_ranks"]=ranks
    out["rank_match"]=bool(re.search(rf"Number of MPI ranks\s*:\s*{ranks}(?:\s|$)",log))
    req(out["runtime_success"] and out["rank_match"],"runtime / rank verification")
    mt=re.findall(r"total elapsed time\s*:\s*([0-9.Ee+-]+)",log,re.I)
    if mt:out["elapsed_s"]=float(mt[-1]);out["allocated_core_hours"]=float(mt[-1])*ranks/3600
    return out

def read_checkpoints(d,order,expected_dt):
    result={}
    for p in sorted(d.glob("set0.f[0-9]*")):
        field=Field(p)
        req(field.n==order+1 and field.word==8 and field.affine,"candidate field grid/precision")
        req(abs(field.time-field.step*expected_dt)<1.e-8,"checkpoint time")
        req(field.step not in result,"duplicate physical checkpoint")
        result[field.step]=p
    return result

def case_audit(d,order,expected_dt,steps,report,baseline=None,expected_beta=None,ranks=None):
    if ranks is None:ranks=ranks_for(order)
    d=Path(d);report=Path(report)
    report.mkdir(parents=True,exist_ok=True)
    result={"case":d.name,"order":order,"dt":expected_dt,"expected_ranks":ranks,
            "completion_marker":(d/"QH_COMPLETE").is_file() and
                                (d/"QH_COMPLETE").read_text().strip()==f"{steps} {ranks}",
            "checkpoints":{}}
    h,raw,com,last,rec=coefficient_history(d)
    result.update(last_coefficient_step=last,coefficient_recurrence_rel=rec)
    cage=d/"stage37_cage_audit.dat"
    if cage.exists():
        vals=cage.read_text().splitlines()[-1].split()
        result["cage_geometry"]={"q_over_a":float(vals[1]),"max_u_over_a":float(vals[5]),
                                 "gap_over_a":float(vals[8]),"status":vals[-1]}
        result["primary_convergence_eligible"]=float(vals[8])>0
    else:result["primary_convergence_eligible"]=False
    grid=common_grid(); ck=read_checkpoints(d,order,expected_dt)
    for k,p in sorted(ck.items()):
        req(k<=last,"checkpoint coefficient history missing")
        field=Field(p);c=com[k].reshape(ACTIVE_HN,2)
        metrics,data,wall=field_audit(field,c,grid,report,f"t{k:06d}")
        metrics["time"]=field.time;metrics["Lamb_Cd"]=drag(c)
        if abs(field.time-.4)<1.e-8:
            metrics["Lamb_Cd_relative_error_vs_stored_BF"]={
                key:(metrics["Lamb_Cd"][key]-v)/abs(v) for key,v in BF_CD.items()}
        if baseline is not None and (abs(field.time-.4)<1.e-8 or abs(field.time-.8)<1.e-8):
            refstep=int(round(field.time/DT))
            ref=Path(baseline)/f"sp_reference_9N_t{refstep:06d}.npz"
            if ref.exists():
                with np.load(ref,allow_pickle=False) as b:
                    req(np.array_equal(b["grid"],grid),"baseline common grid changed")
                    metrics["difference_vs_9N"]=region_errors(grid,data,b["samples"])
        result["checkpoints"][str(k)]=metrics
    if result["completion_marker"]:
        req(last==steps and set(ck)==set(range(steps//4,steps+1,steps//4)),
            "completion marker / checkpoint mismatch")
        if expected_beta is not None:
            result["solver"]=histories(d,steps,expected_dt,expected_beta,ranks)
            result["primary_convergence_eligible"] &= result["solver"]["CFL_max"]<=.5
    result["final_checkpoint_present"]=str(steps) in result["checkpoints"]
    dump(report/"case_audit.json",result)
    return result

def reference_bf(path,out):
    field=Field(path)
    req(abs(field.time-.4)<1.e-8,"BF field must match t=0.4")
    req(field.n==25,"expected P24 BF output (25 nodes)")
    req(not field.affine,"BF reference is not the uniform candidate grid")
    grid=common_grid();mu,w=gauss_wall()
    samples,valid=field.curved_sample(grid[:,:2])
    wall,geom=field.bf_wall(mu)
    v,g=wall_values(wall,mu,w)
    cp=float(8*w@(-v[:,2]*mu))
    cv=float(8*w@(v[:,6]*mu-v[:,3]*np.sqrt(1-mu*mu)))
    meta={"source":str(path),"sha256":sha(path),"order":field.n-1,
          "time":field.time,"step":field.step,"field_precision_bytes":field.word,
          "geometry":geom,"volume_sample_count":int(valid.sum()),
          "volume_requested":len(valid),"volume_complete":bool(np.all(valid)),
          "BF_ideal_sphere_Cd":{"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv},
          "stored_BF_Cd":BF_CD}
    np.savez(out/"bf_reference_t0p4.npz",grid=grid,data=samples,valid=valid,
             mu=mu,w=w,wall=wall,time=field.time)
    theta=np.linspace(0,np.pi,1441)
    p,_=field.bf_wall(np.cos(theta))
    vv,_=wall_values(p,np.cos(theta),gauge=g)
    np.savetxt(out/"bf_surface_t0p4.csv",np.c_[np.degrees(theta),np.cos(theta),vv],
               delimiter=",",comments="",header="theta_deg,mu,Un,Ut,p_meanfree,shear,Tn_meanfree,div,viscous_Tn")
    dump(out/"bf_reference_meta.json",meta)
    return meta

def compare_bf(candidate_npz,bf_npz):
    with np.load(candidate_npz,allow_pickle=False) as c,np.load(bf_npz,allow_pickle=False) as b:
        req(np.array_equal(c["grid"],b["grid"]) and np.array_equal(c["mu"],b["mu"])
            and np.array_equal(c["w"],b["w"]),"BF comparison grid mismatch")
        req(abs(float(c["time"])-float(b["time"]))<1.e-8,"BF comparison time mismatch")
        mu,w=c["mu"],c["w"]
        cv,_=wall_values(c["wall"],mu,w)
        bv,_=wall_values(b["wall"],mu,w)
        e=cv-bv
        return {"volume_velocity":region_errors(c["grid"],c["data"],b["data"],b["valid"]),
                "wall_pressure_RMS":wrms(e[:,2],w),"wall_shear_RMS":wrms(e[:,3],w),
                "wall_normal_traction_RMS":wrms(e[:,4],w),
                "wall_traction_vector_RMS":wrms(np.hypot(e[:,3],e[:,4]),w),
                "BF_wall_Un_RMS":wrms(bv[:,0],w),"BF_wall_Ut_RMS":wrms(bv[:,1],w),
                "pressure_relative_RMS":wrms(e[:,2],w)/max(wrms(bv[:,2],w),1.e-30),
                 "shear_relative_RMS":wrms(e[:,3],w)/max(wrms(bv[:,3],w),1.e-30),
                "normal_traction_relative_RMS":wrms(e[:,4],w)/max(wrms(bv[:,4],w),1.e-30),
                "traction_vector_relative_RMS":wrms(np.hypot(e[:,3],e[:,4]),w)/max(wrms(np.hypot(bv[:,3],bv[:,4]),w),1.e-30)}

def analyze(args):
    root=args.out
    cfg=check(root)
    report=root/"stage9p_analysis"
    req(not report.exists(),"analysis directory exists; move it aside to retain previous analysis")
    report.mkdir()
    result={"scope":"fixed-grid raw numerical velocity, matched physical times; no convergence claim from Cd",
            "cases":{},"successive_order_difference":{},"separated_cage_successive_order_difference":{}}
    for name,c in sorted(cfg.items(),key=lambda kv:kv[1]["order"]):
        try:
            result["cases"][name]=case_audit(root/name,c["order"],DT,STEPS,report/name,
                                              root,float(BETA))
        except Exception as e:
            result["cases"][name]={"error":str(e),"traceback":traceback.format_exc()}
            print(name,"AUDIT ERROR",str(e))
    # Do not allow a missing or partial case to masquerade as convergence.
    for k in (STEPS//2,STEPS):
        v={}
        for name,c in cfg.items():
            p=report/name/f"native_t{k:06d}.npz"
            if p.exists() and result["cases"][name].get("completion_marker",False):
                v[c["order"]]=p
        pairs={}
        for a,b in zip(sorted(v)[:-1],sorted(v)[1:]):
            with np.load(v[a],allow_pickle=False) as x,np.load(v[b],allow_pickle=False) as y:
                req(np.array_equal(x["grid"],y["grid"]),"order comparison grid mismatch")
                pairs[f"P{a}_vs_P{b}"]=region_errors(x["grid"],x["data"],y["data"])
        result["successive_order_difference"][str(k)]=pairs
        eligible={c["order"]:v[c["order"]] for name,c in cfg.items()
                  if c["order"] in v and c["primary_convergence_eligible"]
                  and result["cases"][name].get("primary_convergence_eligible",False)}
        clean={}
        for a,b in zip(sorted(eligible)[:-1],sorted(eligible)[1:]):
            with np.load(eligible[a],allow_pickle=False) as x,np.load(eligible[b],allow_pickle=False) as y:
                clean[f"P{a}_vs_P{b}"]=region_errors(x["grid"],x["data"],y["data"])
        result["separated_cage_successive_order_difference"][str(k)]=clean
    result["BF_comparison"]={"available":False}
    if args.bf_field is not None:
        try:
            meta=reference_bf(args.bf_field,report)
            bf={"available":True,"metadata":meta,"cases":{}}
            for name in cfg:
                p=report/name/f"native_t{STEPS//2:06d}.npz"
                if p.exists():
                    bf["cases"][name]=compare_bf(p,report/"bf_reference_t0p4.npz")
            result["BF_comparison"]=bf
        except Exception as e:
            result["BF_comparison"]={"available":False,"error":str(e),
                                     "traceback":traceback.format_exc()}
            print("BF AUDIT ERROR",str(e))
    dump(report/"stage9p_audit.json",result)
    print("Analysis:",report/"stage9p_audit.json")

def collect(args):
    root=args.out.resolve()
    req(root.is_dir() and not args.archive.exists(),"missing root or archive already exists")
    # All frozen inputs, all field checkpoints, actual diagnostics and logs.
    # Do not include executable/private duplicate build tree or object files.
    with tarfile.open(args.archive,"w:gz",compresslevel=4) as tar:
        for p in sorted(root.rglob("*")):
            rel=p.relative_to(root)
            if any(part in (".nek_qh","obj","__pycache__") for part in rel.parts):continue
            if not p.is_file() or p.is_symlink() or p.name=="nek5000":continue
            tar.add(p,arcname=str(Path(root.name)/rel),recursive=False)
        tar.add(Path(__file__).resolve(),arcname=Path(__file__).name,recursive=False)
        for script in getattr(args,"extra_scripts",[]):
            script=Path(script).resolve()
            if script!=Path(__file__).resolve():tar.add(script,arcname=script.name,recursive=False)
    print("Archive:",args.archive)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest="mode",required=True)
    p=sub.add_parser("prepare");p.add_argument("--previous",type=Path,required=True)
    p.add_argument("--out",type=Path,required=True);p.add_argument("--orders",nargs="+",type=int,choices=ORDERS,default=list(ORDERS))
    p=sub.add_parser("check");p.add_argument("--out",type=Path,required=True)
    p=sub.add_parser("analyze");p.add_argument("--out",type=Path,required=True);p.add_argument("--bf-field",type=Path)
    p=sub.add_parser("collect");p.add_argument("--out",type=Path,required=True);p.add_argument("--archive",type=Path,required=True)
    p=sub.add_parser("audit-case");p.add_argument("--case",type=Path,required=True);p.add_argument("--report",type=Path,required=True)
    p.add_argument("--order",type=int,required=True);p.add_argument("--dt",type=float,required=True);p.add_argument("--steps",type=int,required=True)
    p.add_argument("--beta",type=float);p.add_argument("--ranks",type=int)
    p=sub.add_parser("bf-reference");p.add_argument("--field",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    args=ap.parse_args()
    if args.mode=="prepare":prepare(args)
    elif args.mode=="check":check(args.out)
    elif args.mode=="analyze":analyze(args)
    elif args.mode=="collect":collect(args)
    elif args.mode=="audit-case":
        req(not args.report.exists(),"report directory exists")
        case_audit(args.case,args.order,args.dt,args.steps,args.report,expected_beta=args.beta,ranks=args.ranks)
    elif args.mode=="bf-reference":
        req(not args.out.exists(),"BF reference output exists")
        args.out.mkdir(parents=True);reference_bf(args.field,args.out)
if __name__=="__main__":main()
