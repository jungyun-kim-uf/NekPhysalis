#!/usr/bin/env python3
"""Stage9G: actual-exterior-aware, trust-region Physalis interior transfer.
Fixed axisymmetric sphere, P8/P6, HN3, QE16, 1000 steps, default 8 MPI.
Two matched cases (GRAD reference and live exterior correction).
Only fictitious interior targets change. No exterior mask, Lamb equation,
force, pressure-space, core, final velocity overwrite or restart changes.
Requires Python 3 + NumPy + SciPy. Uses verified Stage9E P8_REFERENCE inputs.
"""
import argparse, hashlib, json, re, shutil, subprocess, tarfile, traceback
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi
from scipy.interpolate import BarycentricInterpolator
from numpy.polynomial.legendre import Legendre, leggauss

A=.005
NU=1e-4
CUT=.5
LAM=(.001,.01)
BASE_DT=2e-5
BASE_BETA=.01
PHASES=("PCORR_BEFORE","PCORR_AFTER","FINAL")
RANKS=8
N=1000
DT=BASE_DT
BETA=BASE_BETA
RULE=16
MILESTONES=(1,2,3,10,25,100,250,500,750,1000)
NAMES=("P8_GRAD_CONTROL","P8_EXTERIOR_TRUST")
E_AUDIT_SHA="d4234cbeca5fe3aa22c4e1a5cda677d5b2bb17eba1ed885ac5b0592ac0a1412f"
SOURCE_MANIFEST_SHA="9760106ec1ed56bcea251314f5a10394afe371f716a9ec5e7832f33330f34ab4"
SOURCE_HISTORY_SHA="79bf28597fb61d0209fad9d71221f76fc50f83f2bbd6b92712f1a3545836c00e"
SOURCE_USR_SHA="a89cd1cb5a60b5b3574682c06a3f776b637f941f2d1711038e3a273c79e0208c"
REG=.001
ETA=.01
ZETA=.02
CAP=.25
RAMP_STEPS=25
REF_HASHES={'sn_nodes_FINAL_r00000_t000001.dat': 'c465760ee2a698c1f70992ef68cbaafd5a5b383294c4600f46d111c790532041', 'sn_nodes_FINAL_r00001_t000001.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00002_t000001.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00003_t000001.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00004_t000001.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00005_t000001.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00006_t000001.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00007_t000001.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00000_t000010.dat': '32063694666259fe08f7ce60d46857478a467e42635047b09870ec7cbfe112d7', 'sn_nodes_FINAL_r00001_t000010.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00002_t000010.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00003_t000010.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00004_t000010.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00005_t000010.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00006_t000010.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00007_t000010.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00000_t000100.dat': '524d9a905b2b89da13151f9c49057e33ce247a64fc8934181b6cc8caf12c23f9', 'sn_nodes_FINAL_r00001_t000100.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00002_t000100.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00003_t000100.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00004_t000100.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00005_t000100.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00006_t000100.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da', 'sn_nodes_FINAL_r00007_t000100.dat': '4c6891db595860ee98ae9e2e0bad0aff1b4a3d990fd8b01300c0a161fe02a9da'}

def req(cond,msg):
    if not cond: raise ValueError(msg)

def sha(p):
    h=hashlib.sha256()
    with Path(p).open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

def dump(p,x):
    Path(p).write_text(json.dumps(x,indent=2,allow_nan=False)+"\n")

def verify(p,h):
    req(Path(p).is_file() and sha(p)==h,"missing or changed input: "+str(p))

def manifest(p):
    d={}
    for l in Path(p).read_text().splitlines():
        h,n=l.split(maxsplit=1)
        q=Path(n)
        req(re.fullmatch(r"[0-9a-f]{64}",h) and not q.is_absolute()
            and ".." not in q.parts and n not in d,"unsafe manifest path")
        d[n]=h
    return d

def make_manifest(p):
    f=p/"QH_INPUT_SHA256.txt"
    f.write_text("".join(f"{sha(q)}  {q.relative_to(p).as_posix()}\n"
       for q in sorted(p.rglob("*")) if q.is_file() and q!=f))

def once(s,old,new):
    req(s.count(old)==1,"source anchor not unique: "+repr(old[:100]))
    return s.replace(old,new,1)

def lamb(z,r,c,pressure=False):
    """Direct translation of verified s35ad_axisym8_vel/press.
       z,r dimensionless by a. Never evaluate singular solution at center."""
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    s=np.hypot(z,r)
    req(np.all(s>1e-12),"singular Lamb evaluation")
    mu=z/s; st=r/s
    ur=np.zeros_like(s); ut=ur.copy(); pr=ur.copy()
    for n,(P,F) in enumerate(np.asarray(c).reshape(3,2),1):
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

def native_wall(case,step,ranks):
    paths=sorted(case.glob(f"es_native_r*_t{step:06d}.dat"))
    req(len(paths)==ranks,f"native wall rank coverage at {step}")
    rows=[]
    for p in paths:
        lines=[l for l in p.read_text().splitlines() if l.strip() and not l.startswith("#")]
        if lines: rows.append(np.loadtxt(lines,ndmin=2))
    req(bool(rows),"empty native wall")
    d=np.vstack(rows)
    req(d.shape==(131,19) and np.isfinite(d).all(),"native wall shape")
    d=d[d[:,1].argsort()]
    req(np.array_equal(d[:,1],np.arange(1,132)) and np.all(d[:,0]==step),
        "native wall sample IDs")
    req(np.all(d[:,3]>=0) and abs(sum(d[:,3])-2)<1e-10,"native wall weights")
    return d

def extraction_matrix(n,r):
    a=1/r
    ap=(1-.5*n*(2*n-1)/(n+1)*a**(2*n+1))*r**n
    bp=-n*(2*n-1)*(2*n+1)/(n+1)*a**(n+1)
    au=.25*n*(2*(n+3)/(2*n+3)+(n-2-n*(2*n+1)/(2*n+3)*a*a)*a**(2*n+1))*r**(n+1)
    bu=n*(n+1+.5*((n-2)*(2*n+1)*r*r-n*(2*n-1))*a**(2*n+1))*r**(n-1)
    return np.array([[ap,bp],[au,bu]])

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
    for n in (1,2,3):
        L=Legendre.basis(n);norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(x);dY=-norm*np.sqrt(np.maximum(0,1-x*x))*L.deriv()(x)
        rhs=2*np.pi*np.array([A*A/NU**2*np.dot(w*Y,pp),A/NU*np.dot(w*dY,ut)])
        cc.extend(np.linalg.solve(extraction_matrix(n,1.14),rhs))
    return np.array(cc)

def coupled_rule(original,rule):
    if rule==8:return original
    req(rule==16,"unsupported quadrature")
    a=original.index("      subroutine s35ad_axisym8_update\n")
    b=original.index("      subroutine s35ad_axisym8_vel(",a)
    upd=original[a:b]
    upd=once(upd,"parameter(s35ng=48)","parameter(s35ng=96)")
    upd=once(upd,"ne_samples_qe8.dat","ne_samples_qe16.dat")
    original=original[:a]+upd+original[b:]
    a=original.index("      subroutine es_native_extract(")
    b=original.index("      subroutine qg_rule8(",a)
    native=re.sub(r"\b48\b","96",original[a:b])
    original=original[:a]+native+original[b:]
    a=original.index("      subroutine qg_rule8(")
    b=original.index("      subroutine sn_dump_nodes(",a)
    qr=original[a:b]
    k=qr.index("      qg_g(1)=")
    qr=qr[:k].replace("qg_g(48),qg_w(48)","qg_g(96),qg_w(96)").replace("'QG RULE QE8',48","'QG RULE QE16',96")
    for i,(x,w) in enumerate(split_rule(16),1):
        qr+=f"      qg_g({i})={fnum(x)}\n      qg_w({i})={fnum(w)}\n"
    qr+="      return\n      end\n\n"
    return original[:a]+qr+original[b:]

def read_patch(case,p,step,phase):
    paths=sorted(case.glob(f"sn_nodes_{phase}_r*_t{step:06d}.dat"))
    req(len(paths)==RANKS,"missing rank diagnostic files")
    rows=[]
    for path in paths:
        text=[l for l in path.read_text().splitlines() if l.strip() and not l.startswith("#")]
        if text:rows.append(np.loadtxt(text,ndmin=2))
    req(bool(rows),"no patch nodes")
    d=np.vstack(rows)
    n=p+1
    req(d.shape==(2*n*n,18) and np.isfinite(d).all(),"patch node shape")
    req(np.all(d[:,0]==step) and np.max(abs(d[:,12:18]-d[0,12:18]))<1e-9,"step/coeff consistency")
    z,y=nodes(p)
    V=np.zeros((2,n,n,2)); T=V.copy()
    I=np.zeros((2,n,n),bool); C=I.copy()
    seen=np.zeros((2,n,n),int)
    for row in d:
        side,i,j=map(int,row[1:4])
        req(side in (-1,1) and 1<=i<=n and 1<=j<=n,"patch index")
        k=int(side==1); i-=1;j-=1
        req(max(abs(row[4]/A-z[k*p+i]),abs(row[5]/A-y[j]))<1e-8,"native geometry mismatch")
        req(row[10] in (0,1) and row[11] in (0,1),"invalid mask")
        V[k,i,j]=row[6:8]; T[k,i,j]=row[8:10]
        I[k,i,j]=bool(row[10]); C[k,i,j]=bool(row[11]); seen[k,i,j]+=1
    req(np.all(seen==1),"duplicate/missing nodes")
    req(np.max(abs(V[0,-1]-V[1,0]))<1e-9 and np.max(abs(T[0,-1]-T[1,0]))<1e-9,"shared velocity/target")
    req(np.array_equal(I[0,-1],I[1,0]) and np.array_equal(C[0,-1],C[1,0]),"shared masks")
    # Retain local copies for actual one-sided derivatives; map unique model to local.
    ids=np.r_[np.arange(n*n),np.arange(p*n,(2*p+1)*n)]
    return V.reshape(-1,2),T.reshape(-1,2),I.ravel(),C.ravel(),d[0,12:18],ids

def local_matrix(p,q,derivative=False):
    z,y=nodes(p);n=p+1
    D=radial_trace_matrix(z,y,q) if derivative else trace_matrix(z,y,q)
    L=np.zeros((len(q),2*n*n))
    L[q<0,:n*n]=D[q<0,:n*n]
    L[q>=0,n*n:]=D[q>=0,p*n:]
    return L

def quadrature_compare(case,step):
    c={};rows={}
    for order in (8,16,32,64):
        d=np.loadtxt(case/f"sp_quad_QE{order}_t{step:06d}.dat",ndmin=2)
        req(d.shape==(6*order,7) and np.isfinite(d).all(),"milestone quadrature shape")
        req(np.all(d[:,0]==step) and np.max(abs(d[:,1]-step*DT))<1e-10,"milestone quadrature time")
        req(np.max(abs(d[:,2:4]-split_rule(order)))<1e-13,"milestone quadrature nodes/weights")
        x,w,z,r,p=d[:,2:7].T
        c[order]=raw_from_rule(x,w,z,r,p)
        rows[str(order)]={"points":6*order,"raw":c[order].tolist(),"drag":drag(c[order])}
    for order in (8,16,32,64):
        o=rows[str(order)];ref=rows["64"]
        o["coefficient_rel_QE64"]=float(np.linalg.norm(c[order]-c[64])/max(np.linalg.norm(c[64]),1e-30))
        o["drag_rel_QE64"]={k:abs(v-ref["drag"][k])/max(abs(ref["drag"][k]),1e-30)
                            for k,v in o["drag"].items()}
        o["within_proposed_tolerances"]=bool(o["coefficient_rel_QE64"]<=1e-4
                        and max(o["drag_rel_QE64"].values())<=1e-3)
    return {"scope":"same final native field; not the earlier runtime update state; raw projections only",
            "rules":rows,"QE32_vs_QE64_reference_check":rows["32"]["within_proposed_tolerances"],
            "fixed_QE8_adequacy_pass":bool(rows["32"]["within_proposed_tolerances"] and rows["8"]["within_proposed_tolerances"])}

def substitute_one(s,pattern,new):
    out,count=re.subn(pattern,new,s,flags=re.M)
    req(count==1,"source anchor count: "+pattern[:110])
    return out

def full_source(src,cfg,old_rule):
    # Only increase active quadrature if the verified source used QE8.
    if old_rule==8:src=coupled_rule(src,16)
    req(src.count("parameter(s35ng=96)")>=1 and "ne_samples_qe16.dat" in src,"QE16 production source")
    beta=cfg["beta"]
    if cfg["dt"]!=BASE_DT:
        src=once(src,"      beta_coeff       = 0.01000000",
                 "      beta_coeff       = "+fnum(beta))
    # Keep full surface histories, but write detailed rank files at selected times.
    src=once(src,"      logical es_cached,es_detail\n",
                 "      logical es_cached,es_detail,sf_want\n")
    src=once(src,"      es_detail=es_phase.eq.'FINAL'.and.\n"
        "     $ (istep.eq.1.or.istep.eq.100.or.\n"
        "     $ mod(istep,1000).eq.0.or.lastep.eq.1)",
        "      es_detail=es_phase.eq.'FINAL'.and.sf_want(istep)")
    src=once(src,"      if (es_phase.eq.'FINAL'.and.istep.eq.100)\n"
                 "     $ call sp_quadrature_audit",
                 "      if (es_detail) call sp_quadrature_audit")
    src=once(src,"      character*120 sn_name\n"
                 "      if (istep.ne.1.and.istep.ne.10.and.istep.ne.100.and.\n"
                 "     $    istep.ne.1000) return",
                 "      character*120 sn_name\n"
                 "      logical sf_want\n"
                 "      if (.not.sf_want(istep)) return")
    src=once(src,"      subroutine sp_quadrature_audit\n"
                 "      include 'SIZE'\n      include 'TOTAL'\n"
                 "      if (istep.ne.100) return",
                 "      subroutine sp_quadrature_audit\n"
                 "      include 'SIZE'\n      include 'TOTAL'\n"
                 "      logical sf_want\n"
                 "      if (.not.sf_want(istep)) return")
    for order in (8,16,32,64):
        a=src.index(f"      subroutine sp_qcheck{order}\n")
        b=src.index("\n      end\n",a)+len("\n      end\n")
        part=src[a:b]
        part=once(part,"      integer i,sp_fu\n",
                  "      integer i,sp_fu\n      character*80 sf_qname\n")
        part=once(part,f"         open(newunit=sp_fu,file='sp_quad_QE{order}.dat',\n"
                         "     $     status='replace')",
                  f'         write(sf_qname,\'("sp_quad_QE{order}_t",I6.6,".dat")\')\n'
                  "     $     istep\n"
                  "         open(newunit=sp_fu,file=sf_qname,\n"
                  "     $     status='replace')")
        src=src[:a]+part+src[b:]
    # All-rank guard called after original convergence history on every timestep.
    # The .5 CFL research gate is evaluated afterwards; only >1 or invalid
    # field/coefficient values abort. No automatic rejection of transient slip.
    src=once(src,"      if (istep.gt.0) call stage37_write_convergence_history\n",
             "      if (istep.gt.0) call stage37_write_convergence_history\n"
             "      if (istep.gt.0) call sf_safety_check\n")
    new="      logical function sf_want(sf_step)\n      integer sf_step\n"
    new+="      sf_want=.false.\n"
    for k in cfg["milestones"]:
        new+=f"      if (sf_step.eq.{k}) sf_want=.true.\n"
    new+="      return\n      end\n\n"
    new+="""      subroutine sf_safety_check
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer sf_bad,sf_global
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      sf_bad=0
      if (.not.ieee_is_finite(courno)) sf_bad=1
      if (courno.gt.1.0d0.or.courno.lt.0.0d0) sf_bad=1
      if (.not.all(ieee_is_finite(s35p8(1:3)))) sf_bad=1
      if (.not.all(ieee_is_finite(s35f8(1:3)))) sf_bad=1
      if (.not.all(ieee_is_finite(s35pr8(1:3)))) sf_bad=1
      if (.not.all(ieee_is_finite(s35fr8(1:3)))) sf_bad=1
      if (.not.all(ieee_is_finite(vx(:,:,:,1:nelv)))) sf_bad=1
      if (.not.all(ieee_is_finite(vy(:,:,:,1:nelv)))) sf_bad=1
      if (.not.all(ieee_is_finite(pr(:,:,:,1:nelv)))) sf_bad=1
      sf_global=iglsum(sf_bad,1)
      if (sf_global.ne.0) then
         if (nid.eq.0) write(6,*) 'SF FATAL safety step/CFL',
     $      istep,courno
         call exitt
      endif
      return
      end
"""
    req(all(len(l)<=72 for l in new.splitlines()),"new fixed form")
    return src+"\n"+new

def slurm_config(src,name,cfg,oldr):
    nr=cfg["ranks"];n=cfg["steps"]
    src=substitute_one(src,r"^#SBATCH --job-name=.*$",f"#SBATCH --job-name=SN9F_P{cfg['order']}")
    src=substitute_one(src,r"^#SBATCH --time=.*$",f"#SBATCH --time={cfg['walltime']}")
    src=once(src,"[[:space:]]*100[[:space:]]*$",f"[[:space:]]*{n}[[:space:]]*$")
    src=once(src,"steps=100, ranks="+str(oldr),f"steps={n}, ranks={nr}")
    src=once(src,f"'100 {oldr}' > QH_COMPLETE",f"'{n} {nr}' > QH_COMPLETE")
    if nr!=oldr:
        for old,new in [
           (f"#SBATCH --ntasks={oldr}",f"#SBATCH --ntasks={nr}"),
           (f"#SBATCH --ntasks-per-node={oldr}",f"#SBATCH --ntasks-per-node={nr}"),
           (f'== "{oldr}"',f'== "{nr}"'),
           (f"exactly {oldr} MPI",f"exactly {nr} MPI"),
           (f"[[:space:]]*{oldr}[[:space:]]*\\)",f"[[:space:]]*{nr}[[:space:]]*\\)"),
           (f"mpiexec -np {oldr}",f"mpiexec -np {nr}"),
           (f"[[:space:]]*{oldr}([[:space:]]|$)",f"[[:space:]]*{nr}([[:space:]]|$)")]:
            src=once(src,old,new)
        req(src.count(f"-n {oldr} ./nek5000")==2,"srun ranks")
        src=src.replace(f"-n {oldr} ./nek5000",f"-n {nr} ./nek5000")
    # Remove inherited ccmt directives when switching to default resources.
    if not cfg["ccmt"]:
        src=re.sub(r"^#SBATCH --(?:account|qos)=ccmt[ \t]*\n","",src,flags=re.M)
    req("--partition" not in src,"partition must be omitted")
    req(("--account=ccmt" in src)==cfg["ccmt"] and
        ("--qos=ccmt" in src)==cfg["ccmt"],"account/qos")
    # A zero exit code alone is insufficient. Verify actual final history step.
    src=once(src,f"printf '%s\\n' '{n} {nr}' > QH_COMPLETE",
        "last_step=$(awk '!/^#/ && NF {s=$1} END {print s}' "
        "stage37_convergence_history.dat)\n"
        f'[[ "$last_step" == "{n}" ]] || fail "incomplete full run"\n'
        f"printf '%s\\n' '{n} {nr}' > QH_COMPLETE")
    return src

def read_coeff(case):
    d=np.loadtxt(case/"ne_coeff_history.dat",ndmin=2)
    req(d.shape==(3*(N+1),8) and np.isfinite(d).all(),"coefficient history shape")
    req(np.array_equal(d[:,0],np.repeat(np.arange(N+1),3)) and
        np.array_equal(d[:,1],np.tile([1,2,3],N+1)),"coefficient history coverage")
    req(np.max(abs(d[:,2]-DT*d[:,0]))<1e-8 and np.max(abs(d[:,3]-BETA))<1e-13,"coefficient time/beta")
    raw=d[:,4:6].reshape(-1,6);com=d[:,6:8].reshape(-1,6)
    prev=np.vstack([np.zeros((1,6)),com[:-1]])
    err=float(np.max(np.linalg.norm(com-(1-BETA)*prev-BETA*raw,axis=1)/np.maximum(np.linalg.norm(com,axis=1),1)))
    req(err<1e-10,"coefficient recurrence")
    return raw,com,err

def extraction_replay(case,raw):
    d=np.loadtxt(case/"ne_samples_qe16.dat",ndmin=2)
    rule=np.loadtxt(case/"QH_RULE.dat",ndmin=2)
    required=sorted(set(range(11))|set(range(100,N+1,100))|{N})
    n=96
    req(d.shape==(n*len(required),11) and np.isfinite(d).all(),"native extraction checkpoint coverage")
    req(rule.shape==(n,2) and np.max(abs(rule-split_rule(16)))<1e-13,"active rule")
    blocks=d.reshape(-1,n,11)
    worst=0.
    for k,b in zip(required,blocks):
        b=b[b[:,1].argsort()]
        req(np.all(b[:,0]==k) and np.array_equal(b[:,1],np.arange(1,n+1))
            and np.max(abs(b[:,2]-DT*k))<1e-8 and np.max(abs(b[:,3:5]-rule))<1e-13,"extraction checkpoint identity")
        cc=raw_from_rule(*b[:,[3,4,8,9,10]].T)
        worst=max(worst,float(np.linalg.norm(cc-raw[k])/max(np.linalg.norm(raw[k]),1e-30)))
    return dict(checkpoints=len(required),max_relative_raw_replay=worst,pass_=worst<1e-10)

def surface_history(case):
    surf=np.empty((N+1,3,12));seen=np.zeros((N+1,3),bool)
    with (case/"es_surface_history.dat").open() as f:
        for line in f:
            v=line.split()
            req(len(v)==13 and v[0] in PHASES,"surface history columns")
            row=np.array([float(x) for x in v[1:]])
            k=int(row[0]);ph=PHASES.index(v[0])
            req(1<=k<=N and row[0]==k and not seen[k,ph] and np.isfinite(row).all()
                and abs(row[1]-DT*k)<1e-8,"surface history identity")
            surf[k,ph]=row;seen[k,ph]=True
    req(seen[1:].all(),"surface phase coverage")
    return surf

def wall_summary(case,step):
    d=native_wall(case,step,RANKS);w=d[:,3]
    pp=d[:,8]-d[:,9];pp-=np.average(pp,weights=w)
    return {"SEM_minus_Lamb_pressure_gf_rms":float(np.sqrt(np.average(pp*pp,weights=w))),
        "SEM_strong_div_rms":float(np.sqrt(np.average(d[:,12]**2,weights=w))),
        "SEM_wall_shear_rms":float(np.sqrt(np.average(d[:,10]**2,weights=w))),
        "Lamb_wall_max_abs":float(np.max(abs(d[:,6:8])))}

def sg_operators(q):
    z,y=nodes(8); n=len(z)*len(y); p=8
    M=trace_matrix(z,y,q); D=radial_trace_matrix(z,y,q)
    r=np.sqrt(np.maximum(0,1-q*q))
    Z=np.zeros_like(M); R=np.zeros_like(M)
    for start,mask in [(0,q<0),(p,q>=0)]:
        ix=np.arange(start,start+p+1)
        ids=(ix[:,None]*len(y)+np.arange(len(y))[None,:]).ravel()
        X=BarycentricInterpolator(z[ix],np.eye(len(ix)),axis=0)
        Y=BarycentricInterpolator(y,np.eye(len(y)),axis=0)
        Z[np.ix_(mask,ids)]=np.einsum("qi,qj->qij",X.derivative(q[mask]),Y(r[mask])).reshape(mask.sum(),-1)
        R[np.ix_(mask,ids)]=np.einsum("qi,qj->qij",X(q[mask]),Y.derivative(r[mask])).reshape(mask.sum(),-1)
    # All integration points strictly off the axis; axis radial DOFs excluded.
    div=np.zeros((len(q),2*n))
    div[:,0::2]=Z
    div[:,1::2]=R+M/r[:,None]
    V=np.zeros((2*len(q),2*n)); T=V.copy()
    V[0::2,0::2]=M; V[1::2,1::2]=M
    T[0::2,0::2]=D; T[1::2,1::2]=D
    return V,T,div

def sg_predict(v,t,I,C,c,ids):
    n=9
    pick=np.r_[np.arange(n*n),np.arange(n*n+n,2*n*n)]
    req(np.array_equal(ids[pick],np.arange(153)),"unique node index")
    # Reconstruct targets from recorded phase, not actual constrained values.
    vv=v[pick].copy(); vv[(I|C)[pick]]=t[pick][(I|C)[pick]]
    return vv,I[pick],C[pick]

def sg_metrics(v,c):
    q,w=grid(512); V,D,J=sg_operators(q)
    u=(V@v.ravel()).reshape(-1,2)
    d=(D@v.ravel()).reshape(-1,2)-lamb_radial(q,c)
    j=J@v.ravel()
    dense=np.cos(np.linspace(np.pi,0,4097))
    du=rotate(trace_matrix(*nodes(8),dense)@v,dense)
    return dict(trace=rms(rotate(u,q),w).tolist(),
        maxima=np.max(abs(du),axis=0).tolist(),
        grad=(rms(rotate(d,q),w)/A).tolist(),
        div=float(np.sqrt(np.dot(w,j*j)/sum(w))/A),
        mean_un=float(np.dot(w,rotate(u,q)[:,0])/sum(w)))

def sg_design(reg=REG,eta=ETA,zeta=ZETA):
    z,y,E,G=model(8,LAM); zz,rr=np.meshgrid(z,y,indexing="ij")
    rad=np.hypot(zz,rr).ravel()
    support=(rad>=CUT)&(rad<1-1e-12)
    allowed=np.repeat(support,2); allowed[1::2]&=rr.ravel()>1e-12
    ix=np.flatnonzero(allowed)
    q,w=grid(256); V,D,J=sg_operators(q); W=np.sqrt(w/2)
    normal=np.stack([q,np.sqrt(1-q*q)],axis=1).ravel()
    flux=(np.repeat(w/2,2)*normal)@V
    O=np.vstack([V*np.repeat(W,2)[:,None],eta*D*np.repeat(W,2)[:,None],
                 zeta*J*W[:,None],2*flux[None,:]])
    rhs=np.zeros((O.shape[0],6))
    rhs[2*len(q):4*len(q)]=eta*np.repeat(W,2)[:,None]*np.stack(
        [lamb_radial(q,c).ravel() for c in np.eye(6)],axis=1)
    U,S,Vt=np.linalg.svd(O[:,ix],full_matrices=False)
    # Preserve the singular spectrum; positive regularization makes inversion bounded.
    return ix,S,Vt.T,-U.T@O,U.T@rhs,reg

def sg_solve(v,c,step,design):
    ix,S,V,Q,H,reg=design
    b=Q@v.ravel()+H@c
    bound=CAP*min(1.,max(0.,step/RAMP_STEPS))
    numer=S*b
    def x(mu):return numer/(S*S+reg*reg+mu)
    mu=0.; y=x(mu)
    if bound==0: y=np.zeros_like(y)
    elif np.linalg.norm(y)>bound:
        lo=0.; hi=max(1.,np.linalg.norm(numer)/bound)
        for _ in range(60):
            mid=(lo+hi)/2
            if np.linalg.norm(x(mid))>bound:lo=mid
            else:hi=mid
        mu=hi;y=x(mu)
    delta=V@y
    out=v.copy().ravel();out[ix]+=delta
    return out.reshape(-1,2),delta,mu


def integer_data(name,values):
    vals=list(map(int,values))
    return "      data "+name+" /\n"+''.join(
        "     $ "+str(v)+(" /\n" if i==len(vals)-1 else ",\n")
        for i,v in enumerate(vals))

def sg_fortran(design,inside,cage):
    ix,S,V,Q,H,reg=design
    ng=len(ix); nn=153; nv=306
    req(ng==128 and V.shape==(ng,ng) and Q.shape==(ng,nv) and H.shape==(ng,6),"SVD map shape")
    req(np.isfinite(V).all() and np.isfinite(Q).all() and np.isfinite(H).all(),"nonfinite SVD")
    decl="""      subroutine sg_correct(sg_patch,sg_max,sg_bad)
c     Actual-exterior-aware target-only correction on two cut elements.
c     All ranks call this routine. The original base ghost map is ready.
c     Read free exterior vx/vy; read TARGETS at constrained nodes.
c     No solution field, pressure, exterior cage or mask is modified.
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      include 'SIZE'
      include 'TOTAL'
      integer sg_patch(lelv),sg_bad
      real sg_max
      integer mask_inside_u(lx1,ly1,lz1,lelv)
      integer mask_cage_u(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mask_inside_u,mask_cage_u
      real u_bc_cage(lx1,ly1,lz1,lelv)
      real v_bc_cage(lx1,ly1,lz1,lelv)
      real w_bc_cage(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ u_bc_cage,v_bc_cage,w_bc_cage
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      integer sg_e,sg_i,sg_j,sg_k,sg_l,sg_id,sg_zid,sg_b
      integer sg_fu,sg_it,sg_seq,sg_expected,sg_global
      integer sg_mask_i(153),sg_mask_c(153),sg_idx(128)
      real sg_val(153,3),sg_work(153,3)
      real sg_vin(306),sg_delta(306),sg_coef(6)
      real sg_s(128),sg_v(128,128),sg_q(128,306)
      real sg_h(128,6),sg_rhs(128),sg_num(128),sg_y(128)
      real sg_reg,sg_cap,sg_bound,sg_mu,sg_lo,sg_hi
      real sg_mid,sg_norm,sg_dmax,sg_old,sg_new,sg_local
      real sg_uz,sg_ur,sg_err,sg_outz,sg_outr
      logical sf_want
      character*80 sg_name
      parameter (sg_reg=0.001d0,sg_cap=0.25d0)
      save sg_seq
      data sg_seq /0/
"""
    arr=integer_data("sg_mask_i",inside)+integer_data("sg_mask_c",cage)+integer_data("sg_idx",ix+1)
    arr+=fdata("sg_s",S)
    for j in range(ng):
        arr+=fdata(f"(sg_v(sg_i,{j+1}),sg_i=1,128)",V[:,j])
    for j in range(nv):
        arr+=fdata(f"(sg_q(sg_i,{j+1}),sg_i=1,128)",Q[:,j])
    for j in range(6):
        arr+=fdata(f"(sg_h(sg_i,{j+1}),sg_i=1,128)",H[:,j])
    body="""
c     Collect the two-element patch in one common unique-node order.
c     Shared z=0 nodes have exactly two element-local copies.
      sg_seq=sg_seq+1
      sg_b=sg_bad
      call rzero(sg_val,459)
      do sg_e=1,nelv
         if (sg_patch(sg_e).eq.0) cycle
         do sg_j=1,9
         do sg_i=1,9
            sg_zid=sg_i+8*(sg_patch(sg_e)-1)
            sg_id=(sg_zid-1)*9+sg_j
            if (mask_inside_u(sg_i,sg_j,1,sg_e).ne.
     $          sg_mask_i(sg_id)) sg_b=sg_b+1
            if (mask_cage_u(sg_i,sg_j,1,sg_e).ne.
     $          sg_mask_c(sg_id)) sg_b=sg_b+1
            sg_uz=vx(sg_i,sg_j,1,sg_e)
            sg_ur=vy(sg_i,sg_j,1,sg_e)
            if (sg_mask_i(sg_id)+sg_mask_c(sg_id).gt.0) then
               sg_uz=u_bc_cage(sg_i,sg_j,1,sg_e)
               sg_ur=v_bc_cage(sg_i,sg_j,1,sg_e)
            endif
            if (.not.ieee_is_finite(sg_uz).or.
     $          .not.ieee_is_finite(sg_ur)) sg_b=sg_b+1
            sg_val(sg_id,1)=sg_val(sg_id,1)+sg_uz
            sg_val(sg_id,2)=sg_val(sg_id,2)+sg_ur
            sg_val(sg_id,3)=sg_val(sg_id,3)+1.0d0
         enddo
         enddo
      enddo
      sg_global=iglsum(sg_b,1)
      if (sg_global.ne.0) then
         if (nid.eq.0) write(6,*) 'SG FATAL mask/input',istep
         call exitt
      endif
      call gop(sg_val,sg_work,'+  ',459)
      do sg_id=1,153
         sg_expected=1
         if ((sg_id-1)/9+1.eq.9) sg_expected=2
         if (abs(sg_val(sg_id,3)-sg_expected).gt.1.0d-12)
     $       call exitt
         sg_vin(2*sg_id-1)=sg_val(sg_id,1)/sg_expected
         sg_vin(2*sg_id)=sg_val(sg_id,2)/sg_expected
      enddo
c     Verify shared copies against the gathered prediction.
      sg_err=0.0d0
      do sg_e=1,nelv
         if (sg_patch(sg_e).eq.0) cycle
         do sg_j=1,9
         do sg_i=1,9
            sg_zid=sg_i+8*(sg_patch(sg_e)-1)
            sg_id=(sg_zid-1)*9+sg_j
            sg_uz=vx(sg_i,sg_j,1,sg_e)
            sg_ur=vy(sg_i,sg_j,1,sg_e)
            if (sg_mask_i(sg_id)+sg_mask_c(sg_id).gt.0) then
               sg_uz=u_bc_cage(sg_i,sg_j,1,sg_e)
               sg_ur=v_bc_cage(sg_i,sg_j,1,sg_e)
            endif
            sg_err=max(sg_err,abs(sg_uz-sg_vin(2*sg_id-1)),
     $                        abs(sg_ur-sg_vin(2*sg_id)))
         enddo
         enddo
      enddo
      sg_err=glmax(sg_err,1)
      if (sg_err.gt.1.0d-8) then
         if (nid.eq.0) write(6,*) 'SG FATAL shared field',
     $        istep,sg_err
         call exitt
      endif
      do sg_k=1,3
         sg_coef(2*sg_k-1)=s35p8(sg_k)
         sg_coef(2*sg_k)=s35f8(sg_k)
      enddo
      if (.not.all(ieee_is_finite(sg_coef))) call exitt
c     Solve SVD trust region:
c     y_j = sigma_j b_j/(sigma_j^2+lambda^2+mu).
c     Use a nonnegative mu so ||delta||_2 <= bound.
      sg_rhs=matmul(sg_q,sg_vin)+matmul(sg_h,sg_coef)
      sg_num=sg_s*sg_rhs
      sg_bound=sg_cap*min(1.0d0,max(0.0d0,
     $                             real(istep)/25.0d0))
      sg_mu=0.0d0
      sg_y=sg_num/(sg_s**2+sg_reg**2)
      if (sg_bound.le.0.0d0) then
         sg_y=0.0d0
      elseif (sqrt(sum(sg_y**2)).gt.sg_bound) then
         sg_lo=0.0d0
         sg_hi=max(1.0d0,sqrt(sum(sg_num**2))/sg_bound)
         do sg_it=1,60
            sg_mid=0.5d0*(sg_lo+sg_hi)
            sg_y=sg_num/(sg_s**2+sg_reg**2+sg_mid)
            if (sqrt(sum(sg_y**2)).gt.sg_bound) then
               sg_lo=sg_mid
            else
               sg_hi=sg_mid
            endif
         enddo
         sg_mu=sg_hi
         sg_y=sg_num/(sg_s**2+sg_reg**2+sg_mu)
      endif
      sg_norm=sqrt(sum(sg_y**2))
      sg_old=sum(sg_rhs**2)
      sg_new=sum((sg_s*sg_y-sg_rhs)**2)+
     $       sg_reg**2*sum(sg_y**2)
      if (.not.all(ieee_is_finite(sg_y)).or.
     $    sg_norm.gt.sg_bound+1.0d-10.or.
     $    sg_new.gt.sg_old+1.0d-12*max(1.0d0,sg_old)) then
         if (nid.eq.0) write(6,*) 'SG FATAL trust solve',istep
         call exitt
      endif
      sg_delta=0.0d0
      sg_y=matmul(sg_v,sg_y)
      do sg_k=1,128
         sg_delta(sg_idx(sg_k))=sg_y(sg_k)
      enddo
      sg_dmax=maxval(abs(sg_delta))
c     Update only already-constrained fictitious interior targets.
c     The original exterior analytical cage and free velocities stay.
      do sg_e=1,nelv
         if (sg_patch(sg_e).eq.0) cycle
         do sg_j=1,9
         do sg_i=1,9
            sg_zid=sg_i+8*(sg_patch(sg_e)-1)
            sg_id=(sg_zid-1)*9+sg_j
            if (sg_mask_i(sg_id).ne.1) cycle
            if (sg_delta(2*sg_id-1).eq.0.0d0.and.
     $          sg_delta(2*sg_id).eq.0.0d0) cycle
            sg_outz=sg_vin(2*sg_id-1)+sg_delta(2*sg_id-1)
            sg_outr=sg_vin(2*sg_id)+sg_delta(2*sg_id)
            if (.not.ieee_is_finite(sg_outz).or.
     $          .not.ieee_is_finite(sg_outr).or.
     $          max(abs(sg_outz),abs(sg_outr)).gt.10.0d0)
     $          sg_bad=sg_bad+1
            u_bc_cage(sg_i,sg_j,1,sg_e)=sg_outz
            v_bc_cage(sg_i,sg_j,1,sg_e)=sg_outr
            sg_max=max(sg_max,abs(sg_outz),abs(sg_outr))
         enddo
         enddo
      enddo
      if (nid.eq.0) then
         if (sg_seq.eq.1) write(6,*) 'SG TRUST correction active'
         open(newunit=sg_fu,file='sg_history.dat',
     $        status='unknown',position='append')
         write(sg_fu,'(2I9,1x,1p8e24.15)')
     $      istep,sg_seq,time,sg_bound,sg_norm,sg_dmax,
     $      sg_mu,sg_old,sg_new,sg_err
         close(sg_fu)
c        Retain every call at milestone steps (not only the last call).
         if (istep.eq.0.or.sf_want(istep)) then
            write(sg_name,'("sg_replay_t",I6.6,".dat")') istep
            open(newunit=sg_fu,file=sg_name,
     $           status='unknown',position='append')
            do sg_id=1,153
               write(sg_fu,'(5I9,1x,1p10e24.15)')
     $            istep,sg_seq,sg_id,sg_mask_i(sg_id),
     $            sg_mask_c(sg_id),sg_vin(2*sg_id-1),
     $            sg_vin(2*sg_id),sg_delta(2*sg_id-1),
     $            sg_delta(2*sg_id),(sg_coef(sg_k),sg_k=1,6)
            enddo
            close(sg_fu)
         endif
      endif
      return
      end
"""
    result=decl+arr+body
    req(all(len(line)<=72 for line in result.splitlines()),"SG fixed form overflow")
    return result

def sg_patch_source(src,cfg,design,inside,cage,active):
    src=full_source(src,cfg,8)
    if not active:return src
    a=src.index("      subroutine sn_apply_ghost\n")
    b=src.index("\n      end\n",a)+len("\n      end\n")
    routine=src[a:b]
    routine=once(routine,"      sn_bad=iglsum(sn_bad,1)\n"
        "      sn_max=glmax(sn_max,1)\n",
        "      call sg_correct(sn_patch,sn_max,sn_bad)\n"
        "      sn_bad=iglsum(sn_bad,1)\n"
        "      sn_max=glmax(sn_max,1)\n")
    return src[:a]+routine+src[b:]+"\n"+sg_fortran(design,inside,cage)


def config(name,walltime="04:00:00"):
    req(name in NAMES,"unknown case")
    req(re.fullmatch(r"(?:[1-9]\d*-)?\d{1,2}:[0-5]\d:[0-5]\d",walltime),"walltime")
    return dict(order=8,dt=DT,steps=N,ranks=RANKS,ccmt=False,quadrature=16,
                beta=BETA,write_interval=N,milestones=list(MILESTONES),
                walltime=walltime,final_time=N*DT,correction=name==NAMES[1])

def load_design(root):
    with np.load(root/"sg_design.npz",allow_pickle=False) as z:
        ix,S,V,Q,H=[z[k].copy() for k in ("ix","S","V","Q","H")]
        inside=z["inside"].astype(bool);cage=z["cage"].astype(bool)
        reg=float(z["reg"])
    req(ix.shape==(128,) and S.shape==(128,) and V.shape==(128,128)
        and Q.shape==(128,306) and H.shape==(128,6) and reg==REG,
        "SG matrix dimensions")
    req(all(np.isfinite(a).all() for a in (S,V,Q,H)) and
        np.max(abs(V.T@V-np.eye(128)))<1e-10,"SG SVD")
    req(np.unique(ix).size==128 and np.all((ix>=0)&(ix<306))
        and inside.shape==(153,) and cage.shape==(153,)
        and np.all(inside[ix//2]) and not np.any(inside&cage),"SG support")
    return (ix,S,V,Q,H,reg),inside,cage

def verify_source(previous):
    previous=Path(previous)
    verify(previous/"sp_audit.json",E_AUDIT_SHA)
    a=json.loads((previous/"sp_audit.json").read_text())
    r=a["cases"]["P8_REFERENCE"]
    req(r["completed"] and r["implementation_checks_pass"],"Stage9E P8 verification")
    c=previous/"P8_REFERENCE"
    req((c/"QH_COMPLETE").read_text().strip()=="100 8","previous P8 not complete")
    verify(c/"QH_INPUT_SHA256.txt",SOURCE_MANIFEST_SHA)
    verify(c/"ne_coeff_history.dat",SOURCE_HISTORY_SHA)
    verify(c/"set.usr",SOURCE_USR_SHA)
    files=manifest(c/"QH_INPUT_SHA256.txt")
    for rel,h in files.items():verify(c/rel,h)
    for rel,h in REF_HASHES.items():verify(c/rel,h)
    return c,files

def offline(previous,design):
    c=Path(previous)/"P8_REFERENCE"
    report={};ii0=cc0=None
    for step in (1,10,100):
        v,t,I,C,co,ids=read_patch(c,8,step,"FINAL")
        base,ii,cc=sg_predict(v,t,I,C,co,ids)
        if ii0 is None:ii0,cc0=ii,cc
        req(np.array_equal(ii,ii0) and np.array_equal(cc,cc0),"changing archived mask")
        corrected,d,mu=sg_solve(base,co,step,design)
        report[str(step)]=dict(time=DT*step,base=sg_metrics(base,co),
             corrected=sg_metrics(corrected,co),delta_l2=float(np.linalg.norm(d)),
             delta_max=float(np.max(abs(d))),trust_multiplier=float(mu),
             coefficients=co.tolist())
    a=report["100"];b=a["base"];n=a["corrected"]
    req(np.all(np.array(n["trace"])<np.array(b["trace"]))
        and np.all(np.array(n["grad"])<np.array(b["grad"]))
        and n["div"]<b["div"] and abs(n["mean_un"])<abs(b["mean_un"]),
        "archived P8 predicted field does not improve")
    return report,ii0,cc0

def check(root):
    root=Path(root)
    verify(root/"QH_PAIR.json",(root/"QH_PAIR_READY").read_text().strip())
    meta=json.loads((root/"QH_PAIR.json").read_text())
    req(set(meta["cases"])==set(NAMES),"case set")
    verify(root/"sg_design.npz",meta["design_sha256"])
    verify(root/"sg_offline.json",meta["offline_sha256"])
    load_design(root)
    for name in NAMES:
        cfg=meta["cases"][name];c=root/name
        req(cfg==config(name,cfg["walltime"]),"case configuration")
        for rel,h in manifest(c/"QH_INPUT_SHA256.txt").items():verify(c/rel,h)
        req(json.loads((c/"sg_config.json").read_text())==cfg,"case metadata")
        sh=(c/"set.slurm").read_text()
        req("#SBATCH --ntasks=8\n" in sh and "#SBATCH --ntasks-per-node=8\n" in sh
            and not re.search(r"^#SBATCH\s+--(?:account|qos|partition)\b",sh,re.M),
            "default 8-rank resources required")
        print(name,"CHECKSUM PASS",flush=True)
    return meta["cases"]

def prepare(args):
    previous=args.previous.resolve();out=args.out.resolve()
    req(not out.exists(),"new output directory required; do not overwrite")
    req(previous!=out and previous not in out.parents and out not in previous.parents,
        "overlap with prior results")
    source,files=verify_source(previous)
    design=sg_design()
    report,inside,cage=offline(previous,design)
    req(np.all(inside[design[0]//2]) and not np.any(inside&cage),
        "correction must be restricted to existing interior mask")
    cfgs={name:config(name,args.walltime) for name in NAMES}
    out.mkdir(parents=True)
    ix,S,V,Q,H,reg=design
    np.savez_compressed(out/"sg_design.npz",ix=ix,S=S,V=V,Q=Q,H=H,reg=reg,
                        inside=inside,cage=cage)
    dump(out/"sg_offline.json",dict(scope="archived field; targets and free nodes fixed; not CFD",
         prior=str(previous),steps=report,reg=REG,eta=ETA,zeta=ZETA,cap=CAP,ramp_steps=RAMP_STEPS,
         singular_min=float(S[-1]),singular_max=float(S[0]),unknowns=int(len(ix))))
    dump(out/"QH_PAIR.json",dict(cases=cfgs,
         scope="controlled P8 1000-step trial; no physical validation or exact no-slip claim",
         previous_audit_sha256=E_AUDIT_SHA,
         previous_manifest_sha256=SOURCE_MANIFEST_SHA,
         design_sha256=sha(out/"sg_design.npz"),offline_sha256=sha(out/"sg_offline.json")))
    for name,cfg in cfgs.items():
        c=out/name;c.mkdir()
        for rel,h in files.items():
            if rel in ("set.usr","set.par","set.slurm","QH_READY","QH_RULE.dat"):continue
            dst=c/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(source/rel,dst);verify(dst,h)
        par=(source/"set.par").read_text()
        req("startFrom" not in par and "stopAt = numSteps" in par
            and "variableDt = no" in par and "timeStepper = BDF2" in par,"cold start")
        par=substitute_one(par,r"^numSteps\s*=\s*100\s*$",f"numSteps = {N}")
        par=substitute_one(par,r"^writeInterval\s*=\s*100\s*$",f"writeInterval = {N}")
        (c/"set.par").write_text(par)
        size=(c/"SIZE").read_text()
        req("parameter (lx1=9)" in size and "parameter (lx2=lx1-2)" in size
            and re.search(r"parameter \(lpmin=8\)",size),"verified P8 SIZE")
        src=sg_patch_source((source/"set.usr").read_text(),cfg,design,inside,cage,cfg["correction"])
        (c/"set.usr").write_text(src)
        sh=slurm_config((source/"set.slurm").read_text(),name,cfg,8)
        sh=substitute_one(sh,r"^#SBATCH --job-name=.*$",
                 "#SBATCH --job-name="+("SN9G_TRUST" if cfg["correction"] else "SN9G_CONTROL"))
        sh=sh.replace("QI original Physalis cold-start","SG Physalis cold-start")
        (c/"set.slurm").write_text(sh)
        (c/"QH_READY").write_text("P8 1000 steps 8 default MPI QE16\n")
        np.savetxt(c/"QH_RULE.dat",split_rule(16),fmt="%.17e")
        dump(c/"sg_config.json",cfg)
        subprocess.run(["bash","-n",str(c/"set.slurm")],check=True)
        make_manifest(c)
        for rel,h in manifest(c/"QH_INPUT_SHA256.txt").items():verify(c/rel,h)
    (out/"QH_PAIR_READY").write_text(sha(out/"QH_PAIR.json")+"\n")
    check(out)
    print("STAGE9G READY",out)

def read_sg_history(c):
    h=np.loadtxt(c/"sg_history.dat",ndmin=2)
    req(h.shape[1]==10 and np.isfinite(h).all(),"SG history shape")
    req(np.array_equal(h[:,1],np.arange(1,len(h)+1)) and
        set(range(N+1)).issubset(set(h[:,0].astype(int))),"SG history coverage")
    req(np.max(abs(h[:,2]-DT*h[:,0]))<1e-8,"SG history time")
    bound=CAP*np.minimum(1,np.maximum(0,h[:,0]/RAMP_STEPS))
    req(np.max(abs(h[:,3]-bound))<1e-12 and np.all(h[:,4]<=bound+1e-10)
        and np.all(h[:,5]<=h[:,4]+1e-10) and np.all(h[:,6]>=0)
        and np.all(h[:,8]<=h[:,7]+1e-12*np.maximum(1,h[:,7]))
        and np.max(h[:,9])<=1e-8,"SG trust region or shared node guard")
    return h

def replay_step(c,step,h,design,inside,cage):
    rows=np.loadtxt(c/f"sg_replay_t{step:06d}.dat",ndmin=2)
    calls=h[h[:,0]==step]
    req(rows.shape==(153*len(calls),15) and np.isfinite(rows).all(),
        "SG replay coverage")
    records=[];worst=0.
    for call,b in zip(calls,rows.reshape(-1,153,15)):
        req(np.all(b[:,0]==step) and np.all(b[:,1]==call[1])
            and np.array_equal(b[:,2],np.arange(1,154))
            and np.array_equal(b[:,3],inside) and np.array_equal(b[:,4],cage)
            and np.max(abs(b[:,9:15]-b[0,9:15]))<1e-10,"SG replay identity")
        inp=b[:,5:7];delta=b[:,7:9];co=b[0,9:15]
        corrected,dp,mu=sg_solve(inp,co,step,design)
        err=float(np.max(abs((corrected-inp)-delta)));worst=max(worst,err)
        req(err<2e-9 and abs(np.linalg.norm(delta)-call[4])<2e-9,
            "SG Python/Fortran correction mismatch")
        records.append(dict(seq=int(call[1]),c=co,target=inp+delta,
             predicted_base=sg_metrics(inp,co),predicted_corrected=sg_metrics(inp+delta,co),
             correction_l2=float(call[4]),correction_max=float(call[5]),mu=float(mu)))
    return records,worst

def public_record(rec):
    return {k:v for k,v in rec.items() if k not in ("c","target")}

def analyze_case(c,cfg,design,inside,cage):
    req((c/"QH_COMPLETE").read_text().strip()==f"{N} {RANKS}","incomplete run")
    log=(c/"qh_runtime.log").read_text()
    req(re.search(r"Number of MPI ranks\s*:\s*8\b",log)
        and "run successful: dying" in log.lower()
        and re.search(r"Mesh check complete for\s+6400 elements",log,re.I)
        and "QG RULE QE16" in log and "SN native geometry verified" in log
        and "SF FATAL" not in log and "SG FATAL" not in log,"runtime gate")
    active=cfg["correction"]
    req(("SG TRUST correction active" in log)==active,"active correction banner")
    raw,com,err=read_coeff(c);ex=extraction_replay(c,raw)
    conv=np.loadtxt(c/"stage37_convergence_history.dat",ndmin=2)
    req(conv.shape==(N,13) and np.isfinite(conv).all()
        and np.array_equal(conv[:,0],np.arange(1,N+1))
        and np.max(abs(conv[:,1]-DT*conv[:,0]))<1e-8,"convergence history")
    surf=surface_history(c)
    ghost=np.loadtxt(c/"sn_ghost_history.dat",ndmin=2)
    req(ghost.shape[1]==3 and np.isfinite(ghost).all()
        and set(range(N+1)).issubset(set(ghost[:,0].astype(int))),"ghost coverage")
    q0,w0=leggauss(128);M0=local_matrix(8,q0)
    q,w=grid(512);M=local_matrix(8,q)
    z,y,E,G=model(8,LAM)
    pick=np.r_[np.arange(81),np.arange(90,162)]
    h=read_sg_history(c) if active else None
    results={};replay_max=0.;target_max=0.;base_map_max=0.
    if active:
        _,e0=replay_step(c,0,h,design,inside,cage)
        replay_max=max(replay_max,e0)
    for step in MILESTONES:
        per={};phase_trace={}
        if active:
            records,e=replay_step(c,step,h,design,inside,cage)
            replay_max=max(replay_max,e)
            per["target_update_calls"]=[public_record(rec) for rec in records]
        for ph in PHASES:
            v,t,I,C,co,ids=read_patch(c,8,step,ph)
            req(np.array_equal(I[pick],inside) and np.array_equal(C[pick],cage),
                "actual node mask")
            actual=v[pick];target=t[pick]
            m=sg_metrics(actual,co)
            trace=rotate(M@v,q);phase_trace[ph]=trace
            old=rms(rotate(M0@v,q0),w0)
            req(np.max(abs(old-surf[step,PHASES.index(ph),2:4]))<2e-9,
                "128-point trace replay")
            m["actual_constrained_velocity_minus_current_target_max"]=float(
                np.max(abs(actual[inside|cage]-target[inside|cage])))
            # Current FINAL target can be for the next solve; it is not
            # assumed equal to the actual velocity in the completed solve.
            if active:
                matches=[(float(np.max(abs(target[inside|cage]-r["target"][inside|cage]))),r["seq"])
                         for r in records if np.max(abs(co-r["c"]))<1e-8]
                if matches:
                    ge,seq=min(matches)
                    m["matched_target_update_seq"]=seq
                    m["target_replay_max_error"]=ge
                    target_max=max(target_max,ge)
                else:
                    m["target_replay_max_error"]=None
                    m["matched_target_update_seq"]=None
            else:
                base=(E+G)@co
                ge=float(np.max(abs(target[inside]-base[inside])))
                m["base_ghost_map_max_error"]=ge;base_map_max=max(base_map_max,ge)
            per[ph]=m
        per["pointwise_PCORR_delta_rms"]=rms(phase_trace["PCORR_AFTER"]-phase_trace["PCORR_BEFORE"],w).tolist()
        per["pointwise_POST_delta_rms"]=rms(phase_trace["FINAL"]-phase_trace["PCORR_AFTER"],w).tolist()
        per["wall"]=wall_summary(c,step)
        per["quadrature"]=quadrature_compare(c,step)
        per["Cd"]=drag(com[step]);per["time"]=DT*step
        # The applied coefficient is logged via the pre-solve target replay.
        # For original single-pass coupling raw[k] is compared with the
        # coefficient present at PCORR_BEFORE, not its relaxed successor.
        _,_,_,_,applied,_=read_patch(c,8,step,"PCORR_BEFORE")
        per["raw_minus_pre_solve_coefficient_relative"]=float(
             np.linalg.norm(raw[step]-applied)/max(np.linalg.norm(raw[step]),1e-30))
        results[str(step)]=per
    final=results[str(N)]["FINAL"]
    no_slip=bool(max(final["trace"])<=1e-4 and max(final["maxima"])<=1e-3)
    target_final=results[str(N)]
    target_match=not active or all(target_final[ph]["target_replay_max_error"] is not None
                        and target_final[ph]["target_replay_max_error"]<2e-8 for ph in PHASES)
    impl=bool(ex["pass_"] and (replay_max<2e-9 and target_match if active else base_map_max<1e-9)
               and max(r["wall"]["Lamb_wall_max_abs"] for r in results.values())<1e-10)
    return dict(completed=True,config=cfg,implementation_checks_pass=impl,
        CFL_max=float(np.max(conv[:,10])),CFL_gate=bool(np.max(conv[:,10])<=.5),
        coefficient_recurrence_error=err,
        extraction_replay={"checkpoints":ex["checkpoints"],"max_relative_raw_replay":ex["max_relative_raw_replay"],"pass":ex["pass_"]},
        trust_replay_max_error=replay_max if active else None,
        target_replay_max_matched_error=target_max if active else None,
        final_phase_target_match=target_match,base_ghost_map_max_error=base_map_max if not active else None,
        max_abs_ghost_target=float(np.max(ghost[:,2])),
        trust_correction_max_l2=float(np.max(h[:,4])) if active else None,
        trust_correction_max_component=float(np.max(h[:,5])) if active else None,
        active_quadrature_pass=bool(target_final["quadrature"]["QE32_vs_QE64_reference_check"]
           and target_final["quadrature"]["rules"]["16"]["within_proposed_tolerances"]),
        Cd_final=drag(com[-1]),milestones=results,no_slip_gate=no_slip,
        tail_100step_surface_mean_128=np.mean(surf[N-99:N+1,2,2:4],axis=0).tolist(),
        tail_100step_surface_max_128=np.max(surf[N-99:N+1,2,2:4],axis=0).tolist())

def analyze(root):
    root=Path(root);cases=check(root);design,inside,cage=load_design(root)
    report={}
    for name in NAMES:
        try:
            report[name]=analyze_case(root/name,cases[name],design,inside,cage)
            print(name,"completed; implementation",report[name]["implementation_checks_pass"],
                  "no-slip",report[name]["no_slip_gate"],flush=True)
        except Exception as exc:
            report[name]={"completed":False,"analysis_error":str(exc)}
            p=root/name/"stage37_convergence_history.dat"
            if p.exists():
                try:
                    d=np.loadtxt(p,ndmin=2);report[name]["last_recorded_step"]=int(d[-1,0])
                except Exception:pass
            print(name,"ANALYSIS INCOMPLETE",str(exc),flush=True)
            traceback.print_exc()
    comparison=None
    if all(report[n].get("completed") for n in NAMES):
        a,b=[report[n] for n in NAMES]
        aa=a["milestones"][str(N)];bb=b["milestones"][str(N)]
        rat=np.array(bb["FINAL"]["trace"])/np.maximum(aa["FINAL"]["trace"],1e-30)
        pr=bb["wall"]["SEM_minus_Lamb_pressure_gf_rms"]/max(aa["wall"]["SEM_minus_Lamb_pressure_gf_rms"],1e-30)
        dv=bb["wall"]["SEM_strong_div_rms"]/max(aa["wall"]["SEM_strong_div_rms"],1e-30)
        grad=np.array(bb["FINAL"]["grad"])/np.maximum(aa["FINAL"]["grad"],1e-30)
        maxima=np.array(bb["FINAL"]["maxima"])/np.maximum(aa["FINAL"]["maxima"],1e-30)
        tail=np.array(b["tail_100step_surface_mean_128"])/np.maximum(a["tail_100step_surface_mean_128"],1e-30)
        comparison=dict(trace_candidate_over_control=rat.tolist(),maxima_candidate_over_control=maxima.tolist(),
             tail_mean_candidate_over_control=tail.tolist(),pressure_mismatch_ratio=float(pr),
             strong_divergence_ratio=float(dv),radial_gradient_ratio=grad.tolist(),
             both_velocity_components_improved=bool(np.all(rat<1)),
             proposed_regression_guard=bool(pr<=1.1 and dv<=1.1 and np.all(grad<=1.1)),
             eligible_for_longer_validation=bool(a["implementation_checks_pass"] and b["implementation_checks_pass"]
               and a["CFL_gate"] and b["CFL_gate"] and b["active_quadrature_pass"]
               and np.all(rat<1) and np.all(tail<1) and np.all(maxima<=1.1) and pr<=1.1 and dv<=1.1 and np.all(grad<=1.1)),
             exact_no_slip_claim=False)
    dump(root/"sg_audit.json",dict(scope="1000-step actual CFD; no claim of long-time or exact no-slip",
         cases=report,comparison=comparison,ready_for_production=False))
    return 0 if all(r.get("completed") and r.get("implementation_checks_pass") for r in report.values()) else 2

def collect(root,archive,fields=False):
    root=Path(root);archive=Path(archive)
    req(not archive.exists(),"archive exists")
    cases=check(root)
    with tarfile.open(archive,"w:gz",compresslevel=3) as t:
        t.add(Path(__file__).resolve(),arcname=Path(__file__).name)
        for q in root.iterdir():
            if q.is_file():t.add(q,arcname=str(Path(root.name)/q.name))
        for name in cases:
            c=root/name
            for q in c.iterdir():
                if not q.is_file():continue
                wanted=q.name.startswith(("sg_","sf_","sp_","sn_","es_","ne_","stage37_","stage38_","stage39_","stage35AD_","qh_","slurm_","QH_"))
                wanted|=q.name in ("SIZE","STAGE12","set.usr","set.par","set.slurm")
                wanted|=fields and bool(re.fullmatch(r"set0\.f\d+",q.name))
                if wanted:t.add(q,arcname=str(Path(root.name)/name/q.name))
    print(archive,archive.stat().st_size)

def selftest():
    q,w=grid(128);V,D,J=sg_operators(q)
    z,y=nodes(8);Z,R=np.meshgrid(z,y,indexing="ij")
    # Axisymmetric divergence of (2z,-r) is identically zero.
    u=np.stack([2*Z,-R],axis=-1).reshape(-1,2)
    req(np.max(abs(J@u.ravel()))<1e-9,"axisymmetric divergence reproduction")
    # Exact circle factor and derivative, using independent SEM trace operators.
    v=np.stack([Z*Z+R*R-1,R*(Z*Z+R*R-1)],axis=-1).reshape(-1,2)
    req(np.max(abs(V@v.ravel()))<1e-10,"zero circle trace reproduction")
    req(np.max(abs(D@v.ravel()-np.stack([np.full_like(q,2),2*np.sqrt(1-q*q)],axis=1).ravel()))<1e-9,
        "radial derivative reproduction")
    des=sg_design();ix,S,Vt,Q,H,reg=des
    req(np.max(abs(Vt.T@Vt-np.eye(len(ix))))<1e-10,"SVD orthogonality")
    rng=np.random.default_rng(1309)
    v=rng.normal(0,.03,(153,2));v[::9,1]=0;co=np.zeros(6)
    for step in (0,1,10,100):
        out,d,mu=sg_solve(v,co,step,des)
        req(np.linalg.norm(d)<=CAP*min(1,step/RAMP_STEPS)+1e-10,"trust cap")
        req(np.max(abs((out-v).ravel()[np.setdiff1d(np.arange(306),ix)]))==0,"non-support change")
        b=Q@v.ravel()+H@co;yy=Vt.T@d
        req(np.sum((S*yy-b)**2)+reg**2*np.sum(yy**2)<=np.sum(b*b)+1e-12,
            "objective decrease")
        if step>0:
            req(np.max(abs((S*S+reg*reg+mu)*yy-S*b))<1e-10,"KKT stationarity")
    out,d,mu=sg_solve(np.zeros_like(v),co,100,des)
    req(np.max(abs(d))==0,"zero input zero correction")
    print("SELFTEST PASS: geometry, divergence, SVD, trust-region KKT, support")
    print("P8; both cases default 8 MPI; 1000 steps; QE16")
    print("Offline only; not MPI CFD")

def main():
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest="action",required=True)
    sub.add_parser("selftest")
    p=sub.add_parser("prepare")
    p.add_argument("--previous",type=Path,required=True,help="ORIGINAL_PHYSALIS_9E_STARTUP_100")
    p.add_argument("--out",type=Path,required=True)
    p.add_argument("--walltime",default="04:00:00")
    for k in ("check","analyze","collect"):
        p=sub.add_parser(k);p.add_argument("--out",type=Path,required=True)
        if k=="collect":
            p.add_argument("--archive",type=Path,required=True);p.add_argument("--fields",action="store_true")
    a=ap.parse_args()
    if a.action=="selftest":selftest()
    elif a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":return analyze(a.out)
    elif a.action=="collect":collect(a.out,a.archive,a.fields)
    return 0
if __name__=="__main__":raise SystemExit(main())
