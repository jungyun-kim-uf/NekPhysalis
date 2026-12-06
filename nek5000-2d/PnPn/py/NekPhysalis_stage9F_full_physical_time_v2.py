#!/usr/bin/env python3
"""Stage9F: uninterrupted T=0.8 s NekPhysalis comparison (P6/P8/P12).
Standalone Python 3 / NumPy / SciPy. Reuses SHA-verified Stage9D/E inputs.
No restart, forcing, enrichment, mesh, cage, HN3 or Lamb-equation changes.
Production QE16; matched physical coefficient relaxation time; distinct dt.
Research verification, not a proof of physical convergence.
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
T_END=.8
BASE_DT=2e-5
BASE_BETA=.01
PHASES=("PCORR_BEFORE","PCORR_AFTER","FINAL")
RULE=16
RANKS=8
N=40000
DT=BASE_DT
BETA=BASE_BETA
FINAL_C=np.array([[-346.82402295083017,523.9705383522437],[521.8392785764798,-135.2109140057381],[-204.34097835149345,22.035490694751836]])
D_AUDIT_SHA="11bc14bd2964ab0205c26d893c75593f6a6539c3d550c24a015ae305e234cf70"
E_AUDIT_SHA="d4234cbeca5fe3aa22c4e1a5cda677d5b2bb17eba1ed885ac5b0592ac0a1412f"
# Current selection, not a requirement to run all supported orders.
SOURCE={
    6: ("P6_GRAD_MOD","18e0a26c44b36758f77af53237dbc38f7edfaae0fe963b5d05b1386d89545577",
        "ff4070042ab9f9d1a3243035f1610aa51ae0ddb5a28bf83e85c0fe1c283bdd92",8,8),
    8: ("P8_REFERENCE","9760106ec1ed56bcea251314f5a10394afe371f716a9ec5e7832f33330f34ab4",
        "79bf28597fb61d0209fad9d71221f76fc50f83f2bbd6b92712f1a3545836c00e",8,8),
    12: ("P12_QE16","789576fb24a6faeaff153a314fca0ee9ece7eaa323d32658ca616acfea3a006c",
        "5e9b8a2551bd968b22b24f76230f86a457009a1a6423376648cc36f2ca1fa535",16,16),
}
PHYSICAL_TIMES=(.0005,.002,.02,.05,.1,.2,.4,.6,.8)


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


def allocation(p,full,steps=None):
    """Explicit user policy. Intermediate >1000 non-full runs unspecified."""
    req(p in (6,8,10,12,16),"unsupported order in resource policy")
    if full:
        return {6:(8,True),8:(16,False),10:(32,False),12:(32,False),16:(64,False)}[p]
    req(steps is not None and 1<=steps<=1000,"non-full >1000 step policy unspecified")
    return (8,True) if p in (6,8) else (16,False)

def config(p,walltime):
    req(p in SOURCE,"no verified Stage9F source for this order")
    req(re.fullmatch(r"(?:[1-9]\d*-)?\d{1,2}:[0-5]\d:[0-5]\d",walltime),"invalid walltime")
    dt=BASE_DT if p in (6,8) else 5e-6
    n=round(T_END/dt)
    req(abs(n*dt-T_END)<1e-12,"noninteger step count")
    ranks,ccmt=allocation(p,True)
    beta=BASE_BETA if dt==BASE_DT else -np.expm1(np.log1p(-BASE_BETA)*dt/BASE_DT)
    milestones=sorted(set([1,2,3,10,100,1000]+[round(t/dt) for t in PHYSICAL_TIMES]))
    req(all(1<=k<=n for k in milestones),"milestones")
    return dict(order=p,dt=dt,steps=n,ranks=ranks,ccmt=ccmt,quadrature=16,
        beta=float(beta),write_interval=n//4,milestones=milestones,walltime=walltime,
        final_time=T_END,source_case=SOURCE[p][0])

def case_name(p):return f"P{p}_GRAD_FULL"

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

def verify_previous(droot,eroot,orders):
    verify(droot/"sp_audit.json",D_AUDIT_SHA)
    verify(eroot/"sp_audit.json",E_AUDIT_SHA)
    da=json.loads((droot/"sp_audit.json").read_text())
    ea=json.loads((eroot/"sp_audit.json").read_text())
    allsrc={}
    for p in orders:
        name,h,hist,rank,rule=SOURCE[p]
        prior=droot if p==6 else eroot
        c=prior/name
        report=(da if p==6 else ea)["cases"][name]
        req(report["completed"] and report["implementation_checks_pass"],"prior implementation gate: "+name)
        if p==12:req(report["active_quadrature_pass"],"QE16 startup gate")
        req((c/"QH_COMPLETE").read_text().strip()==f"100 {rank}","prior completion")
        verify(c/"QH_INPUT_SHA256.txt",h);verify(c/"ne_coeff_history.dat",hist)
        files=manifest(c/"QH_INPUT_SHA256.txt")
        for rel,expected in files.items():verify(c/rel,expected)
        allsrc[p]=(c,files)
    return allsrc

def prepare(args):
    droot=args.p6_source.resolve();eroot=args.previous.resolve();out=args.out.resolve()
    req(not out.exists(),"new output directory required; do not overwrite")
    for q in (droot,eroot):
        req(q!=out and q not in out.parents and out not in q.parents,"overlap with previous results")
    orders=sorted(set(args.orders))
    req(bool(orders) and all(p in SOURCE for p in orders),"choose verified orders 6,8,12")
    configs={case_name(p):config(p,getattr(args,f"walltime_p{p}")) for p in orders}
    allsrc=verify_previous(droot,eroot,orders)
    out.mkdir(parents=True)
    dump(out/"QH_PAIR.json",dict(scope="full physical-time comparison; dt differs by order; beta time scale matched; no formal p-convergence",
         cases=configs,reference_time=T_END,physical_improvement_proven=False,ready_for_production=False,
         prior_audit_sha256={"stage9d":D_AUDIT_SHA,"stage9e":E_AUDIT_SHA}))
    for name,cfg in configs.items():
        p=cfg["order"];src,files=allsrc[p];case=out/name;case.mkdir()
        for rel,h in files.items():
            if rel in ("set.usr","set.par","SIZE","set.slurm","QH_READY","QH_RULE.dat"):continue
            dst=case/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst);verify(dst,h)
        par=(src/"set.par").read_text()
        req("startFrom" not in par and "stopAt = numSteps" in par
            and "variableDt = no" in par and "timeStepper = BDF2" in par,"cold start only")
        par=substitute_one(par,r"^numSteps\s*=\s*100\s*$",f"numSteps = {cfg['steps']}")
        par=substitute_one(par,r"^writeInterval\s*=\s*100\s*$",f"writeInterval = {cfg['write_interval']}")
        par=substitute_one(par,r"^dt\s*=\s*[0-9.eE+-]+\s*$",f"dt = {cfg['dt']:.8e}")
        (case/"set.par").write_text(par)
        size=(src/"SIZE").read_text()
        size=substitute_one(size,r"^      parameter \(lpmin=\d+\).*$",
            f"      parameter (lpmin={cfg['ranks']}) ! Stage9F full MPI")
        req(re.search(rf"parameter \(lx1={p+1}\)",size) and "parameter (lx2=lx1-2)" in size,"SIZE order")
        (case/"SIZE").write_text(size)
        u=full_source((src/"set.usr").read_text(),cfg,SOURCE[p][4])
        (case/"set.usr").write_text(u)
        (case/"set.slurm").write_text(slurm_config((src/"set.slurm").read_text(),name,cfg,SOURCE[p][3]))
        (case/"QH_READY").write_text(f"P{p} {cfg['steps']} steps {cfg['ranks']} MPI QE16\n")
        np.savetxt(case/"QH_RULE.dat",split_rule(16),fmt="%.17e")
        dump(case/"sf_config.json",cfg)
        subprocess.run(["bash","-n",str(case/"set.slurm")],check=True)
        make_manifest(case)
        for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items():verify(case/rel,h)
    (out/"QH_PAIR_READY").write_text(sha(out/"QH_PAIR.json")+"\n")
    check(out)

def check(root):
    verify(root/"QH_PAIR.json",(root/"QH_PAIR_READY").read_text().strip())
    meta=json.loads((root/"QH_PAIR.json").read_text())
    req(bool(meta["cases"]),"empty case set")
    for name,cfg in meta["cases"].items():
        p=cfg["order"];req(name==case_name(p) and cfg==config(p,cfg["walltime"]),"unexpected config")
        case=root/name
        for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items():verify(case/rel,h)
        req(json.loads((case/"sf_config.json").read_text())==cfg,"case metadata")
        print(name,"CHECKSUM PASS",flush=True)
    return meta["cases"]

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

def common_grid(case,step):
    files=sorted(case.glob(f"stage37_samples_r*_t{step:06d}.dat"))
    req(len(files)==RANKS,"common grid rank coverage")
    rows=[]
    for f in files:
        lines=[l for l in f.read_text().splitlines() if l.strip() and not l.startswith("#")]
        if lines:rows.append(np.loadtxt(lines,ndmin=2))
    req(bool(rows),"empty common grid")
    d=np.vstack(rows);d=d[d[:,0].argsort()]
    req(d.shape[1]==13 and np.isfinite(d).all() and len(np.unique(d[:,0]))==len(d)
        and np.all(d[:,1]==step) and np.max(abs(d[:,2]-step*DT))<1e-8
        and np.all(d[:,12]<2),"common grid data")
    iz=(d[:,0].astype(int)-1)//40+1;ir=(d[:,0].astype(int)-1)%40+1
    req(np.max(abs(d[:,3]-(-5+(iz-.5)*.125)))<1e-10
        and np.max(abs(d[:,4]-(ir-.5)*.125))<1e-10,"common grid coords")
    ids=np.arange(1,4801)
    zz=-5+((ids-1)//40+.5)*.125;rr=((ids-1)%40+.5)*.125
    req(np.array_equal(d[:,0],ids[np.hypot(zz,rr)>=1.3]),"common grid missing points")
    return d

def common_tail(case):
    x=common_grid(case,round(.6/DT));y=common_grid(case,N)
    req(np.array_equal(x[:,0],y[:,0]),"common-grid id mismatch")
    w=y[:,4];du=y[:,5:7]-x[:,5:7];dp=y[:,7]-x[:,7];dp-=np.average(dp,weights=w)
    p=y[:,7]-np.average(y[:,7],weights=w)
    ur=np.sqrt(np.average(np.sum(du**2,axis=1),weights=w))
    denom=np.sqrt(np.average(np.sum(y[:,5:7]**2,axis=1),weights=w))
    return dict(scope="sampled exterior region only; legacy common grid interpolation, not entire-domain norm",
        points=len(y),times=[.6,T_END],velocity_RMS_change=float(ur),relative_velocity_RMS_change=float(ur/max(denom,1e-30)),
        pressure_gaugefree_RMS_change=float(np.sqrt(np.average(dp**2,weights=w))),
        pressure_gaugefree_RMS_final=float(np.sqrt(np.average(p**2,weights=w))))

def tail_summary(com,surf):
    # Force is linear in the Lamb coefficients. Compute its basis once,
    # then evaluate every saved coefficient without repeating quadrature.
    keys=("Cd_pressure","Cd_viscous","Cd")
    B=np.array([[drag(c)[k] for k in keys] for c in np.eye(6)])
    f=com@B
    req(np.max(abs(f[-1]-np.array([drag(com[-1])[k] for k in keys])))<1e-9,"force linearity")
    first=N-round(.02/DT)
    coef=com[first:];v=surf[first:,2,2:6];h=f[first:]
    return dict(scope="last 0.02 s; wall history uses original 128-point RMS and sampled maxima",
        start_time=first*DT,end_time=N*DT,
        Cd_range={k:float(np.ptp(h[:,i])) for i,k in enumerate(keys)},
        Cd_final={k:float(f[-1,i]) for i,k in enumerate(keys)},
        coeff_max_relative_change_to_final=float(np.max(np.linalg.norm(coef-coef[-1],axis=1))/max(np.linalg.norm(coef[-1]),1e-30)),
        surface_ranges=np.ptp(v,axis=0).tolist(),surface_max_over_tail=np.max(v,axis=0).tolist())

def analyze_case(case,cfg):
    global N,DT,RANKS,BETA
    p=cfg["order"];N=cfg["steps"];DT=cfg["dt"];RANKS=cfg["ranks"];BETA=cfg["beta"]
    req((case/"QH_COMPLETE").read_text().strip()==f"{N} {RANKS}","incomplete run")
    log=(case/"qh_runtime.log").read_text()
    req(re.search(rf"Number of MPI ranks\s*:\s*{RANKS}\b",log)
        and "run successful: dying" in log.lower()
        and re.search(r"Mesh check complete for\s+6400 elements",log,re.I)
        and "QG RULE QE16" in log and "SN native geometry verified" in log
        and "SF FATAL" not in log,"runtime gate")
    raw,com,err=read_coeff(case);replay=extraction_replay(case,raw)
    conv=np.loadtxt(case/"stage37_convergence_history.dat",ndmin=2)
    req(conv.shape==(N,13) and np.isfinite(conv).all() and np.array_equal(conv[:,0],np.arange(1,N+1))
        and np.max(abs(conv[:,1]-DT*conv[:,0]))<1e-8,"convergence coverage")
    surf=surface_history(case)
    gh=np.loadtxt(case/"sn_ghost_history.dat",ndmin=2)
    req(gh.shape[1]==3 and np.isfinite(gh).all() and set(range(N+1)).issubset(set(gh[:,0].astype(int))),"ghost history coverage")
    q,w=grid(512);qd=np.cos(np.linspace(np.pi,0,4097));q0,w0=leggauss(128)
    M=local_matrix(p,q);Md=local_matrix(p,qd);D=local_matrix(p,q,True);M0=local_matrix(p,q0)
    z,y,E,G=model(p,LAM);zz,rr=np.meshgrid(z,y,indexing="ij")
    results={};ghosterr=0.
    for step in cfg["milestones"]:
        per={};uv={}
        for ph in PHASES:
            v,t,inside,cage,c,ids=read_patch(case,p,step,ph)
            rad=np.hypot(zz,rr).ravel()[ids];supp=(rad>=CUT)&(rad<1-1e-12)
            req(np.all(inside[supp]),"ghost support mask")
            ge=float(np.max(abs(t[supp]-(G[ids]@c)[supp])));ghosterr=max(ghosterr,ge)
            req(ge<1e-9,"ghost map mismatch")
            uu=rotate(M@v,q);dense=rotate(Md@v,qd)
            old=rms(rotate(M0@v,q0),w0)
            req(np.max(abs(old-surf[step,PHASES.index(ph),2:4]))<2e-9,"native trace crosscheck")
            errnod=v-(E[ids]+G[ids])@c;free=~(inside|cage)
            req(free.any() and cage.any(),"mask coverage")
            per[ph]={"Un_rms":float(rms(uu,w)[0]),"Ut_rms":float(rms(uu,w)[1]),
                "Un_sample_max":float(np.max(abs(dense[:,0]))),"Ut_sample_max":float(np.max(abs(dense[:,1]))),
                "signed_Un_mean":float(np.dot(w,uu[:,0])/sum(w)),
                "radial_gradient_error_per_s":(rms(rotate(D@v-lamb_radial(q,c),q),w)/A).tolist(),
                "ghost_target_error":ge,"inside_count":int(inside.sum()),"cage_count":int(cage.sum()),
                "free_count":int(free.sum()),"max_cage_radius_over_a":float(np.max(rad[cage])),
                "free_error_trace_rms":rms(rotate(M@(errnod*free[:,None]),q),w).tolist(),
                "analytical_model_trace_rms":rms(rotate(M@((E[ids]+G[ids])@c),q),w).tolist()}
            uv[ph]=uu
        per["pointwise_PCORR_delta_rms"]=rms(uv["PCORR_AFTER"]-uv["PCORR_BEFORE"],w).tolist()
        per["pointwise_POST_delta_rms"]=rms(uv["FINAL"]-uv["PCORR_AFTER"],w).tolist()
        per["time"]=step*DT;per["Cd"]=drag(com[step]);per["wall"]=wall_summary(case,step)
        qua=quadrature_compare(case,step);per["quadrature"]=qua
        per["active_quadrature_pass"]=bool(qua["QE32_vs_QE64_reference_check"] and qua["rules"]["16"]["within_proposed_tolerances"])
        results[str(step)]=per
    f=results[str(N)]["FINAL"];tail=tail_summary(com,surf);common=common_tail(case)
    # Acceptance criteria are explicitly research gates, not physical validation.
    no_slip=bool(f["Un_rms"]<=1e-4 and f["Ut_rms"]<=1e-4 and f["Un_sample_max"]<=1e-3 and f["Ut_sample_max"]<=1e-3)
    tail_noslip=bool(np.all(np.array(tail["surface_max_over_tail"])<=np.array([1e-4,1e-4,1e-3,1e-3])))
    steady=bool(tail["Cd_range"]["Cd"]<=1e-5 and tail["coeff_max_relative_change_to_final"]<=1e-4
        and max(tail["surface_ranges"][:2])<=1e-5 and common["relative_velocity_RMS_change"]<=1e-3)
    return dict(completed=True,config=cfg,coefficient_recurrence_error=err,
        extraction_replay={"checkpoints":replay["checkpoints"],"max_relative_raw_replay":replay["max_relative_raw_replay"],"pass":replay["pass_"]},
        CFL_max=float(np.max(conv[:,10])),CFL_gate=bool(np.max(conv[:,10])<=.5),
        ghost_target_max_map_error=ghosterr,max_abs_ghost_target=float(np.max(gh[:,2])),
        Cd_final=drag(com[-1]),milestones=results,tail=tail,common_exterior_change=common,
        no_slip_gate=no_slip,tail_no_slip_gate_128=tail_noslip,steady_candidate_gate=steady,
        active_quadrature_pass=bool(all(v["active_quadrature_pass"] for v in results.values())),
        implementation_checks_pass=bool(replay["pass_"] and ghosterr<1e-9
            and max(v["wall"]["Lamb_wall_max_abs"] for v in results.values())<1e-10))

def partial_case(case,cfg,error):
    result=dict(completed=False,config=cfg,error=str(error))
    f=case/"stage37_convergence_history.dat"
    if f.is_file():
        try:
            d=np.loadtxt(f,ndmin=2)
            if len(d) and d.shape[1]==13 and np.isfinite(d).all():
                result.update(last_recorded_step=int(d[-1,0]),last_recorded_time=float(d[-1,1]),
                    CFL_max_so_far=float(np.max(d[:,10])))
        except Exception:pass
    return result

def analyze(root):
    cases=check(root);results={}
    for name,cfg in cases.items():
        try:results[name]=analyze_case(root/name,cfg)
        except Exception as exc:
            traceback.print_exc();results[name]=partial_case(root/name,cfg,exc)
        print(name,"ANALYSIS", "COMPLETE" if results[name]["completed"] else "INCOMPLETE",flush=True)
        dump(root/"sf_audit.json",dict(scope="full physical time; distinct dt; no formal p-convergence",
            cases=results,physical_improvement_proven=False,ready_for_production=False))
    return 0 if all(x["completed"] for x in results.values()) else 2

def collect(root,archive,fields=False):
    req(not archive.exists(),"archive exists")
    cases=check(root)
    with tarfile.open(archive,"w:gz",compresslevel=3) as t:
        t.add(Path(__file__).resolve(),arcname=Path(__file__).name)
        for q in root.iterdir():
            if q.is_file():t.add(q,arcname=str(Path(root.name)/q.name))
        for name in cases:
            case=root/name
            for q in case.iterdir():
                if not q.is_file():continue
                wanted=q.name.startswith(("sf_","sp_","sn_","es_","ne_","stage37_","stage38_","stage39_","stage35AD_","qh_","slurm_","QH_"))
                wanted|=q.name in ("SIZE","STAGE12","set.usr","set.par","set.slurm")
                wanted|=fields and bool(re.fullmatch(r"set0\.f\d+",q.name))
                if wanted:t.add(q,arcname=str(Path(root.name)/name/q.name))
    print(archive,archive.stat().st_size)

def selftest():
    for p in (6,8,10,12,16):
        print("resource",p,"full",allocation(p,True),"short",allocation(p,False,1000))
    for p in SOURCE:
        c=config(p,"1-00:00:00");q,w=grid(64)
        z,y=nodes(p);zz,rr=np.meshgrid(z,y,indexing="ij")
        M=trace_matrix(z,y,q);D=radial_trace_matrix(z,y,q)
        req(np.max(abs(M.sum(axis=1)-1))<1e-11,"partition unity")
        req(np.max(abs(M@(zz**2+rr**2).ravel()-1))<1e-11,"circle reproduction")
        req(np.max(abs(D@(zz**2+rr**2).ravel()-2))<1e-9,"circle derivative")
        req(abs(np.log1p(-c["beta"])/c["dt"]-np.log1p(-BASE_BETA)/BASE_DT)<1e-9,"physical relaxation")
        print(p,"steps",c["steps"],"beta",c["beta"],"milestones",c["milestones"])
    req(abs(drag(FINAL_C)["Cd"]-1.0932966707463398)<1e-9,"force selftest")
    print("SELFTEST PASS (offline only)")

def main():
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest="action",required=True)
    sub.add_parser("selftest")
    s=sub.add_parser("prepare")
    s.add_argument("--p6-source",type=Path,required=True,help="Stage9D output directory")
    s.add_argument("--previous",type=Path,required=True,help="Stage9E output directory")
    s.add_argument("--out",type=Path,required=True)
    s.add_argument("--orders",type=int,nargs="+",choices=(6,8,12),default=[6,8,12])
    s.add_argument("--walltime-p6",default="1-00:00:00")
    s.add_argument("--walltime-p8",default="1-12:00:00")
    s.add_argument("--walltime-p12",default="10-00:00:00")
    for k in ("check","analyze","collect"):
        s=sub.add_parser(k);s.add_argument("--out",type=Path,required=True)
        if k=="collect":
            s.add_argument("--archive",type=Path,required=True)
            s.add_argument("--fields",action="store_true",help="include all native field checkpoints")
    a=ap.parse_args()
    if a.action=="selftest":selftest()
    elif a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":return analyze(a.out)
    elif a.action=="collect":collect(a.out,a.archive,a.fields)
    return 0
if __name__=="__main__":raise SystemExit(main())
