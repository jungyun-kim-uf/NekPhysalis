#!/usr/bin/env python3
"""Stage9L: exact-trace SEM with reduced interior pressure modes and low wall-divergence moments.
Reconstructs the actual V3 scaled pressure Schur blocks before generating new cases.
No post-solve velocity overwrite, force calibration, mesh change or undocumented .par keys.
Uniform P8/P6, original HN3/QE16 extraction, stationary axisymmetric sphere.
Requires verified completed 9F case and Python NumPy/SciPy. No source case edited.
New private core patches, no final-velocity overwrite or empirical force calibration.
"""
import os
for k in ("OPENBLAS_NUM_THREADS","OMP_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(k,"1")
import argparse, hashlib, json, re, shutil, subprocess, tarfile, traceback
from pathlib import Path
import numpy as np
import scipy.linalg as la
from scipy.special import roots_jacobi
from scipy.interpolate import BarycentricInterpolator
from numpy.polynomial.legendre import Legendre, leggauss, legvander
A=.005
NU=1e-4
CUT=.5
LAM=(.001,.01)
T_END=.8
BASE_DT=2e-5
BASE_BETA=.01
PHASES=("PCORR_BEFORE","PCORR_AFTER","FINAL")
RULE=16
RANKS=16
N=40000
DT=BASE_DT
BETA=BASE_BETA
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


def gll(p):
    return np.r_[-1.,roots_jacobi(p-1,1,1)[0],1.]


def tensor(x,y):
    return np.einsum('qi,qj->qij',x,y).reshape(len(x),-1)


def xy(p):
    z,r=nodes(p)
    zz,rr=np.meshgrid(z,r,indexing='ij')
    return zz.ravel(),rr.ravel()


def interp(p,zq,rq,side):
    z,y=nodes(p); n=p+1
    iz=np.arange(side*p,side*p+n)
    ids=(iz[:,None]*n+np.arange(n)[None,:]).ravel()
    X=BarycentricInterpolator(z[iz],np.eye(n),axis=0)
    Y=BarycentricInterpolator(y,np.eye(n),axis=0)
    ret=[]
    for xx,yy in ((X(zq),Y(rq)),(X.derivative(zq),Y(rq)),(X(zq),Y.derivative(rq))):
        o=np.zeros((len(zq),(2*p+1)*n))
        o[:,ids]=tensor(xx,yy); ret.append(o)
    return ret


def trace_space(p):
    """Exact polynomial factor F for both components; ur also has factor r.
    Axial regularity du_z/dr=0 at r=0. q is continuous at z=0.
    """
    zz,rr=xy(p); f=zz**2+rr**2-1
    blocks=[]
    for comp in (0,1):
        pz=p-2; pr=p-2-comp
        x=gll(pz); y=(gll(pr)+1)/2
        zl=np.r_[(x+1)/2-1,(x[1:]+1)/2]
        Q=np.zeros((len(zz),len(zl)*len(y)))
        for side,mask in ((0,zz<=0),(1,zz>0)):
            iz=np.arange(side*pz,side*pz+pz+1)
            X=BarycentricInterpolator(zl[iz],np.eye(pz+1),axis=0)
            Y=BarycentricInterpolator(y,np.eye(pr+1),axis=0)
            ids=(iz[:,None]*(pr+1)+np.arange(pr+1)[None,:]).ravel()
            Q[np.ix_(mask,ids)]=tensor(X(zz[mask]),Y(rr[mask]))
        if comp==0:
            R=BarycentricInterpolator(y,np.eye(pr+1),axis=0).derivative(0.)
            Q=Q@np.kron(np.eye(len(zl)),la.null_space(R[None,:]))
        blocks.append((f*rr**comp)[:,None]*Q)
    Z=np.zeros((2*len(zz),sum(a.shape[1] for a in blocks)))
    Z[0::2,:blocks[0].shape[1]]=blocks[0]
    Z[1::2,blocks[0].shape[1]:]=blocks[1]
    Q,S,_=la.svd(Z,full_matrices=False)
    req(S[-1]>1e-12*S[0],"factor basis rank loss")
    return Q


def wall_ops(p,nq=256,dense=False):
    if dense:
        q=np.cos(np.linspace(np.pi,0,4097))
        # endpoints for maxima only; divergence evaluated away from axis
        w=np.ones_like(q)
    else:
        x,w0=leggauss(nq)
        q=np.r_[(x-1)/2,(x+1)/2];w=np.tile(w0/2,2)
    r=np.sqrt(np.maximum(0,1-q*q))
    n=(2*p+1)*(p+1)
    V=np.zeros((2*len(q),2*n));J=np.zeros((len(q),2*n))
    for side,mask in ((0,q<0),(1,q>=0)):
        E,Dz,Dr=interp(p,q[mask],r[mask],side)
        inds=np.flatnonzero(mask)
        V[2*inds,0::2]=E;V[2*inds+1,1::2]=E
        J[inds,0::2]=Dz
        J[inds,1::2]=Dr+E/np.maximum(r[mask,None],1e-14)
    return q,w,V,J



PRIOR_AUDIT='420c61bff9e7b3138c4cbec3a5ad2259d66b097a5c3ae8ec3acfbe837b60fb3a'
PRIOR_MANIFEST='d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512'

CASES={
    'P8_TRACE_WDIV': {'wall_moments':4,'pressure_degree':-1,'pressure_lift':True},
    'P8_TRACE_PM2': {'wall_moments':0,'pressure_degree':2,'pressure_lift':True},
    'P8_TRACE_WDIV_PM2': {'wall_moments':4,'pressure_degree':2,'pressure_lift':True},
}
V3_AUDIT='34184dda2d9421c4ede1f6e1b01242b70e5a3bb01e78a8f662ce56d16ad21be2'
V3_BLOCKS={
'P8_TRACE':'80d891b36b758a3e32e632d26a8ed1c2a90c4a91b2fd1e89da7f18b75683353d',
'P8_TRACE_PFREE':'c4ec500ed5b2a79254e61e7bb0e44470ecaa6e8d0bacbe8e63b51bc6ce6dbc47',
'P8_TRACE_DIV_PFREE':'2fb4ae006192265ee779ba34d9cdbe218987fac8aa3e8927719f83737b4a49f6',
}
V3_SPACES={'P8_TRACE': '385023e7eb9cb730c25ee469e23b961852c63002facede814560dd1e42ad507c', 'P8_TRACE_PFREE': 'f548db061147632b06864dba10599ee734920895bad732fc42c68acf7cafbca3', 'P8_TRACE_DIV_PFREE': '75e586b9831c51c5a7075c966a30b2c1990ba3b5f220287282ceb77c67087883'}
def unique_patch(case,step=40000,phase="FINAL"):
    v,t,inside,cage,c,ids=read_patch(case,8,step,phase)
    # first occurrence of each shared node; ordering z then r; component interleaved
    _, ix=np.unique(ids,return_index=True)
    return v[ix].reshape(-1), t[ix].reshape(-1), inside[ix], cage[ix], c

def space(cage,strong):
    z,r=nodes(8); zz,rr=xy(8)
    X=trace_space(8)
    q,w,V,J=wall_ops(8,128)
    # Low-order wall-divergence moments, NOT every pointwise value.
    req(strong in (0,4),"supported wall moment count")
    H=legvander(q,strong-1).T@(w[:,None]*J) if strong else np.zeros((0,306))
    if strong:
        X=X@la.null_space(H@X,rcond=1e-10)
    fixed=np.repeat(cage,2)
    fixed[1::2]|=rr==0
    L=np.zeros((306,306))
    B=X[fixed]
    L[:,fixed]=X@la.pinv(B,rtol=1e-11)
    Z=X@la.null_space(B,rcond=1e-11)
    Z[fixed]=0.
    # Re-orthogonalize after setting fixed rows exactly zero.
    Z=la.qr(Z,mode="economic")[0]
    Z[fixed]=0.
    req(np.max(abs(V@Z))<1e-9,"homogeneous trace")
    if strong:req(np.max(abs(H@Z))<1e-9,"homogeneous wall divergence moments")
    # Test every active analytic Lamb coefficient, not only one final snapshot.
    C=np.zeros((306,6))
    for n,c in enumerate(np.eye(6)):
        uv=np.zeros((153,2))
        uv[cage]=lamb(zz[cage],rr[cage],c)
        C[:,n]=uv.ravel()
    E=L@C
    req(np.max(abs((E-C)[fixed]))<1e-10,"Lamb cage incompatible with space")
    req(np.max(abs(V@E))<1e-10,"affine trace")
    if strong:req(np.max(abs(H@E))<1e-9,"affine wall divergence moments")
    return z,r,X,Z,L,fixed,{"affine_dim":X.shape[1],"homogeneous_dim":Z.shape[1],
      "cage_nodes":int(cage.sum()),"fixed_components":int(fixed.sum()),
      "basis_trace_max":float(np.max(abs(V@Z))),
      "basis_wall_div_max_dimensionless":float(np.max(abs(J@Z))),
      "all_mode_cage_residual":float(np.max(abs((E-C)[fixed])))}

def test_space(cage,strong,actual=None):
    z,r,X,Z,L,fix,report=space(cage,strong)
    rng=np.random.default_rng(912)
    # Nonuniform positive diagonal mass, deliberately not identity.
    mass=np.exp(rng.uniform(-4,0,306)); mass[1::2]=mass[::2]
    P=Z@la.solve(Z.T@(mass[:,None]*Z),Z.T*mass,assume_a="pos")
    G=P/mass[None,:]
    report.update(projector_idempotence=float(np.max(abs(P@P-P))),
       inverse_symmetry=float(np.max(abs(G-G.T))),
       inverse_min_eigenvalue=float(la.eigvalsh(G)[0]))
    req(report["projector_idempotence"]<1e-9 and report["inverse_symmetry"]<1e-9,"projector algebra")
    # Reduced SPD Helmholtz and reduced pressure KKT manufactured test.
    H=np.diag(mass)+.01*np.eye(306)
    Ared=Z.T@H@Z
    Bred=rng.normal(size=(min(20,Z.shape[1]-1),Z.shape[1]))
    yy=rng.normal(size=Z.shape[1]);pp=rng.normal(size=len(Bred))
    sol=la.solve(np.block([[Ared,Bred.T],[Bred,np.zeros((len(pp),len(pp)))]]),
                 np.r_[Ared@yy+Bred.T@pp,Bred@yy],assume_a="sym")
    report["manufactured_reduced_KKT_max_error"]=float(np.max(abs(sol-np.r_[yy,pp])))
    if actual is not None:
        v,t=actual
        base=L@t;new=base+P@(v-base)
        q,w,V,J=wall_ops(8,512)
        report.update(frozen_lift_fixed_residual=float(np.max(abs((new-t)[fix]))),
          frozen_projection_max_change=float(np.max(abs(new-v))),
          frozen_projection_max_velocity=float(np.max(abs(new))),
          frozen_projection_wall_max=float(np.max(abs(V@new))),
          frozen_projection_wall_div_rms=float(np.sqrt(np.dot(w,(J@new)**2)/sum(w))/A))
    return report

def write_space(path,cage,strong):
    z,r,X,Z,L,fix,report=space(cage,strong)
    with path.open("w") as f:
        f.write(f"{Z.shape[1]}\n")
        f.write(" ".join("%.17e"%x for x in z)+"\n")
        f.write(" ".join("%.17e"%x for x in r)+"\n")
        f.write(" ".join(str(int(x)) for x in cage)+"\n")
        f.write(" ".join(str(int(x)) for x in fix)+"\n")
        for col in Z.T:f.write(" ".join("%.17e"%x for x in col)+"\n")
        for col in L.T:f.write(" ".join("%.17e"%x for x in col)+"\n")
    return report

SK_INCLUDE='      integer sk_n,sk_d,sk_cap\n      parameter (sk_n=153,sk_d=306,sk_cap=2048)\n      integer sk_rank,sk_num,sk_idx(sk_cap),sk_node(sk_cap)\n      integer sk_cage(sk_n),sk_fix(sk_d)\n      real sk_z(17),sk_r(9),sk_mult(sk_cap)\n      real sk_proj(sk_d,sk_d),sk_liftmat(sk_d,sk_d)\n      common /sk_space_i/ sk_rank,sk_num,sk_idx,sk_node,\n     $                    sk_cage,sk_fix\n      common /sk_space_r/ sk_z,sk_r,sk_mult,sk_proj,sk_liftmat\n      real sk_q(sk_d,sk_d),sk_w(sk_d)\n      common /sk_fact_r/ sk_q,sk_w\n'
FORTRAN="\n      subroutine sk_setup\n      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKSPACE'\n      integer e,i,j,k,l,ii,jj,nn,kk,iu,ios,bad\n      real zz,rr,mass(sk_n),wk(sk_n),cnt(sk_n)\n      real zbase(sk_d,sk_d),gram(sk_d,sk_d)\n      real chol(sk_d,sk_d),tmp(sk_d),wm(sk_d)\n      integer mask_inside_u(lx1,ly1,lz1,lelv)\n      integer mask_cage_u(lx1,ly1,lz1,lelv)\n      common /physalis_masks_u/ mask_inside_u,mask_cage_u\n      logical sk_ready\n      save sk_ready\n      data sk_ready /.false./\n      if (sk_ready) return\n      if (.not.ifaxis.or.if3d.or.ifstrs.or.lx1.ne.9\n     $    .or.lx2.ne.7.or.nelgt.ne.6400) then\n         write(6,*) 'SK FATAL unsupported geometry'\n         call exitt\n      endif\n      open(newunit=iu,file='sk_space.dat',status='old',iostat=ios)\n      if (ios.ne.0) call exitt\n      read(iu,*) sk_rank\n      if (sk_rank.lt.1.or.sk_rank.gt.sk_d) call exitt\n      read(iu,*) sk_z\n      read(iu,*) sk_r\n      read(iu,*) sk_cage\n      read(iu,*) sk_fix\n      do j=1,sk_rank\n         read(iu,*) zbase(:,j)\n      enddo\n      do j=1,sk_d\n         read(iu,*) sk_liftmat(:,j)\n      enddo\n      close(iu)\n      sk_num=0\n      mass=0\n      cnt=0\n      bad=0\nc     Map ALL element copies, not just cut elements; thus shared SEM\nc     face values remain single-valued after scatter, also across MPI.\n      do e=1,nelv\n      do j=1,ly1\n      do i=1,lx1\n         zz=xm1(i,j,1,e)/0.005d0\n         rr=ym1(i,j,1,e)/0.005d0\n         if (abs(zz).gt.1.000000001d0.or.\n     $       rr.gt.1.000000001d0.or.rr.lt.-1.d-9) cycle\n         ii=minloc(abs(sk_z-zz),dim=1)\n         jj=minloc(abs(sk_r-rr),dim=1)\n         if (abs(sk_z(ii)-zz).gt.1.d-9.or.\n     $       abs(sk_r(jj)-rr).gt.1.d-9) then\n            bad=1\n            cycle\n         endif\n         nn=(ii-1)*9+jj\n         sk_num=sk_num+1\n         if (sk_num.gt.sk_cap) call exitt\n         sk_idx(sk_num)=i+lx1*(j-1+ly1*(e-1))\n         sk_node(sk_num)=nn\n         sk_mult(sk_num)=vmult(i,j,1,e)\n         cnt(nn)=cnt(nn)+sk_mult(sk_num)\n         mass(nn)=mass(nn)+bm1(i,j,1,e)\n         if (abs(vtrans(i,j,1,e,1)-1.d0).gt.1.d-12) bad=1\n         if (mask_cage_u(i,j,1,e).ne.sk_cage(nn)) bad=1\nc        Check all actually fixed components are represented in basis.\n         if (v1mask(i,j,1,e).lt.0.5.and.\n     $       sk_fix(2*nn-1).ne.1) bad=1\n         if (v2mask(i,j,1,e).lt.0.5.and.\n     $       sk_fix(2*nn).ne.1) bad=1\n      enddo\n      enddo\n      enddo\n      call gop(cnt,wk,'+  ',sk_n)\n      call gop(mass,wk,'+  ',sk_n)\n      if (maxval(abs(cnt-1.d0)).gt.1.d-10) bad=1\n      if (minval(mass).le.0.d0) bad=1\n      if (iglsum(bad,1).ne.0) then\n         if (nid.eq.0) write(6,*) 'SK FATAL mapping/mask/mass'\n         call exitt\n      endif\n      do i=1,sk_n\n         wm(2*i-1)=mass(i)/maxval(mass)\n         wm(2*i)=wm(2*i-1)\n      enddo\nc     M-orthogonal projector: Z (Z^T M Z)^(-1) Z^T M.\n      gram=0\n      chol=0\n      do j=1,sk_rank\n      do i=1,sk_rank\n         gram(i,j)=sum(zbase(:,i)*wm*zbase(:,j))\n      enddo\n      enddo\n      do i=1,sk_rank\n      do j=1,i\n         chol(i,j)=gram(i,j)\n         do k=1,j-1\n            chol(i,j)=chol(i,j)-chol(i,k)*chol(j,k)\n         enddo\n         if (i.eq.j) then\n            if (chol(i,j).le.1.d-14) call exitt\n            chol(i,j)=sqrt(chol(i,j))\n         else\n            chol(i,j)=chol(i,j)/chol(j,j)\n         endif\n      enddo\n      enddo\n      do j=1,sk_d\n         tmp=0\n         tmp(1:sk_rank)=zbase(j,1:sk_rank)*wm(j)\n         do i=1,sk_rank\n            do k=1,i-1\n               tmp(i)=tmp(i)-chol(i,k)*tmp(k)\n            enddo\n            tmp(i)=tmp(i)/chol(i,i)\n         enddo\n         do i=sk_rank,1,-1\n            do k=i+1,sk_rank\n               tmp(i)=tmp(i)-chol(k,i)*tmp(k)\n            enddo\n            tmp(i)=tmp(i)/chol(i,i)\n         enddo\n         sk_proj(:,j)=matmul(zbase(:,1:sk_rank),tmp(1:sk_rank))\n      enddo\nc     Store the factored projector Q Q^T M; Q^T M Q=I.\nc     Q=Z L^{-T}, with normalized positive diagonal M.\n      sk_w=wm\n      sk_q=0\n      do j=1,sk_d\n         tmp=0\n         tmp(1:sk_rank)=zbase(j,1:sk_rank)\n         do i=1,sk_rank\n            do k=1,i-1\n               tmp(i)=tmp(i)-chol(i,k)*tmp(k)\n            enddo\n            tmp(i)=tmp(i)/chol(i,i)\n         enddo\n         sk_q(j,1:sk_rank)=tmp(1:sk_rank)\n      enddo\n      if (maxval(abs(matmul(sk_proj,sk_proj)-sk_proj))\n     $    .gt.1.d-9) call exitt\n      do i=1,sk_d\n         if (sk_fix(i).eq.1.and.\n     $       maxval(abs(sk_proj(i,:))).gt.1.d-10) call exitt\n      enddo\n      if (nid.eq.0) write(6,*) 'SK SETUP PASS rank=',sk_rank\n      sk_ready=.true.\n      return\n      end\n\n      subroutine sk_gather(u,v,b)\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKSPACE'\n      real u(*),v(*),b(sk_d),work(sk_d)\n      integer i,k,l\n      b=0\n      do i=1,sk_num\n         k=sk_idx(i)\n         l=sk_node(i)\n         b(2*l-1)=b(2*l-1)+sk_mult(i)*u(k)\n         b(2*l)=b(2*l)+sk_mult(i)*v(k)\n      enddo\n      call gop(b,work,'+  ',sk_d)\n      return\n      end\n\n      subroutine sk_scatter(u,v,b)\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKSPACE'\n      real u(*),v(*),b(sk_d)\n      integer i,k,l\n      do i=1,sk_num\n         k=sk_idx(i)\n         l=sk_node(i)\n         u(k)=b(2*l-1)\n         v(k)=b(2*l)\n      enddo\n      return\n      end\n\n      subroutine sk_project(u,v)\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKSPACE'\n      real u(*),v(*),b(sk_d),c(sk_d)\n      if (istep.le.0) return\n      call sk_gather(u,v,b)\n      call sk_fact_apply(b,c)\n      call sk_scatter(u,v,c)\n      return\n      end\n\n      subroutine sk_fact_apply(b,c)\n      include 'SIZE'\n      include 'SKSPACE'\n      real b(sk_d),c(sk_d),w(sk_d)\n      w=0\n      w(1:sk_rank)=matmul(transpose(sk_q(:,1:sk_rank)),\n     $                  sk_w*b)\n      c=matmul(sk_q(:,1:sk_rank),w(1:sk_rank))\n      end\n\n      subroutine sk_affine(u,v)\n      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\nc     Apply affine boundary lift BEFORE forming momentum residual.\nc     Not a post-solve velocity correction.\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKSPACE'\n      real u(*),v(*),b(sk_d),lift(sk_d),c(sk_d),err\n      integer i\n      if (istep.le.0) return\n      call sk_setup\n      call sk_gather(u,v,b)\n      lift=matmul(sk_liftmat,b)\n      call sk_fact_apply(b-lift,c)\n      c=lift+c\n      err=0\n      do i=1,sk_d\n         if (sk_fix(i).eq.1) err=max(err,abs(c(i)-b(i)))\n      enddo\n      if (err.gt.1.d-8.or.maxval(abs(c)).gt.3.d0\n     $    .or..not.all(ieee_is_finite(c))) then\n         if (nid.eq.0) write(6,*) 'SK FATAL lift',\n     $       istep,err,maxval(abs(c))\n         call exitt\n      endif\n      call sk_scatter(u,v,c)\n      return\n      end\n\n      subroutine sk_helm(o1,o2,o3,b1,b2,b3,h1,h2,tol,nmx)\nc     Projected CG in mass-whitened coordinates.\nc     Positive norm ||P M^{-1} r||_M, never r^T z by cancellation.\n      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n      include 'SIZE'\n      include 'TOTAL'\n      integer nmx,n,it,i,iu,nt,imax\n      parameter (nt=lx1*ly1*lz1*lelv)\n      real o1(*),o2(*),o3(*),b1(*),b2(*),b3(*),h1(*),h2(*)\n      real tol,rr1(nt),rr2(nt),r1(nt),r2(nt),p1(nt),p2(nt)\n      real z1(nt),z2(nt),a1(nt),a2(nt),mass(nt),mw(nt)\n      save rr1,rr2,r1,r2,p1,p2,z1,z2,a1,a2,mass,mw\n      real rho,rho0,rho_old,den,alpha,beta,threshold,absres\n      real glsc3\n      logical ok,restart,checked\n      if (istep.le.0) then\n         call ophinv(o1,o2,o3,b1,b2,b3,h1,h2,tol,nmx)\n         return\n      endif\n      n=lx1*ly1*lz1*nelv\n      call copy(mass,bm1,n)\n      call dssum(mass,lx1,ly1,lz1)\n      call col3(mw,mass,vmult,n)\n      call invcol1(mass,n)\n      call copy(rr1,b1,n)\n      call copy(rr2,b2,n)\n      call sk_h_assemble(rr1,rr2,n)\n      call copy(r1,rr1,n)\n      call copy(r2,rr2,n)\n      call rzero(o1,n)\n      call rzero(o2,n)\n      call rzero(o3,n)\n      call rzero(p1,n)\n      call rzero(p2,n)\n      rho0=0\n      rho_old=1\n      ok=.false.\n      imax=400\n      do it=0,imax\n         restart=it.eq.0.or.mod(it,20).eq.0\n         checked=restart\n         if (it.gt.0.and.restart) then\n            call sk_project(o1,o2)\n            call sk_h_action(a1,a2,o1,o2,h1,h2,n)\n            call copy(r1,rr1,n)\n            call copy(r2,rr2,n)\n            call add2s2(r1,a1,-1.d0,n)\n            call add2s2(r2,a2,-1.d0,n)\n         endif\n   10    continue\n         call col3(z1,r1,mass,n)\n         call col3(z2,r2,mass,n)\n         call col2(z1,v1mask,n)\n         call col2(z2,v2mask,n)\n         call sk_project(z1,z2)\n         rho=glsc3(z1,z1,mw,n)+glsc3(z2,z2,mw,n)\n         if (.not.ieee_is_finite(rho).or.rho.lt.0.d0) exit\n         if (it.eq.0) rho0=rho\n         absres=sqrt(rho)\n         threshold=max(1.d-10*sqrt(rho0),1.d-12)\n         if (absres.le.threshold) then\n            if (.not.checked) then\n               call sk_project(o1,o2)\n               call sk_h_action(a1,a2,o1,o2,h1,h2,n)\n               call copy(r1,rr1,n)\n               call copy(r2,rr2,n)\n               call add2s2(r1,a1,-1.d0,n)\n               call add2s2(r2,a2,-1.d0,n)\n               checked=.true.\n               restart=.true.\n               goto 10\n            endif\n            ok=.true.\n            exit\n         endif\n         if (it.eq.imax) exit\n         beta=0\n         if (.not.restart) beta=rho/rho_old\n         call cmult(p1,beta,n)\n         call cmult(p2,beta,n)\n         call add2(p1,z1,n)\n         call add2(p2,z2,n)\n         call sk_project(p1,p2)\n         call sk_h_action(a1,a2,p1,p2,h1,h2,n)\n         den=glsc3(p1,a1,vmult,n)+glsc3(p2,a2,vmult,n)\n         if (.not.ieee_is_finite(den).or.den.le.0.d0) exit\n         alpha=rho/den\n         if (.not.ieee_is_finite(alpha)) exit\n         call add2s2(o1,p1,alpha,n)\n         call add2s2(o2,p2,alpha,n)\n         call add2s2(r1,a1,-alpha,n)\n         call add2s2(r2,a2,-alpha,n)\n         rho_old=rho\n      enddo\n      if (.not.ok) then\n         if (nid.eq.0) write(6,*) 'SK FATAL Helmholtz',istep,it\n         call exitt\n      endif\n      if (nid.eq.0) then\n         open(newunit=iu,file='sk_helm_history.dat',\n     $        status='unknown',position='append')\n         write(iu,*) istep,it,absres/max(sqrt(rho0),1.d-30),\n     $        absres,sqrt(rho0)\n         close(iu)\n      endif\n      end\n\n      subroutine sk_h_assemble(a,b,n)\n      include 'SIZE'\n      include 'TOTAL'\n      integer n\n      real a(*),b(*)\n      call col2(a,v1mask,n)\n      call col2(b,v2mask,n)\n      call dssum(a,lx1,ly1,lz1)\n      call dssum(b,lx1,ly1,lz1)\n      call col2(a,v1mask,n)\n      call col2(b,v2mask,n)\n      end\n\n      subroutine sk_h_action(a,b,p,q,h1,h2,n)\n      include 'SIZE'\n      include 'TOTAL'\n      integer n,nt\n      parameter(nt=lx1*ly1*lz1*lelv)\n      real a(*),b(*),p(*),q(*),h1(*),h2(*)\n      real sk_din(nt),sk_dout(nt)\n      save sk_din,sk_dout\n      call rzero(sk_din,n)\n      call ophx(a,b,sk_dout,p,q,sk_din,h1,h2)\n      call sk_h_assemble(a,b,n)\n      end\n\n      subroutine sk_continuity\nc     Audit reduced pressure-space continuity, not a corrective action.\nc     opdiv is already mass weighted; report normalized values.\n      include 'SIZE'\n      include 'TOTAL'\n      real dv(lx2,ly2,lz2,lelv)\n      save dv\n      integer mask_inside_p(lx2,ly2,lz2,lelv)\n      integer mask_cage_p(lx2,ly2,lz2,lelv)\n      common /physalis_masks_p/ mask_inside_p,mask_cage_p\n      integer stage23_active,stage23_freeze\n      integer stage23_interior_on,stage23_lift_on\n      common /stage23_ctl_i/ stage23_active,stage23_freeze,\n     $ stage23_interior_on,stage23_lift_on\n      integer i,j,e,iu\n      real rr,ww,s1,s2,s3,s4,mx,mm\n      if (istep.le.0) return\n      call opdiv(dv,vx,vy,vz)\n      s1=0\n      s2=0\n      s3=0\n      s4=0\n      mx=0\n      do e=1,nelv\n      do j=1,ly2\n      do i=1,lx2\n         if (mask_inside_p(i,j,1,e).eq.1) cycle\n         ww=bm2(i,j,1,e)\n         if (ww.le.0.d0) call exitt\n         rr=dv(i,j,1,e)/ww\n         s3=s3+ww*rr*rr\n         s4=s4+ww\n         if (stage23_lift_on.eq.1.and.\n     $       mask_cage_p(i,j,1,e).eq.1) cycle\n         s1=s1+ww*rr*rr\n         s2=s2+ww\n         mx=max(mx,abs(rr))\n      enddo\n      enddo\n      enddo\n      s1=glsum(s1,1)\n      s2=glsum(s2,1)\n      s3=glsum(s3,1)\n      s4=glsum(s4,1)\n      mx=glmax(mx,1)\n      if (nid.eq.0) then\n         open(newunit=iu,file='sk_continuity_history.dat',\n     $        status='unknown',position='append')\n         write(iu,*) istep,sqrt(s1/max(s2,1.d-30)),mx,\n     $       sqrt(s3/max(s4,1.d-30))\n         close(iu)\n      endif\n      return\n      end\n\n      subroutine sk_p_setup(h1,h2,h2inv,intype)\nc     Probe the real MPI-assembled Schur operator, not a fitted model.\nc     E selects pressure DOFs in eight elements touching the cut patch.\n      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKPRESS'\n      integer intype,nt,nt2,i,j,k,e,l,ge,ii,iu,idx\n      parameter(nt=lx2*ly2*lz2*lelv)\n      real h1(*),h2(*),h2inv(*),pin(nt),ap(nt)\n      real cnt(sk_pc),work(sk_pc),aa(sk_pc,sk_pc)\n      real asym,piv,pmin,dd\n      integer ids(8)\n      logical ready\n      save ready,pin,ap,aa\n      data ready/.false./\n      data ids/71,72,73,74,231,232,233,234/\n      if (ready) return\n      if (intype.ne.1.or.ifanls.or.lx2.ne.7) call exitt\n      nt2=lx2*ly2*lz2*nelv\n      sk_loc=0\n      cnt=0\n      pin(1:nt2)=1.d0\n      call stage23_pressure_project(pin)\n      do e=1,nelv\n         ge=lglel(e)\n         do k=1,8\n            if (ge.ne.ids(k)) cycle\n            do l=1,49\n               idx=l+49*(e-1)\n               ii=l+49*(k-1)\n               if (pin(idx).gt.0.5d0) then\n                  sk_loc(ii)=idx\n                  cnt(ii)=1.d0\n               endif\n            enddo\n         enddo\n      enddo\n      call gop(cnt,work,'+  ',sk_pc)\n      sk_pn=0\n      do i=1,sk_pc\n         if (cnt(i).eq.0.d0) cycle\n         if (cnt(i).ne.1.d0) call exitt\n         sk_pn=sk_pn+1\n         sk_slot(sk_pn)=i\n      enddo\n      if (sk_pn.lt.1) call exitt\n      aa=0\n      do j=1,sk_pn\n         call rzero(pin,nt2)\n         idx=sk_loc(sk_slot(j))\n         if (idx.gt.0) pin(idx)=1.d0\n         call cdabdtp(ap,pin,h1,h2,h2inv,intype)\n         call stage23_pressure_project(ap)\n         cnt=0\n         do i=1,sk_pn\n            idx=sk_loc(sk_slot(i))\n            if (idx.gt.0) cnt(i)=ap(idx)\n         enddo\n         call gop(cnt,work,'+  ',sk_pn)\n         aa(1:sk_pn,j)=cnt(1:sk_pn)\n      enddo\n      if (nid.eq.0) then\n         open(newunit=iu,file='sk_pressure_block.dat',\n     $        status='replace')\n         write(iu,*) sk_pn\n         write(iu,*) sk_slot(1:sk_pn)\n         do i=1,sk_pn\n            write(iu,*) aa(i,1:sk_pn)\n         enddo\n         close(iu)\n      endif\n      do i=1,sk_pn\n         dd=aa(i,i)\n         if (.not.ieee_is_finite(dd).or.dd.le.0.d0) then\n            if (nid.eq.0) write(6,*) 'SK FATAL pressure diagonal',\n     $          i,dd\n            call exitt\n         endif\n         sk_ps(i)=sqrt(dd)\n      enddo\n      do j=1,sk_pn\n      do i=1,sk_pn\n         aa(i,j)=aa(i,j)/sk_ps(i)/sk_ps(j)\n      enddo\n      enddo\n      asym=maxval(abs(aa-transpose(aa)))\n      if (nid.eq.0) write(6,*) 'SK PRESSURE block size/symmetry',\n     $                         sk_pn,asym\n      if (.not.ieee_is_finite(asym).or.asym.gt.1.d-9) then\n         if (nid.eq.0) write(6,*) 'SK FATAL Schur asymmetry'\n         call exitt\n      endif\n      sk_ch=0\n      pmin=1.d0\n      do i=1,sk_pn\n      do j=1,i\n         piv=0.5d0*(aa(i,j)+aa(j,i))\n         do k=1,j-1\n            piv=piv-sk_ch(i,k)*sk_ch(j,k)\n         enddo\n         if (i.eq.j) then\n            pmin=min(pmin,piv)\n            if (.not.ieee_is_finite(piv).or.piv.le.1.d-12) then\n               if (nid.eq.0) write(6,*) 'SK FATAL Schur pivot',\n     $             i,piv\n               call exitt\n            endif\n            sk_ch(i,i)=sqrt(piv)\n         else\n            sk_ch(i,j)=piv/sk_ch(j,j)\n         endif\n      enddo\n      enddo\n      if (nid.eq.0) then\n         write(6,*) 'SK PRESSURE BLOCK PASS',sk_pn,pmin,asym\n         open(newunit=iu,file='sk_pressure_setup.dat',\n     $        status='replace')\n         write(iu,*) sk_pn,pmin,asym\n         close(iu)\n      endif\n      ready=.true.\n      end\n\n      subroutine sk_p_solve(y,r,nt2)\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKPRESS'\n      integer nt2,i,j,idx\n      real y(*),r(*),b(sk_pc),wk(sk_pc)\n      b=0\n      do i=1,sk_pn\n         idx=sk_loc(sk_slot(i))\n         if (idx.gt.0) b(i)=r(idx)\n      enddo\n      call gop(b,wk,'+  ',sk_pn)\n      do i=1,sk_pn\n         b(i)=b(i)/sk_ps(i)\n      enddo\n      do i=1,sk_pn\n         do j=1,i-1\n            b(i)=b(i)-sk_ch(i,j)*b(j)\n         enddo\n         b(i)=b(i)/sk_ch(i,i)\n      enddo\n      do i=sk_pn,1,-1\n         do j=i+1,sk_pn\n            b(i)=b(i)-sk_ch(j,i)*b(j)\n         enddo\n         b(i)=b(i)/sk_ch(i,i)\n      enddo\n      call rzero(y,nt2)\n      do i=1,sk_pn\n         idx=sk_loc(sk_slot(i))\n         if (idx.gt.0) y(idx)=b(i)/sk_ps(i)\n      enddo\n      end\n\n      subroutine sk_p_action(ap,p,h1,h2,h2inv,intype)\n      include 'SIZE'\n      real ap(*),p(*),h1(*),h2(*),h2inv(*)\n      integer intype\n      call cdabdtp(ap,p,h1,h2,h2inv,intype)\n      call stage23_pressure_project(ap)\n      end\n\n      subroutine sk_p_prec(z,r,h1,h2,h2inv,intype,nt2)\nc     Balanced two-level preconditioner:\nc     C + (I-C A) B0 (I-A C), C=E (E^T A E)^-1 E^T.\nc     No change to the actual pressure equation or its RHS.\n      include 'SIZE'\n      include 'TOTAL'\n      integer intype,nt2,nt\n      parameter(nt=lx2*ly2*lz2*lelv)\n      real z(*),r(*),h1(*),h2(*),h2inv(*)\n      real y(nt),ay(nt),r2(nt),az(nt),cz(nt),wp(nt)\n      save y,ay,r2,az,cz,wp\n      call sk_p_solve(y,r,nt2)\n      call sk_p_action(ay,y,h1,h2,h2inv,intype)\n      call copy(r2,r,nt2)\n      call add2s2(r2,ay,-1.d0,nt2)\n      call stage23_pressure_project(r2)\n      call uzprec(z,r2,h1,h2,intype,wp)\n      call stage23_pressure_project(z)\n      call sk_p_action(az,z,h1,h2,h2inv,intype)\n      call sk_p_solve(cz,az,nt2)\n      call add2(z,y,nt2)\n      call add2s2(z,cz,-1.d0,nt2)\n      call stage23_pressure_project(z)\n      end\n\n      subroutine sk_pcg(rcg,h1,h2,h2inv,intype,iter)\nc     Same projected pressure equation with true-residual checks.\nc     Never accept a pressure step using only a recursive residual.\n      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n      include 'SIZE'\n      include 'TOTAL'\n      common /ctolpr/ divex\n      integer intype,iter,nt,nt2,sk_it,sk_ic,iu\n      parameter(nt=lx2*ly2*lz2*lelv)\n      real rcg(*),h1(*),h2(*),h2inv(*)\n      real rhs(nt),r(nt),p(nt),z(nt),x(nt),ap(nt)\n      save rhs,r,p,z,x,ap\n      real rho,rho_old,den,alpha,beta,div0,rnorm,tolp\n      real glsc2,glsc3\n      real*8 dnekclock,t0\n      logical restart,checked,ok\n      t0=dnekclock()\n      nt2=lx2*ly2*lz2*nelv\n      call chktcg2(tolps,rcg,sk_ic)\n      if (param(21).gt.0.and.tolps.gt.abs(param(21)))\n     $    tolps=abs(param(21))\n      tolp=tolps\n      call copy(rhs,rcg,nt2)\n      call rzero(x,nt2)\n      call phys_cage_lift_rhs(rhs,x,ap,h1,h2,h2inv,\n     $                       intype,nt2)\n      call stage23_pressure_project(rhs)\n      call rzero(x,nt2)\n      call copy(r,rhs,nt2)\n      call sk_p_setup(h1,h2,h2inv,intype)\n      call rzero(p,nt2)\n      rho_old=1.d0\n      ok=.false.\n      do sk_it=0,1200\n         restart=sk_it.eq.0.or.mod(sk_it,50).eq.0\n         checked=restart\n         if (sk_it.gt.0.and.restart) then\n            call sk_p_action(ap,x,h1,h2,h2inv,intype)\n            call copy(r,rhs,nt2)\n            call add2s2(r,ap,-1.d0,nt2)\n            call stage23_pressure_project(r)\n         endif\n   20    continue\n         rnorm=sqrt(glsc3(r,r,bm2inv,nt2)/volvm2)\n         if (.not.ieee_is_finite(rnorm)) exit\n         if (sk_it.eq.0) then\n            div0=rnorm\n            if (param(21).lt.0) tolp=abs(param(21))*div0\n         endif\n         if (rnorm.le.tolp) then\n            if (.not.checked) then\n               call sk_p_action(ap,x,h1,h2,h2inv,intype)\n               call copy(r,rhs,nt2)\n               call add2s2(r,ap,-1.d0,nt2)\n               call stage23_pressure_project(r)\n               checked=.true.\n               restart=.true.\n               goto 20\n            endif\n            ok=.true.\n            exit\n         endif\n         if (sk_it.eq.1200) exit\n         call sk_p_prec(z,r,h1,h2,h2inv,intype,nt2)\n         rho=glsc2(r,z,nt2)\n         if (.not.ieee_is_finite(rho).or.rho.le.0.d0) exit\n         beta=0.d0\n         if (.not.restart) beta=rho/rho_old\n         call cmult(p,beta,nt2)\n         call add2(p,z,nt2)\n         call stage23_pressure_project(p)\n         call sk_p_action(ap,p,h1,h2,h2inv,intype)\n         den=glsc2(p,ap,nt2)\n         if (.not.ieee_is_finite(den).or.den.le.0.d0) exit\n         alpha=rho/den\n         if (.not.ieee_is_finite(alpha)) exit\n         call add2s2(x,p,alpha,nt2)\n         call add2s2(r,ap,-alpha,nt2)\n         call stage23_pressure_project(x)\n         call stage23_pressure_project(r)\n         rho_old=rho\n      enddo\n      if (nid.eq.0) then\n         open(newunit=iu,file='sk_pressure_history.dat',\n     $        status='unknown',position='append')\n         write(iu,*) istep,sk_it,rnorm,div0,tolp,\n     $               dnekclock()-t0\n         close(iu)\n      endif\n      if (.not.ok) then\n         if (nid.eq.0) write(6,*) 'SK FATAL pressure PCG',\n     $       istep,sk_it,rnorm,tolp\n         call exitt\n      endif\n      iter=sk_it\n      divex=rnorm\n      call copy(rcg,x,nt2)\n      call stage23_pressure_project(rcg)\n      if (nid.eq.0) write(6,9999) istep,'  U-Press std. ',\n     $       iter,divex,div0,tolp,dnekclock()-t0\n 9999 format(i11,a,i7,1p4e13.4)\n      end\n"

SK_PRESS_INCLUDE='      integer sk_pc\n      parameter (sk_pc=392)\n      integer sk_pn,sk_slot(sk_pc),sk_loc(sk_pc)\n      real sk_ch(sk_pc,sk_pc),sk_ps(sk_pc)\n      common /sk_pint/ sk_pn,sk_slot,sk_loc\n      common /sk_preal/ sk_ch,sk_ps\n'

def replace_subroutine(s,name,fn):
    m=re.search(r"(?im)^ *subroutine "+re.escape(name)+r"\b.*",s)
    req(m is not None,"missing routine "+name)
    e=re.search(r"(?im)^ *end *$",s[m.start():])
    req(e is not None,"missing end "+name)
    end=m.start()+e.end()
    return s[:m.start()]+fn(s[m.start():end])+s[end:]

def patch_sources(case,pressure_lift):
    usr=case/"set.usr"
    s=usr.read_text()
    s=once(s,"         if (mask_cage_u(i,j,k,e).eq.1 .or.\n     $       mask_inside_u(i,j,k,e).eq.1) then\n            tmp1",
             "         if (mask_cage_u(i,j,k,e).eq.1) then\n            tmp1")
    if not pressure_lift:
        s=once(s,"      stage23_lift_on = 1","      stage23_lift_on = 0")
    s=once(s,"      if (es_detail) call sp_quadrature_audit",
        "      if (max(es_mn,es_mt).gt.1.d-8) then\n"
        "         if (nid.eq.0) write(6,*) 'SK FATAL trace',\n"
        "     $       istep,es_phase,es_mn,es_mt\n"
        "         call exitt\n"
        "      endif\n"
        "      if (es_detail) call sp_quadrature_audit")
    # PFREE is a deliberate alternate pressure space, not a failure
    # of the original legacy initialization guard.
    s=once(s,"      if (stage23_lift_on.ne.1) then",
           "      if (stage23_lift_on.ne.0.and.\n     $    stage23_lift_on.ne.1) then")
    s=once(s,"     $    stage23_interior_on.ne.1 .or.\n     $    stage23_lift_on.ne.1) then",
           "     $    stage23_interior_on.ne.1 .or.\n     $    (stage23_lift_on.ne.0.and.\n     $     stage23_lift_on.ne.1)) then")
    def mask_fix(b):
        start=b.index("      do zbj_e=1,nelv")
        end=b.rindex("      return")
        return b[:start]+"      call stage23_pressure_project(v)\n"+b[end:]
    s=replace_subroutine(s,"physalis_zero_cage_m2",mask_fix)
    def audit_mask(b):
        b=once(b,"      integer mask_inside_p(lx2,ly2,lz2,lelv)",
            "      integer stage23_active,stage23_freeze\n"
            "      integer stage23_interior_on,stage23_lift_on\n"
            "      common /stage23_ctl_i/ stage23_active,stage23_freeze,\n"
            "     $ stage23_interior_on,stage23_lift_on\n"
            "      integer mask_inside_p(lx2,ly2,lz2,lelv)")
        old=("         if (mask_inside_p(i,j,k,e).eq.1 .or.\n"
             "     $       mask_cage_p(i,j,k,e).eq.1) then")
        new=("         if (mask_inside_p(i,j,k,e).eq.1 .or.\n"
             "     $       (stage23_lift_on.eq.1.and.\n"
             "     $        mask_cage_p(i,j,k,e).eq.1)) then")
        req(b.count(old)==2,"operator audit mask anchors")
        return b.replace(old,new)
    s=replace_subroutine(s,"stage23_operator_audit",audit_mask)
    # Lift-only diagnostics have no defined pre-lift norm for PFREE.
    s=once(s,"      call stage35bq_lift_post(rhs)",
           "      if (stage23_lift_on.eq.1)\n     $    call stage35bq_lift_post(rhs)")
    # Retain all original coefficient values; abort, never clip, if
    # feedback exceeds 4x the actual 9F startup raw/committed envelope.
    s=once(s,"      sf_global=iglsum(sf_bad,1)",
           "      if (maxval(abs(s35pr8(1:3))).gt.2.d5.or.\n"
           "     $    maxval(abs(s35fr8(1:3))).gt.2.d5.or.\n"
           "     $    maxval(abs(s35p8(1:3))).gt.2.d3.or.\n"
           "     $    maxval(abs(s35f8(1:3))).gt.2.d3) then\n"
           "         sf_bad=1\n"
           "         if (nid.eq.0) write(6,*)\n"
           "     $    'SK FATAL coefficient envelope',istep,\n"
           "     $    maxval(abs(s35pr8(1:3))),\n"
           "     $    maxval(abs(s35fr8(1:3))),\n"
           "     $    maxval(abs(s35p8(1:3))),\n"
           "     $    maxval(abs(s35f8(1:3)))\n"
           "      endif\n"
           "      sf_global=iglsum(sf_bad,1)")
    usr.write_text(s+"\n"+FORTRAN)
    (case/"SKSPACE").write_text(SK_INCLUDE)
    (case/"SKPRESS").write_text(SK_PRESS_INCLUDE)
    co=case/"ACTIVE_CORE_BK/core"
    px=co/"planx.f"; s=px.read_text()
    s=once(s,"         call ophinv  (dv1,dv2,dv3,resv1,resv2,resv3,h1,h2,tolhv,nmxv)",
             "         call sk_helm(dv1,dv2,dv3,resv1,resv2,resv3,\n     $                h1,h2,tolhv,nmxv)")
    s=once(s,"      CALL BCDIRVC (VX,VY,VZ,v1mask,v2mask,v3mask)",
             "      CALL BCDIRVC (VX,VY,VZ,v1mask,v2mask,v3mask)\n      call sk_affine(vx,vy)")
    s=once(s,"         call incomprn(vx,vy,vz,pr)","         call incomprn(vx,vy,vz,pr)\n         call sk_continuity")
    px.write_text(s)
    na=co/"navier1.f";s=na.read_text()
    s=once(s,"         if (mask_inside_u(zbi_i,zbi_j,zbi_k,zbi_e).ne.1\n     $       .and.\n     $       mask_cage_u(zbi_i,zbi_j,zbi_k,zbi_e).ne.1)",
             "         if (mask_cage_u(zbi_i,zbi_j,zbi_k,zbi_e).ne.1)")
    s=once(s,"c     Only the actual once-per-step correction prints diagnostics.",
             "      call sk_project(zbi_u1,zbi_u2)\n\nc     Only the actual once-per-step correction prints diagnostics.")
    def patch_uzawa(b):
        return once(b,"      etime1 = dnekclock()\n",
            "      if (istep.gt.0.and.intype.eq.1) then\n"
            "         call sk_pcg(rcg,h1,h2,h2inv,intype,iter)\n"
            "         return\n"
            "      endif\n"
            "      etime1 = dnekclock()\n")
    s=replace_subroutine(s,"uzawa",patch_uzawa)
    na.write_text(s)


def sl_geometry(cage):
    """Reconstruct the actual dimensionless local pressure Schur block.
    Uniform affine elements, axisymmetric collocated mass/derivatives.
    Outer patch-face mass includes adjacent elements outside the block.
    Fortran pressure slot ordering: axial index first, radial second.
    """
    g=(gll(8)+1)/2
    j=(np.r_[-1.,roots_jacobi(7,1,2)[0],1.]+1)/2
    z=np.r_[g-2,g[1:]-1,g[1:],g[1:]+1]
    r=np.r_[j,1+g[1:]]
    nr=len(r);nz=len(z);nd=2*nr*nz
    x,w=leggauss(20);x=(x+1)/2;w=w/2
    wg=w@BarycentricInterpolator(g,np.eye(9),axis=0)(x)
    wj=(w*x)@BarycentricInterpolator(j,np.eye(9),axis=0)(x)
    wz=np.zeros(nz);wr=np.zeros(nr)
    for i in range(4):wz[8*i:8*i+9]+=wg
    wz[0]+=wg[-1];wz[-1]+=wg[0]
    wr[:9]+=wj;wr[8:]+=wg*(1+g);wr[-1]+=2*wg[0]
    mass=np.repeat(np.outer(wz,wr).ravel(),2)
    req(np.min(mass)>0,"positive assembled mass")
    B=np.zeros((392,nd))
    p,pw=leggauss(7);p=(p+1)/2;pw=pw/2
    pj,pjw=roots_jacobi(7,0,1);pj=(pj+1)/2;pjw=pjw/4
    coords=[]
    for ir in range(2):
      for iz in range(4):
        X=BarycentricInterpolator(g,np.eye(9),axis=0)
        Y=BarycentricInterpolator(j if ir==0 else g,np.eye(9),axis=0)
        rq=pj if ir==0 else p
        rw=pjw if ir==0 else pw*(ir+rq)
        zq=np.tile(p,7);rrq=np.repeat(rq,7);rr=ir+rrq
        wt=np.tile(pw,7)*np.repeat(rw,7)
        E=tensor(X(zq),Y(rrq))
        Dz=tensor(X.derivative(zq),Y(rrq))
        Dr=tensor(X(zq),Y.derivative(rrq))
        ids=(np.arange(iz*8,iz*8+9)[:,None]*nr+
             np.arange(ir*8,ir*8+9)).ravel()
        rows=np.arange((ir*4+iz)*49,(ir*4+iz+1)*49)
        B[np.ix_(rows,2*ids)]=wt[:,None]*Dz
        B[np.ix_(rows,2*ids+1)]=wt[:,None]*(Dr+E/rr[:,None])
        coords.extend(zip(zq+iz-2,rr))
    coords=np.array(coords)
    cutids=(np.arange(8,25)[:,None]*nr+np.arange(9)).ravel()
    cut=(2*cutids[:,None]+np.arange(2)).ravel()
    D=1/mass
    D[1::2][np.tile(r==0,nz)]=0
    D[cut]=0
    inside=np.linalg.norm(coords,axis=1)<1
    pcage=np.zeros(392,bool)
    for e in range(8):
        a=inside[49*e:49*(e+1)].reshape(7,7)
        cross=np.zeros_like(a)
        cross[1:,:]|=a[1:,:]!=a[:-1,:]
        cross[:-1,:]|=a[1:,:]!=a[:-1,:]
        cross[:,1:]|=a[:,1:]!=a[:,:-1]
        cross[:,:-1]|=a[:,1:]!=a[:,:-1]
        pcage[49*e:49*(e+1)]=(cross&a).ravel()
    req(inside.sum()==68 and pcage.sum()==12,"actual pressure geometry")
    req(np.all(inside[pcage]),"pressure cage must be interior")
    req(cage.sum()==23,"actual velocity cage")
    return dict(B=B,D=D,mass=mass,cut=cut,coords=coords,inside=inside,pcage=pcage)

def sl_schur(model,Z):
    B=model["B"];D=model["D"];cut=model["cut"];mass=model["mass"]
    G=Z@la.solve(Z.T@(mass[cut,None]*Z),Z.T,assume_a='pos')
    return (B*D)@B.T+B[:,cut]@G@B[:,cut].T

def sl_scale(S):
    req(np.all(np.diag(S)>0),"positive Schur diagonal")
    d=np.sqrt(np.diag(S))
    return S/d[:,None]/d[None,:]

def sl_spectrum(S):
    C=sl_scale(S);eig=la.eigvalsh((C+C.T)*.5)
    return dict(size=len(eig),scaled_min=float(eig[0]),scaled_max=float(eig[-1]),
      scaled_condition=float(eig[-1]/eig[0]) if eig[0]>0 else None,
      scaled_symmetry_error=float(np.max(abs(C-C.T))))

def sl_pressure_basis(model,degree):
    """E=[unmodified exterior coordinates, smooth interior modes].
    Each interior column is supported in ONE cut element and vanishes
    on exterior and hard analytical pressure-cage coordinates.
    Euclidean orthonormality is required for symmetric projected PCG.
    """
    inside=model["inside"];pcage=model["pcage"];coords=model["coords"]
    ext=np.flatnonzero(~inside)
    cols=[]
    if degree>=0:
        req(degree==2,"only total degree 2 tested")
        for e in (1,2):
            ids=np.arange(e*49,(e+1)*49)
            ids=ids[inside[ids]&~pcage[ids]]
            z,r=coords[ids].T
            L=np.stack([(2*(z-(e-2))-1)**i*(2*r-1)**j
                 for i in range(degree+1) for j in range(degree+1-i)],axis=1)
            Q,R=la.qr(L,mode='economic')
            req(np.min(abs(np.diag(R)))>1e-10,"interior pressure modal rank")
            U=np.zeros((392,Q.shape[1]));U[ids]=Q;cols.append(U)
    Q=np.column_stack(cols) if cols else np.zeros((392,0))
    E=np.column_stack([np.eye(392)[:,ext],Q])
    req(np.max(abs(E.T@E-np.eye(E.shape[1])))<1e-12,"pressure basis orthonormality")
    req(np.max(abs(E[pcage]))<1e-14,"pressure cage not homogeneous")
    req(len(ext)==324 and Q.shape[1] in (0,12),"pressure basis dimension")
    return E,Q,ext

def sl_read_block(path):
    with Path(path).open() as f:
        n=int(f.readline());slots=np.fromstring(f.readline(),sep=" ",dtype=int)
        S=np.loadtxt(f,ndmin=2)
    req(len(slots)==n and S.shape==(n,n),"Schur block shape")
    return slots,S

def sl_read_velocity_space(path,cage):
    with Path(path).open() as f:
        dim=int(f.readline());z=np.fromstring(f.readline(),sep=" ")
        r=np.fromstring(f.readline(),sep=" ")
        ca=np.fromstring(f.readline(),sep=" ",dtype=int)
        fixed=np.fromstring(f.readline(),sep=" ",dtype=int)
        Z=np.vstack([np.fromstring(f.readline(),sep=" ") for _ in range(dim)]).T
    z0,r0=nodes(8)
    req(np.max(abs(z-z0))<1e-12 and np.max(abs(r-r0))<1e-12
        and np.array_equal(ca,cage) and Z.shape==(306,dim),
        "actual V3 velocity basis geometry")
    return Z

def sl_verify_v3(v3,model,cage):
    verify(v3/"sk_audit.json",V3_AUDIT)
    audit=json.loads((v3/"sk_audit.json").read_text())
    req(audit["cases"]["P8_TRACE"]["completed"] and
        audit["cases"]["P8_TRACE_PFREE"]["completed"],"V3 reference completion")
    records={}
    for c,h in V3_BLOCKS.items():
        verify(v3/c/"sk_pressure_block.dat",h)
        verify(v3/c/"sk_space.dat",V3_SPACES[c])
        slots,A=sl_read_block(v3/c/"sk_pressure_block.dat")
        req(np.array_equal(slots,np.flatnonzero(~model["inside"])+1),"V3 pressure slots")
        Z=sl_read_velocity_space(v3/c/"sk_space.dat",cage)
        R=sl_schur(model,Z)[np.ix_(slots-1,slots-1)]
        x,y=sl_scale(R),sl_scale(A)
        err=float(np.max(abs(x-y)))
        req(err<1e-10,"actual V3 Schur reconstruction mismatch "+c)
        records[c]=dict(scaled_max_abs_error=err,
          relative_frobenius_error=float(la.norm(x-y)/la.norm(y)),
          actual=sl_spectrum(A),reconstructed=sl_spectrum(R))
    return records

def sl_candidate(model,cage,opt,actual):
    moments=opt["wall_moments"];degree=opt["pressure_degree"]
    z,r,X,Z,L,fix,report=space(cage,moments)
    E,Q,ext=sl_pressure_basis(model,degree)
    S=sl_schur(model,Z)
    C=E.T@S@E
    spec=sl_spectrum(C)
    req(spec["scaled_min"]>0 and spec["scaled_condition"]<2000,
        "candidate local Schur conditioning screen")
    report.update(schur=spec,pressure_mode_count=Q.shape[1],
                  wall_divergence_moment_count=moments)
    report["algebra"]=test_space(cage,moments,actual)
    v,t=actual;W=model["mass"][model["cut"]]
    G=Z@la.solve(Z.T@(W[:,None]*Z),Z.T,assume_a='pos')
    P=G*W[None,:];base=L@t;new=base+P@(v-base)
    q,w,V,J=wall_ops(8,256)
    div=(J@new)/A
    modal=(2*np.arange(4)+1)/2*(legvander(q,3).T@(w*div))
    report["frozen_actual_mass_projection"]={
      "wall_max":float(np.max(abs(V@new))),
      "wall_div_rms":float(np.sqrt(np.dot(w,div*div)/sum(w))),
      "first_four_divergence_Legendre_coefficients":modal.tolist(),
      "max_velocity_change":float(np.max(abs(new-v))),
      "scope":"kinematic projection of existing field, not a CFD prediction"}
    # Every pressure basis vector must obey the proposed mask exactly.
    req(np.max(abs(E[model["pcage"]]))<1e-14,"pressure cage projection")
    return report,Q,sl_scale(C)

def sl_write_basis(case,model,Q,C):
    with (case/"sl_pressure_basis.dat").open("w") as f:
        f.write(str(Q.shape[1])+"\n")
        f.write(" ".join(str(int(v)) for v in model["inside"])+"\n")
        f.write(" ".join(str(int(v)) for v in model["pcage"])+"\n")
        for c in Q.T:f.write(" ".join("%.17e"%v for v in c)+"\n")
    with (case/"sl_expected_schur.dat").open("w") as f:
        f.write(str(len(C))+"\n");np.savetxt(f,C,fmt="%.17e")

SL_INCLUDE='      integer sl_cap,sl_maxm\n      parameter(sl_cap=392,sl_maxm=12)\n      integer sl_nm,sl_ne,sl_loc(sl_cap),sl_ext(sl_cap)\n      integer sl_inside(sl_cap),sl_cage(sl_cap)\n      real sl_q(sl_cap,sl_maxm)\n      common /sl_pint/ sl_nm,sl_ne,sl_loc,sl_ext,\n     $                 sl_inside,sl_cage\n      common /sl_preal/ sl_q\n'
SL_FORTRAN="\n      subroutine sl_p_basis_setup\nc     Actual pressure geometry; the modal basis is element-local.\nc     No added pressure DOF at the original analytical cage.\n      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SLPRESS'\n      integer mask_inside_p(lx2,ly2,lz2,lelv)\n      integer mask_cage_p(lx2,ly2,lz2,lelv)\n      common /physalis_masks_p/ mask_inside_p,mask_cage_p\n      integer ids(8),e,k,i,j,l,idx,slot,ge,iel,iu,ios\n      integer bad,owner,owner2\n      real cnt(sl_cap),work(sl_cap),gram(sl_maxm,sl_maxm)\n      logical ready\n      save ready\n      data ready/.false./\n      data ids/71,72,73,74,231,232,233,234/\n      if (ready) return\n      if (lx2.ne.7.or.ly2.ne.7.or.lz2.ne.1) call exitt\n      open(newunit=iu,file='sl_pressure_basis.dat',\n     $     status='old',iostat=ios)\n      if (ios.ne.0) call exitt\n      read(iu,*) sl_nm\n      if (sl_nm.ne.0.and.sl_nm.ne.12) call exitt\n      read(iu,*) sl_inside\n      read(iu,*) sl_cage\n      sl_q=0.d0\n      do j=1,sl_nm\n         read(iu,*) sl_q(:,j)\n      enddo\n      close(iu)\n      bad=0\n      if (sum(sl_inside).ne.68.or.sum(sl_cage).ne.12) bad=1\n      if (any(sl_inside.lt.0).or.any(sl_inside.gt.1)) bad=1\n      if (any(sl_cage.lt.0).or.any(sl_cage.gt.1)) bad=1\n      if (any(sl_cage.gt.sl_inside)) bad=1\n      sl_ne=0\n      sl_ext=0\n      do i=1,sl_cap\n         if (sl_inside(i).eq.0) then\n            sl_ne=sl_ne+1\n            sl_ext(sl_ne)=i\n         endif\n         if (sl_inside(i).eq.0.or.sl_cage(i).eq.1) then\n            if (maxval(abs(sl_q(i,:))).gt.1.d-13) bad=1\n         endif\n      enddo\n      if (sl_ne.ne.324) bad=1\n      if (.not.all(ieee_is_finite(sl_q))) bad=1\n      if (sl_nm.gt.0) then\n         gram=matmul(transpose(sl_q),sl_q)\n         do j=1,sl_nm\n            gram(j,j)=gram(j,j)-1.d0\n            owner=0\n            do i=1,sl_cap\n               if (abs(sl_q(i,j)).lt.1.d-13) cycle\n               owner2=(i-1)/49+1\n               if (owner.eq.0) owner=owner2\n               if (owner2.ne.owner) bad=1\n            enddo\n            if (owner.ne.2.and.owner.ne.3) bad=1\n         enddo\n         if (maxval(abs(gram)).gt.1.d-11) bad=1\n      endif\nc     Pressure DOFs are discontinuous. Each slot has exactly one owner.\n      sl_loc=0\n      cnt=0.d0\n      do e=1,nelv\n         ge=lglel(e)\n         iel=0\n         do k=1,8\n            if (ge.eq.ids(k)) iel=k\n         enddo\n         do j=1,ly2\n         do i=1,lx2\n            l=i+lx2*(j-1)\n            idx=l+49*(e-1)\n            if (iel.eq.0) then\n               if (mask_inside_p(i,j,1,e).ne.0.or.\n     $             mask_cage_p(i,j,1,e).ne.0) bad=1\n            else\n               slot=l+49*(iel-1)\n               sl_loc(slot)=idx\n               cnt(slot)=cnt(slot)+1.d0\n               if (mask_inside_p(i,j,1,e).ne.sl_inside(slot))\n     $             bad=1\n               if (mask_cage_p(i,j,1,e).ne.sl_cage(slot))\n     $             bad=1\n            endif\n         enddo\n         enddo\n      enddo\n      call gop(cnt,work,'+  ',sl_cap)\n      if (maxval(abs(cnt-1.d0)).gt.1.d-12) bad=1\n      if (iglsum(bad,1).ne.0) then\n         if (nid.eq.0) write(6,*) 'SL FATAL pressure basis/masks'\n         call exitt\n      endif\n      if (nid.eq.0) write(6,*) 'SL PRESSURE SPACE PASS',\n     $                         sl_ne,sl_nm\n      ready=.true.\n      end\n\n      subroutine sl_p_project(v)\nc     Euclidean orthogonal pressure projector P=E E^T.\nc     Exterior pressure coordinates untouched. Cage coordinates zero.\nc     Each modal column is wholly within a single discontinuous\nc     pressure element, so no MPI reduction is needed per projection.\n      include 'SIZE'\n      include 'SLPRESS'\n      real v(*),b(sl_cap),coef(sl_maxm),y(sl_cap)\n      integer i,idx\n      call sl_p_basis_setup\n      b=0.d0\n      do i=1,sl_cap\n         idx=sl_loc(i)\n         if (idx.le.0.or.sl_inside(i).eq.0) cycle\n         b(i)=v(idx)\n         v(idx)=0.d0\n      enddo\n      if (sl_nm.gt.0) then\n         coef=matmul(transpose(sl_q),b)\n         y=matmul(sl_q,coef)\n         do i=1,sl_cap\n            idx=sl_loc(i)\n            if (idx.le.0.or.sl_inside(i).eq.0) cycle\n            v(idx)=y(i)\n         enddo\n      endif\n      end\n\n      subroutine sl_p_gather(b,v)\nc     E^T times the actual distributed pressure vector.\n      include 'SIZE'\n      include 'SLPRESS'\n      real b(sl_cap),v(*),work(sl_cap),local(sl_cap)\n      integer i,idx\n      local=0.d0\n      do i=1,sl_cap\n         idx=sl_loc(i)\n         if (idx.gt.0) local(i)=v(idx)\n      enddo\n      b=0.d0\n      do i=1,sl_ne\n         b(i)=local(sl_ext(i))\n      enddo\n      if (sl_nm.gt.0) b(sl_ne+1:sl_ne+sl_nm)=\n     $    matmul(transpose(sl_q(:,1:sl_nm)),local)\n      call gop(b,work,'+  ',sl_ne+sl_nm)\n      end\n\n      subroutine sl_p_scatter(v,b,n)\nc     E times reduced coordinates; zero outside local preconditioner\nc     support. Used only for Schur probes and preconditioner actions.\n      include 'SIZE'\n      include 'SLPRESS'\n      integer n,i,idx\n      real v(*),b(sl_cap),y(sl_cap)\n      call rzero(v,n)\n      do i=1,sl_ne\n         idx=sl_loc(sl_ext(i))\n         if (idx.gt.0) v(idx)=b(i)\n      enddo\n      if (sl_nm.gt.0) then\n         y=matmul(sl_q(:,1:sl_nm),b(sl_ne+1:sl_ne+sl_nm))\n         do i=1,sl_cap\n            idx=sl_loc(i)\n            if (idx.gt.0.and.sl_inside(i).eq.1) v(idx)=y(i)\n         enddo\n      endif\n      end\n"
SL_CONT="      subroutine sk_continuity\nc     Distinguish P*B*u (active pressure residual) from raw B*u\nc     at physical exterior pressure nodes. opdiv is mass weighted.\n      include 'SIZE'\n      include 'TOTAL'\n      real dv(lx2,ly2,lz2,lelv),rp(lx2,ly2,lz2,lelv)\n      save dv,rp\n      integer mask_inside_p(lx2,ly2,lz2,lelv)\n      integer mask_cage_p(lx2,ly2,lz2,lelv)\n      common /physalis_masks_p/ mask_inside_p,mask_cage_p\n      integer i,j,e,iu,ge,nt2\n      real s(10),wk(10),ww,rr,ar,mx,mxc\n      if (istep.le.0) return\n      nt2=lx2*ly2*lz2*nelv\n      call opdiv(dv,vx,vy,vz)\n      call copy(rp,dv,nt2)\n      call stage23_pressure_project(rp)\n      s=0.d0\n      mx=0.d0\n      mxc=0.d0\n      do e=1,nelv\n      ge=lglel(e)\n      do j=1,ly2\n      do i=1,lx2\n         ww=bm2(i,j,1,e)\n         if (ww.le.0.d0) call exitt\n         rr=dv(i,j,1,e)/ww\n         ar=rp(i,j,1,e)/ww\n         s(1)=s(1)+ww*ar*ar\n         s(2)=s(2)+ww\n         mx=max(mx,abs(ar))\n         if (mask_inside_p(i,j,1,e).eq.0) then\n            s(3)=s(3)+ww*rr*rr\n            s(4)=s(4)+ww\n         endif\n         if (ge.ne.72.and.ge.ne.73) cycle\n         if (mask_inside_p(i,j,1,e).eq.0) then\n            s(5)=s(5)+ww*rr*rr\n            s(6)=s(6)+ww\n            mxc=max(mxc,abs(rr))\n         else\n            s(7)=s(7)+ww*rr*rr\n            s(8)=s(8)+ww\n            s(9)=s(9)+ww*ar*ar\n         endif\n         s(10)=s(10)+ww*ar*ar\n      enddo\n      enddo\n      enddo\n      call gop(s,wk,'+  ',10)\n      mx=glmax(mx,1)\n      mxc=glmax(mxc,1)\n      if (nid.eq.0) then\n         open(newunit=iu,file='sk_continuity_history.dat',\n     $        status='unknown',position='append')\n         write(iu,*) istep,sqrt(s(1)/max(s(2),1.d-30)),mx,\n     $       sqrt(s(3)/max(s(4),1.d-30))\n         close(iu)\n         open(newunit=iu,file='sl_local_continuity.dat',\n     $        status='unknown',position='append')\n         write(iu,*) istep,sqrt(s(5)/max(s(6),1.d-30)),mxc,\n     $       sqrt(s(7)/max(s(8),1.d-30)),\n     $       sqrt(s(9)/max(s(8),1.d-30)),\n     $       sqrt(s(10)/max(s(6)+s(8),1.d-30))\n         close(iu)\n      endif\n      return\n      end"
SL_SOLVE="      subroutine sk_p_solve(y,r,nt2)\n      include 'SIZE'\n      include 'TOTAL'\n      include 'SKPRESS'\n      integer nt2,i,j\n      real y(*),r(*),b(sk_pc)\n      call sl_p_gather(b,r)\n      do i=1,sk_pn\n         b(i)=b(i)/sk_ps(i)\n      enddo\n      do i=1,sk_pn\n         do j=1,i-1\n            b(i)=b(i)-sk_ch(i,j)*b(j)\n         enddo\n         b(i)=b(i)/sk_ch(i,i)\n      enddo\n      do i=sk_pn,1,-1\n         do j=i+1,sk_pn\n            b(i)=b(i)-sk_ch(j,i)*b(j)\n         enddo\n         b(i)=b(i)/sk_ch(i,i)\n      enddo\n      do i=1,sk_pn\n         b(i)=b(i)/sk_ps(i)\n      enddo\n      call sl_p_scatter(y,b,nt2)\n      end"

def sl_patch_sources(case):
    path=case/"set.usr"
    s=path.read_text()
    # Preserve stage-0 initialization and the original affine pressure lift.
    # From step 1 onward use the SAME pressure subspace for all solver vectors.
    def pressure_project(b):
        return once(b,"      if (phys_uzawa_dirich_on.eq.0) return",
            "      if (phys_uzawa_dirich_on.eq.0) return\n"
            "      if (istep.gt.0) then\n"
            "         call sl_p_project(v)\n"
            "         return\n"
            "      endif")
    s=replace_subroutine(s,"stage23_pressure_project",pressure_project)
    # The old diagnostic used the geometric interior indicator as the
    # removed vector. Remove its active modal component first.
    def op_audit(b):
        return once(b,"      call cdabdtp(ain,pin,h1,h2,h2inv,intype)",
            "      call copy(ptmp,pin,ntot2)\n"
            "      call stage23_pressure_project(ptmp)\n"
            "      call add2s2(pin,ptmp,-1.d0,ntot2)\n"
            "      call cdabdtp(ain,pin,h1,h2,h2inv,intype)")
    s=replace_subroutine(s,"stage23_operator_audit",op_audit)
    def p_setup(b):
        b=once(b,"      include 'SKPRESS'",
               "      include 'SKPRESS'\n      include 'SLPRESS'")
        b=once(b,"      real asym,piv,pmin,dd",
               "      real asym,piv,pmin,dd,err\n"
               "      real expected(sk_pc,sk_pc)\n      integer nexp")
        start=b.index("      sk_loc=0\n")
        end=b.index("      if (nid.eq.0) then\n",start)
        b=b[:start]+"""      call sl_p_basis_setup
      sk_pn=sl_ne+sl_nm
      sk_slot=0
      sk_slot(1:sl_ne)=sl_ext(1:sl_ne)
      do i=1,sl_nm
         sk_slot(sl_ne+i)=-i
      enddo
      aa=0
      do j=1,sk_pn
         cnt=0.d0
         cnt(j)=1.d0
         call sl_p_scatter(pin,cnt,nt2)
         call cdabdtp(ap,pin,h1,h2,h2inv,intype)
         call stage23_pressure_project(ap)
         call sl_p_gather(cnt,ap)
         aa(1:sk_pn,j)=cnt(1:sk_pn)
      enddo
"""+b[end:]
        b=once(b,"      sk_ch=0\n",
"""c     Compare the actual MPI-probed scaled block with the independently
c     reconstructed matrix for precisely this velocity/pressure space.
      open(newunit=iu,file='sl_expected_schur.dat',status='old')
      read(iu,*) nexp
      if (nexp.ne.sk_pn) call exitt
      expected=0.d0
      do i=1,sk_pn
         read(iu,*) expected(i,1:sk_pn)
      enddo
      close(iu)
      err=maxval(abs(aa(1:sk_pn,1:sk_pn)-
     $               expected(1:sk_pn,1:sk_pn)))
      if (nid.eq.0) then
         write(6,*) 'SL SCHUR MODEL CHECK',sk_pn,err
         open(newunit=iu,file='sl_schur_compare.dat',
     $        status='replace')
         write(iu,*) sk_pn,err
         close(iu)
      endif
      if (.not.ieee_is_finite(err).or.err.gt.1.d-8) then
         if (nid.eq.0) write(6,*) 'SL FATAL Schur model mismatch'
         call exitt
      endif
      sk_ch=0
""")
        return b
    s=replace_subroutine(s,"sk_p_setup",p_setup)
    s=replace_subroutine(s,"sk_p_solve",lambda b:SL_SOLVE)
    s=replace_subroutine(s,"sk_continuity",lambda b:SL_CONT)
    path.write_text(s+"\n"+SL_FORTRAN)
    (case/"SLPRESS").write_text(SL_INCLUDE)


def prepare(previous,out,v3):
    previous=previous.resolve();out=out.resolve();v3=v3.resolve()
    req(not out.exists(),"new output directory required")
    for base in (previous,v3):
        req(base!=out and base not in out.parents and out not in base.parents,
            "choose independent output directory")
    verify(previous/"sf_audit.json",PRIOR_AUDIT)
    src=previous/"P8_GRAD_FULL"
    verify(src/"QH_INPUT_SHA256.txt",PRIOR_MANIFEST)
    req((src/"QH_COMPLETE").read_text().strip()=="40000 16","9F completion")
    files=manifest(src/"QH_INPUT_SHA256.txt")
    for rel,h in files.items():verify(src/rel,h)
    cfg0=json.loads((src/"sf_config.json").read_text())
    req(cfg0["steps"]==40000 and cfg0["ranks"]==16 and cfg0["order"]==8
        and cfg0["dt"]==2e-5 and cfg0["quadrature"]==16,"9F configuration")
    report=json.loads((previous/"sf_audit.json").read_text())["cases"]["P8_GRAD_FULL"]
    req(report["completed"] and report["implementation_checks_pass"],"9F reference")
    v,t,inside,cage,c=unique_patch(src)
    req(cage.sum()==23 and inside.sum()==96,"9F velocity mask")
    model=sl_geometry(cage)
    v3_report=sl_verify_v3(v3,model,cage)
    # Evaluate every candidate before creating any directory.
    preflight={};data={}
    for name,opt in CASES.items():
        preflight[name],Q,C=sl_candidate(model,cage,opt,(v,t))
        data[name]=(Q,C)
    Z=sl_read_velocity_space(v3/"P8_TRACE"/"sk_space.dat",cage)
    S=sl_schur(model,Z)
    sensitivity={}
    for name,mask in (("old",~model["inside"]),
                      ("all_non_cage_interior",~model["pcage"]),
                      ("all_pressure",np.ones(392,bool))):
        sensitivity[name]=sl_spectrum(S[np.ix_(mask,mask)])
    out.mkdir()
    dump(out/"sk_reference.json",report)
    dump(out/"sk_preflight.json",dict(v3_reconstruction=v3_report,
        interior_pressure_sensitivity=sensitivity,candidates=preflight,
        scope="exact reconstructed local Schur, not global spectrum or CFD prediction"))
    dump(out/"sl_v3_reference.json",json.loads((v3/"sk_audit.json").read_text()))
    refhash={}
    for step in (20000,40000):
        p=out/f"sk_reference_velocity_t{step:06d}.dat"
        np.savetxt(p,common_grid(src,step),fmt="%.17e")
        for ref in ("P8_TRACE","P8_TRACE_PFREE"):
            p=out/f"sl_v3_{ref}_velocity_t{step:06d}.dat"
            np.savetxt(p,common_grid(v3/ref,step),fmt="%.17e")
            refhash[p.name]=sha(p)
    refhash["sl_v3_reference.json"]=sha(out/"sl_v3_reference.json")
    cases={}
    for name,opt in CASES.items():
        case=out/name;case.mkdir()
        for rel,h in files.items():
            if rel in ("QH_READY","set.slurm","sf_config.json"):continue
            dst=case/rel;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dst);verify(dst,h)
        cfg=dict(cfg0,**opt,formulation="Stage9L",ranks=16,ccmt=False)
        cases[name]=cfg
        dump(case/"sf_config.json",cfg)
        patch_sources(case,True)
        sl_patch_sources(case)
        write_space(case/"sk_space.dat",cage,opt["wall_moments"])
        Q,C=data[name]
        sl_write_basis(case,model,Q,C)
        sh=once((src/"set.slurm").read_text(),"#SBATCH --job-name=SN9F_P8",
                "#SBATCH --job-name=SL_"+name.removeprefix("P8_"))
        (case/"set.slurm").write_text(sh)
        subprocess.run(["bash","-n",str(case/"set.slurm")],check=True)
        (case/"QH_READY").write_text(name+" 40000 steps 16 MPI QE16\n")
        dump(case/"sk_core_patch.json",{
          "base_manifest":PRIOR_MANIFEST,
          "modified_core":{k:sha(case/"ACTIVE_CORE_BK/core"/k)
              for k in ("planx.f","navier1.f")},
          "original_core":{k:files["ACTIVE_CORE_BK/core/"+k]
              for k in ("planx.f","navier1.f")},
          "pressure_lift":True,
          "wall_divergence_moments":opt["wall_moments"],
          "pressure_degree":opt["pressure_degree"],
          "expected_local_schur":preflight[name]["schur"]})
        make_manifest(case)
    dump(out/"QH_PAIR.json",{
      "cases":cases,"reference_audit_sha256":PRIOR_AUDIT,
      "reference_report_sha256":sha(out/"sk_reference.json"),
      "preflight_sha256":sha(out/"sk_preflight.json"),
      "reference_velocity_sha256":{str(k):sha(out/f"sk_reference_velocity_t{k:06d}.dat")
          for k in (20000,40000)},
      "sl_reference_hashes":refhash,
      "scope":"Stage9L exact-trace mixed pressure space; no BF calibration"})
    (out/"QH_PAIR_READY").write_text(sha(out/"QH_PAIR.json")+"\n")
    check(out)

def check(root):
    verify(root/"QH_PAIR.json",(root/"QH_PAIR_READY").read_text().strip())
    m=json.loads((root/"QH_PAIR.json").read_text())
    verify(root/"sk_reference.json",m["reference_report_sha256"])
    verify(root/"sk_preflight.json",m["preflight_sha256"])
    for k,h in m["reference_velocity_sha256"].items():
        verify(root/f"sk_reference_velocity_t{int(k):06d}.dat",h)
    for k,h in m["sl_reference_hashes"].items():verify(root/k,h)
    req(set(m["cases"])==set(CASES),"case set")
    for name,cfg in m["cases"].items():
        case=root/name
        req(cfg["ranks"]==16 and not cfg["ccmt"] and cfg["steps"]==40000,"run configuration")
        for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items():verify(case/rel,h)
        req(json.loads((case/"sf_config.json").read_text())==cfg,"case metadata")
        print(name,"CHECKSUM PASS",flush=True)
    return m["cases"]

def analyze_case(case,cfg,reference,root):
    req((case/"QH_COMPLETE").read_text().strip()=="40000 16","incomplete run")
    log=(case/"qh_runtime.log").read_text()
    req("SK SETUP PASS" in log and "SK FATAL" not in log and "SF FATAL" not in log
        and "SL FATAL" not in log,
        "new solver runtime gate")
    req(re.search(r"Number of MPI ranks\s*:\s*16\b",log) and
        "run successful: dying" in log.lower() and
        re.search(r"Mesh check complete for\s+6400 elements",log,re.I)
        and "QG RULE QE16" in log and "SN native geometry verified" in log,
        "original solver runtime gate")
    pres=np.loadtxt(case/"sk_pressure_history.dat",ndmin=2)
    req(pres.shape==(N,6) and np.isfinite(pres).all() and
        np.array_equal(pres[:,0],np.arange(1,N+1)) and
        np.all(pres[:,2]<=pres[:,4]*1.000001),"true pressure residual")
    req("SK PRESSURE BLOCK PASS" in log and "SL PRESSURE SPACE PASS" in log
        and "SL SCHUR MODEL CHECK" in log,"local Schur block gate")
    compare=np.loadtxt(case/"sl_schur_compare.dat")
    expected=324+(12 if cfg["pressure_degree"]==2 else 0)
    req(compare.shape==(2,) and int(compare[0])==expected
        and compare[1]<=1e-8,"actual Schur reconstruction gate")
    lc=np.loadtxt(case/"sl_local_continuity.dat",ndmin=2)
    req(lc.shape==(N,6) and np.isfinite(lc).all()
        and np.array_equal(lc[:,0],np.arange(1,N+1)),"local continuity history")
    raw,com,err=read_coeff(case);replay=extraction_replay(case,raw)
    surf=surface_history(case)
    conv=np.loadtxt(case/"stage37_convergence_history.dat",ndmin=2)
    req(conv.shape==(N,13) and np.isfinite(conv).all() and
        np.array_equal(conv[:,0],np.arange(1,N+1)),"convergence history")
    helm=np.loadtxt(case/"sk_helm_history.dat",ndmin=2)
    cont=np.loadtxt(case/"sk_continuity_history.dat",ndmin=2)
    req(helm.shape==(N,5) and cont.shape==(N,4) and np.isfinite(helm).all() and
        np.isfinite(cont).all() and np.array_equal(helm[:,0],np.arange(1,N+1)) and
        np.array_equal(cont[:,0],np.arange(1,N+1)),"new solver history")
    req(np.all(helm[:,3]<=np.maximum(1e-10*helm[:,4],1e-12)*1.00001),
        "projected Helmholtz convergence")
    q,w=grid(512);qd=np.cos(np.linspace(np.pi,0,4097))
    M=local_matrix(8,q);Md=local_matrix(8,qd)
    _,_,V,J=wall_ops(8,512)
    records={}
    for step in cfg["milestones"]:
        rec={"time":step*DT,"Cd":drag(com[step]),"wall":wall_summary(case,step)}
        for ph in PHASES:
            v,t,inside,cage,c,ids=read_patch(case,8,step,ph)
            uv=rotate(M@v,q);dense=rotate(Md@v,qd)
            vu,*_=unique_patch(case,step,ph)
            old=rms(rotate(local_matrix(8,leggauss(128)[0])@v,leggauss(128)[0]),leggauss(128)[1])
            req(np.max(abs(old-surf[step,PHASES.index(ph),2:4]))<2e-9,
                "actual native trace vs runtime history")
            div=(J@vu)/A
            modal=(2*np.arange(4)+1)/2*(legvander(q,3).T@(w*div))
            if cfg["wall_moments"]:
                req(np.max(abs(modal))<1e-6,"actual wall divergence moment preservation")
            rec[ph]=dict(wall_div_first_four_coefficients=modal.tolist(),
                Un_rms=float(rms(uv,w)[0]),Ut_rms=float(rms(uv,w)[1]),
                Un_sample_max=float(np.max(abs(dense[:,0]))),Ut_sample_max=float(np.max(abs(dense[:,1]))),
                signed_Un_mean=float(w@uv[:,0]/sum(w)),wall_div_rms=float(np.sqrt(w@(J@vu)**2/sum(w))/A))
        rec["quadrature"]=quadrature_compare(case,step)
        records[str(step)]=rec
    final=records[str(N)]["FINAL"]
    vel={}
    for step in (20000,40000):
        d0=np.loadtxt(root/f"sk_reference_velocity_t{step:06d}.dat")
        d1=common_grid(case,step)
        req(np.array_equal(d0[:,:5],d1[:,:5]),"matched coordinate identity")
        dv=d1[:,5:7]-d0[:,5:7]
        vel[str(step)]={"points":len(d1),"component_RMS_difference":rms(dv,d1[:,4]).tolist(),
          "vector_RMS_difference":float(np.sqrt(np.average(np.sum(dv**2,axis=1),weights=d1[:,4]))),
          "scope":"difference from 9F P8, not independent BF absolute velocity error"}
    tail=tail_summary(com,surf);common=common_tail(case)
    # Matched t=0.4 archived BF P24 wall integral (Stage9F matched review).
    bf={"Cd_pressure":0.5119577047717532,"Cd_viscous":0.5766151366409902,"Cd":1.0885728414127434}
    cd04=records[str(round(.4/DT))]["Cd"]
    bf_cmp={"time":.4,"reference":bf,"candidate":cd04,
      "relative_error_pct":{k:100*(cd04[k]-v)/v for k,v in bf.items()},
      "scope":"archived BF output-grid wall integration, not native BF certification"}
    v3_cmp={}
    for ref in ("P8_TRACE","P8_TRACE_PFREE"):
        v3_cmp[ref]={}
        for step in (20000,40000):
            d0=np.loadtxt(root/f"sl_v3_{ref}_velocity_t{step:06d}.dat")
            d1=common_grid(case,step)
            req(np.array_equal(d0[:,:5],d1[:,:5]),"V3 coordinate identity")
            dv=d1[:,5:7]-d0[:,5:7]
            v3_cmp[ref][str(step)]={"component_RMS_difference":rms(dv,d1[:,4]).tolist(),
                "vector_RMS_difference":float(np.sqrt(np.average(np.sum(dv**2,axis=1),weights=d1[:,4])))}
    local=dict(zip(("exterior_cut_pressure_node_div_rms","exterior_cut_pressure_node_div_max",
        "fictitious_interior_raw_pressure_node_div_rms","interior_projected_residual_rms",
        "cut_projected_residual_rms"),map(float,lc[-1,1:])))
    return dict(BF_Cd_comparison=bf_cmp,completed=True,config=cfg,coefficient_recurrence_error=err,extraction_replay=replay,
        actual_schur_model_max_error=float(compare[1]),local_continuity_final=local,
        V3_velocity_comparison=v3_cmp,
        CFL_max=float(conv[:,10].max()),CFL_gate=bool(conv[:,10].max()<=.5),
        pressure_iterations_max=int(pres[:,1].max()),
        pressure_iterations_median=float(np.median(pres[:,1])),
        pressure_true_residual_max=float(pres[:,2].max()),
        helm_iterations_max=int(helm[:,1].max()),helm_relative_residual_max=float(helm[:,2].max()),
        reduced_div_RMS_final=float(cont[-1,1]),reduced_div_max_final=float(cont[-1,2]),
        exterior_pressure_node_div_RMS_final=float(cont[-1,3]),
        no_slip_gate=bool(max(final["Un_rms"],final["Ut_rms"])<=1e-4 and
            max(final["Un_sample_max"],final["Ut_sample_max"])<=1e-3),
        strict_trace_preserved=bool(all(max(x[ph]["Un_sample_max"],x[ph]["Ut_sample_max"])<1e-8
            for x in records.values() for ph in PHASES)),
        steady_candidate_gate=bool(tail["Cd_range"]["Cd"]<=1e-5 and
            tail["coeff_max_relative_change_to_final"]<=1e-4 and
            max(tail["surface_ranges"][:2])<=1e-5 and common["relative_velocity_RMS_change"]<=1e-3),
        Cd_final=drag(com[-1]),milestones=records,tail=tail,common_exterior_change=common,
        reference_velocity_comparison=vel,physical_improvement_proven=False)

def analyze(root):
    cases=check(root);ref=json.loads((root/"sk_reference.json").read_text());res={}
    for name,cfg in cases.items():
        try:res[name]=analyze_case(root/name,cfg,ref,root)
        except Exception as e:
            traceback.print_exc();res[name]=partial_case(root/name,cfg,e)
        q=root/name
        p=q/"sk_pressure_block.dat"
        if p.exists():
            try:
                with p.open() as f:
                    n=int(f.readline()); slots=np.fromstring(f.readline(),sep=" ",dtype=int)
                    aa=np.loadtxt(f)
                req(aa.shape==(n,n) and len(slots)==n,"Schur block shape")
                d=np.sqrt(np.diag(aa))
                sc=aa/d[:,None]/d[None,:]
                eig=la.eigvalsh((sc+sc.T)*.5)
                res[name]["actual_local_schur"]={"size":n,
                   "scaled_symmetry_error":float(np.max(abs(sc-sc.T))),
                   "scaled_eigenvalue_min":float(eig[0]),
                   "scaled_eigenvalue_max":float(eig[-1]),
                   "scaled_condition_if_positive":float(eig[-1]/eig[0]) if eig[0]>0 else None}
            except Exception as ex:res[name]["actual_local_schur_error"]=str(ex)
        p=q/"sk_pressure_history.dat"
        if p.exists():
            try:
                h=np.loadtxt(p,ndmin=2)
                res[name]["pressure_progress"]={"last_attempt":int(h[-1,0]),
                    "last_iterations":int(h[-1,1]),"last_true_or_recursive_residual":float(h[-1,2]),
                    "last_tolerance":float(h[-1,4])}
            except Exception as ex:res[name]["pressure_progress_error"]=str(ex)
        logs=list(q.glob("slurm_*.out"))
        if logs:
            ll=logs[-1].read_text(errors="replace").splitlines()
            res[name]["fatal_lines"]=[x.strip() for x in ll if "FATAL" in x][-20:]
        print(name,"COMPLETE" if res[name]["completed"] else "INCOMPLETE")
    dump(root/"sk_audit.json",dict(cases=res,scope="experimental constrained SEM, not independent BF validation"))
    return 0 if all(v["completed"] for v in res.values()) else 2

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
                wanted=q.name.startswith(("sl_","sk_","sf_","sp_","sn_","es_","ne_","stage37_","stage38_","stage39_","stage35AD_","qh_","slurm_","QH_"))
                wanted|=q.name in ("SIZE","STAGE12","SKSPACE","SKPRESS","SLPRESS","set.usr","set.par","set.slurm")
                wanted|=fields and bool(re.fullmatch(r"set0\.f\d+",q.name))
                if wanted:t.add(q,arcname=str(Path(root.name)/name/q.name))
            for fn in ("planx.f","navier1.f"):
                q=case/"ACTIVE_CORE_BK/core"/fn
                t.add(q,arcname=str(Path(root.name)/name/"ACTIVE_CORE_BK/core"/fn))
    print(archive,archive.stat().st_size)

def main():
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest="action",required=True)
    pp=sub.add_parser("prepare");pp.add_argument("--previous",type=Path,required=True);pp.add_argument("--v3",type=Path,required=True);pp.add_argument("--out",type=Path,required=True)
    for k in ("check","analyze","collect"):
        pp=sub.add_parser(k);pp.add_argument("--out",type=Path,required=True)
        if k=="collect":pp.add_argument("--archive",type=Path,required=True);pp.add_argument("--fields",action="store_true")
    a=ap.parse_args()
    if a.action=="prepare":prepare(a.previous,a.out,a.v3)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":return analyze(a.out)
    else:collect(a.out,a.archive,a.fields)
    return 0
if __name__=="__main__":raise SystemExit(main())
