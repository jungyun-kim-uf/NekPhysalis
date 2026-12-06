#!/usr/bin/env python3
"""Stage9J: HN5 Physalis on unchanged P8 uniform mesh.
Standalone; needs Python 3 / NumPy / SciPy and verified 9F P8 inputs.
q/a=1.14, QE16, dt=2e-5, beta=.01; no mesh, mask, force, core,
or momentum-pressure formulation changes. Active Lamb modes 1..5.
Research experiment, not a proven no-slip solution.
"""
import argparse, hashlib, json, re, shutil, subprocess, tarfile, traceback
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi
from scipy.interpolate import BarycentricInterpolator
from numpy.polynomial.legendre import Legendre, leggauss

A=.005
RADIUS=1.14
HN=5
NC=2*HN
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
    E=np.zeros((len(s),2,NC))
    for k in range(NC):
        c=np.eye(NC)[k].reshape(-1,2)
        E[ext,:,k]=lamb(zf[ext],rf[ext],c)
    G=np.zeros_like(E)
    if lam is not None:
        reg,eta=lam
        q,w=grid(256); M=trace_matrix(z,y,q); W=np.sqrt(w/2)
        D=radial_trace_matrix(z,y,q)
        exact=np.stack([lamb_radial(q,c) for c in np.eye(NC)],axis=-1)
        for comp in range(2):
            ids=np.flatnonzero(interior&((rf>1e-12)|(comp==0)))
            B=np.vstack([M[:,ids]*W[:,None],
                         eta*D[:,ids]*W[:,None],
                         reg*np.eye(len(ids))])
            rhs=np.vstack([-(M@E[:,comp,:])*W[:,None],
                eta*(exact[:,comp,:]-D@E[:,comp,:])*W[:,None],
                np.zeros((len(ids),NC))])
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
    q=RADIUS
    t=np.sqrt(1-1/q**2)
    edges=(-1.,-1/q,-t,0.,t,1/q,1.)
    x,w=leggauss(order)
    return np.vstack([np.c_[.5*(a+b)+.5*(b-a)*x,.5*(b-a)*w]
                      for a,b in zip(edges[:-1],edges[1:])])

def raw_from_rule(x,w,z,r,p):
    ut=-z*np.sqrt(np.maximum(0,1-x*x))+r*x
    pp=p-np.average(p,weights=w)
    cc=[]
    for n in range(1,HN+1):
        L=Legendre.basis(n);norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(x);dY=-norm*np.sqrt(np.maximum(0,1-x*x))*L.deriv()(x)
        rhs=2*np.pi*np.array([A*A/NU**2*np.dot(w*Y,pp),A/NU*np.dot(w*dY,ut)])
        cc.extend(np.linalg.solve(extraction_matrix(n,RADIUS),rhs))
    return np.array(cc)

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
    req(d.shape==(2*n*n,12+NC) and np.isfinite(d).all(),"patch node shape")
    req(np.all(d[:,0]==step) and np.max(abs(d[:,12:12+NC]-d[0,12:12+NC]))<1e-9,"step/coeff consistency")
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
    return V.reshape(-1,2),T.reshape(-1,2),I.ravel(),C.ravel(),d[0,12:12+NC],ids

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
    req(d.shape==(HN*(N+1),8) and np.isfinite(d).all(),"coefficient history shape")
    req(np.array_equal(d[:,0],np.repeat(np.arange(N+1),HN)) and
        np.array_equal(d[:,1],np.tile(np.arange(1,HN+1),N+1)),"coefficient history coverage")
    req(np.max(abs(d[:,2]-DT*d[:,0]))<1e-8 and np.max(abs(d[:,3]-BETA))<1e-13,"coefficient time/beta")
    raw=d[:,4:6].reshape(-1,NC);com=d[:,6:8].reshape(-1,NC)
    prev=np.vstack([np.zeros((1,NC)),com[:-1]])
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
    B=np.array([[drag(c)[k] for k in keys] for c in np.eye(NC)])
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
    global N,DT,RANKS,BETA,RADIUS
    req(cfg["harmonics"]==HN,"active harmonic configuration")
    RADIUS=cfg["radius"];p=cfg["order"];N=cfg["steps"];DT=cfg["dt"];RANKS=cfg["ranks"];BETA=cfg["beta"]
    req((case/"QH_COMPLETE").read_text().strip()==f"{N} {RANKS}","incomplete run")
    log=(case/"qh_runtime.log").read_text()
    req(re.search(rf"Number of MPI ranks\s*:\s*{RANKS}\b",log)
        and "run successful: dying" in log.lower()
        and re.search(r"Mesh check complete for\s+6400 elements",log,re.I)
        and "QG RULE QE16" in log and "SN native geometry verified" in log
        and "SJ HN5 evaluator PASS" in log
        and "SF FATAL" not in log,"runtime gate")
    raw,com,err=read_coeff(case);replay=extraction_replay(case,raw)
    prev=np.vstack([np.zeros((1,NC)),com[:-1]])
    fp=np.linalg.norm(raw-prev,axis=1)/np.maximum(np.linalg.norm(raw,axis=1),1e-30)
    # Staggered-update residual, not a same-time replay convergence certificate.
    fp_report={"final":float(fp[-1]),"last_0p02_max":float(np.max(fp[-round(.02/DT):])),
               "milestones":{str(k):float(fp[k]) for k in cfg["milestones"]}}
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
        staggered_raw_previous_defect=fp_report,CFL_max=float(np.max(conv[:,10])),CFL_gate=bool(np.max(conv[:,10])<=.5),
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
        dump(root/"sf_audit.json",dict(scope="full physical time; uniform P8; HN5 experiment; no formal p-convergence",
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


PRIOR_AUDIT="420c61bff9e7b3138c4cbec3a5ad2259d66b097a5c3ae8ec3acfbe837b60fb3a"
PRIOR_MANIFEST="d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512"
PRIOR_USR="0fdf8ec1c974516a8bdad25441d9b52a3faca78194994fa2664d1dc83806cf2f"
NAME="P8_HN5_FULL"

def routine_span(u,name):
    p=re.compile(r"(?m)^      subroutine "+re.escape(name)+r"(?=[(\n ])")
    matches=list(p.finditer(u))
    req(len(matches)==1,"subroutine anchor "+name)
    a=matches[0].start()
    b=u.index("\n      end\n",a)+len("\n      end\n")
    return a,b

def edit_routine(u,name,fn):
    a,b=routine_span(u,name)
    return u[:a]+fn(u[a:b])+u[b:]

def selftest_fortran():
    """Generate independent known-value checks for modes 4 and 5.
    Pressure and velocity inside/on/outside the sphere. Called at startup."""
    rad=np.array([.888293073442928,1.,1.14,1.09852265458728])
    mu=np.array([.37,-.61,.21,.89])
    z=rad*mu;r=rad*np.sqrt(1-mu*mu)
    v=np.stack([lamb(z,r,np.eye(NC)[j],True)
                for j in range(6,10)],axis=-1) # (point,component,basis)
    lines="""      subroutine sj_hn_selftest
      include 'SIZE'
      include 'TOTAL'
      real cfg_center(3),cfg_radius,cfg_rhop_ratio,cfg_gz
      real cfg_vt_ref,cfg_tau95_ref,cfg_flow(3),cfg_osc_amp(3)
      real cfg_osc_omega,cfg_osc_phase,cfg_top_offset_over_a
      common /validation_case_r/ cfg_center,cfg_radius,
     $ cfg_rhop_ratio,cfg_gz,cfg_vt_ref,cfg_tau95_ref,
     $ cfg_flow,cfg_osc_amp,cfg_osc_omega,cfg_osc_phase,
     $ cfg_top_offset_over_a
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      real sj_r(4),sj_mu(4),sj_ref(4,3,4)
      real sj_a,sj_nu,sj_s,sj_z,sj_x,sj_u,sj_v,sj_w,sj_p
      real sj_err,sj_global
      integer sj_i,sj_k,sj_n
"""+fdata("sj_r",rad)+fdata("sj_mu",mu)+fdata("sj_ref",v.ravel(order="F"))+"""      sj_a=cfg_radius
      sj_nu=abs(param(2))/max(abs(param(1)),1.d-30)
      if (abs(sj_a-0.005d0).gt.1.d-12.or.
     $ abs(sj_nu-1.d-4).gt.1.d-12.or.
     $ abs(param(1)-1.d0).gt.1.d-12) call exitt
      sj_err=0.d0
      do sj_k=1,4
         call rzero(s35p8,8)
         call rzero(s35f8,8)
         sj_n=4+(sj_k-1)/2
         if (mod(sj_k,2).eq.1) then
            s35p8(sj_n)=1.d0
         else
            s35f8(sj_n)=1.d0
         endif
         do sj_i=1,4
            sj_s=sj_a*sj_r(sj_i)
            sj_z=sj_s*sj_mu(sj_i)
            sj_x=sj_s*sqrt(1.d0-sj_mu(sj_i)**2)
            call s35ad_axisym8_vel(sj_x,0.d0,sj_z,sj_s,
     $         sj_a,sj_nu,sj_u,sj_v,sj_w)
            call s35ad_axisym8_press(sj_x,0.d0,sj_z,
     $         sj_s,sj_a,sj_p)
            sj_err=max(sj_err,abs(sj_w-sj_ref(sj_i,1,sj_k)),
     $         abs(sj_u-sj_ref(sj_i,2,sj_k)),
     $         abs(sj_p-sj_ref(sj_i,3,sj_k)),abs(sj_v))
         enddo
      enddo
      call rzero(s35p8,8)
      call rzero(s35f8,8)
      call rzero(s35pr8,8)
      call rzero(s35fr8,8)
      sj_global=glmax(sj_err,1)
      if (sj_global.gt.1.d-11) then
         if (nid.eq.0) write(6,*) 'SJ FATAL HN5 evaluator',
     $      sj_global
         call exitt
      endif
      if (nid.eq.0) write(6,*) 'SJ HN5 evaluator PASS',sj_global
      return
      end
"""
    req(all(len(l)<=72 for l in lines.splitlines()),"HN5 selftest fixed form")
    return lines

def patch_harmonics(u):
    # Keep the generic original active coefficient equations. Expand only
    # the active m=0 Lamb arrays (already dimensioned 8), NOT /phys_lamb/.
    def update(s):
        req(s.count("do s35n=1,3")==2,"update loops")
        s=s.replace("do s35n=1,3","do s35n=1,5")
        s=once(s,"do ne_k=1,3","do ne_k=1,5")
        return once(s,"c     U14 GL sweep: harmonic degree N=3 is fixed.",
                    "c     SJ: active axisymmetric harmonic degree N=5.")
    u=edit_routine(u,"s35ad_axisym8_update",update)
    for nm in ("s35ad_axisym8_vel","s35ad_axisym8_press"):
        u=edit_routine(u,nm,lambda s:once(s,"do s35n=1,3","do s35n=1,5"))
    u=edit_routine(u,"s35ad_init_once",lambda s:once(s,"      call s35ad_selftest",
                       "      call s35ad_selftest\n      call sj_hn_selftest"))
    def dumpnodes(s):
        s=once(s,"'targetr inside cage P1 F1 P2 F2 P3 F3'",
             "'targetr inside cage P1 F1 P2 F2 P3 F3 P4 F4 P5 F5'")
        s=once(s,"            write(sn_fu,'(4I9,1x,1p6e24.15,2I4,1x,1p6e24.15)')",
             "            write(sn_fu,\n     $        '(4I9,1x,1p6e24.15,2I4,1x,1p10e24.15)')")
        return once(s,"sn_k=1,3)","sn_k=1,5)")
    u=edit_routine(u,"sn_dump_nodes",dumpnodes)
    u=edit_routine(u,"sf_safety_check",lambda s:s.replace("(1:3)","(1:5)"))
    # Replace the 6-column map by a 10-column map from identical objective.
    z,y,E,G=model(8,LAM)
    gm=G.reshape(len(z),len(y),2,NC)
    def ghost(s):
        a=s.index("      data (sn_map(")
        b=s.index("      sn_tol=",a)
        old=s[a:b]
        pat=r"(?m)^      data \(sn_map\(i,(\d+),(\d+),(\d+)\),i=1,17\) /\n((?:     \$[^\n]*\n)+)"
        found=list(re.finditer(pat,old))
        req(len(found)==9*2*6,"original ghost map coverage")
        oldmap=np.zeros((17,9,2,6))
        for m in found:
            j,v,k=map(int,m.groups()[:3])
            vals=[float(x.strip()[1:].strip().rstrip(",/ ").replace("d","e"))
                  for x in m.group(4).splitlines()]
            req(len(vals)==17,"map column size")
            oldmap[:,j-1,v-1,k-1]=vals
        req(np.max(abs(oldmap-gm[:,:,:,:6]))<1e-10,
            "first six GRAD_MOD columns changed")
        # Preserve original bit-pattern for original modes.
        gm[:,:,:,:6]=oldmap
        new=""
        for k in range(NC):
            for v in range(2):
                for j in range(9):
                    new+=fdata(f"(sn_map(i,{j+1},{v+1},{k+1}),i=1,17)",gm[:,j,v,k])
        s=s[:a]+new+"\n"+s[b:]
        for a,b in [("sn_map(17,9,2,6)","sn_map(17,9,2,10)"),
                    ("sn_c(6)","sn_c(10)"),("do sn_k=1,3","do sn_k=1,5"),
                    ("do sn_k=1,6","do sn_k=1,10")]:
            s=once(s,a,b)
        req(all(len(l)<=72 or l.startswith("c") for l in s.splitlines()),"ghost fixed form")
        return s
    u=edit_routine(u,"sn_apply_ghost",ghost)
    # Labels only; native interpolation machinery itself is degree-independent.
    u=u.replace("HN3 coefficient sampling","HN5 coefficient sampling")
    u=u.replace("ES NATIVE HN3 SAMPLING","ES NATIVE HN5 SAMPLING")
    # Prevent accidental cross-HN restart state reuse; fresh runs only.
    u=edit_routine(u,"s35ad_state_write",lambda s:s.replace("S35AD_STATE_V1","SJ_HN5_STATE_V1"))
    u=edit_routine(u,"s35ad_state_read",lambda s:s.replace("S35AD_STATE_V1","SJ_HN5_STATE_V1"))
    u+="\n"+selftest_fortran()
    return u

def frozen_screen(src):
    """Read archived 9F production native samples, not a fitted BF force.
    Evaluate omitted mode effect and candidate targets on frozen fields."""
    d=np.loadtxt(src/"ne_samples_qe16.dat",ndmin=2)
    req(d.shape[1]==11 and np.isfinite(d).all(),"reference native samples")
    z,y,E,G=model(8,LAM)
    q,w=grid(512);M=trace_matrix(z,y,q)
    out={}
    # Use exact pressure cage radius range as a sampled shell, not pointwise
    # actual mask reconstruction. The map and velocity cage use native nodes.
    cgeom=np.loadtxt(src/"stage37_cage_audit.dat",usecols=range(13),ndmin=2)
    req(cgeom.shape[0]>=1 and abs(cgeom[0,1]-RADIUS)<1e-12,"reference cage geometry")
    pmin,pmax=cgeom[0,6:8]
    mu=np.cos(np.linspace(0,np.pi,513))
    s=np.linspace(pmin,pmax,33)[:,None]
    zz=s*mu;rr=s*np.sqrt(np.maximum(0,1-mu*mu))
    for k in (100,1000,20000,40000):
        b=d[d[:,0]==k];req(b.shape==(96,11),"reference checkpoint coverage")
        x,ww,uz,ur,pp=b[:,[3,4,8,9,10]].T
        cc=raw_from_rule(x,ww,uz,ur,pp)
        ref=np.r_[cc[:6],np.zeros(NC-6)]
        entry={}
        for hn,c in [(3,ref),(5,cc)]:
            a=lamb(RADIUS*x,RADIUS*np.sqrt(1-x*x),c,True)
            dv=a[:,:2]-np.c_[uz,ur];dp=a[:,2]-pp
            dp-=np.average(dp,weights=ww)
            model_v=(E+G)@c
            shellp=lamb(zz,rr,c,True)[...,2]
            entry[str(hn)]=dict(coefficient=c.tolist(),
                 extraction_velocity_vector_RMS=float(np.sqrt(np.average(np.sum(dv**2,axis=1),weights=ww))),
                 extraction_pressure_gaugefree_RMS=float(np.sqrt(np.average(dp**2,weights=ww))),
                 analytical_trace_Un_Ut_RMS=rms(rotate(M@model_v,q),w).tolist(),
                 max_abs_ghost_target=float(np.max(abs(G@c))),
                 sampled_pressure_shell_max_abs=float(np.max(abs(shellp))))
        out[str(k)]=entry
    return dict(scope="frozen 9F native extraction field; not a new coupled solution",
                pressure_shell_radius=[float(pmin),float(pmax)],checkpoints=out)

def prepare(args):
    global RADIUS,RANKS,DT
    RADIUS=1.14;RANKS=16;DT=2e-5
    root=args.previous.resolve();out=args.out.resolve()
    req(not out.exists() and root!=out and root not in out.parents and out not in root.parents,
        "fresh separate output required")
    verify(root/"sf_audit.json",PRIOR_AUDIT)
    src=root/"P8_GRAD_FULL"
    verify(src/"QH_INPUT_SHA256.txt",PRIOR_MANIFEST)
    verify(src/"set.usr",PRIOR_USR)
    req((src/"QH_COMPLETE").read_text().strip()=="40000 16","reference completion")
    report=json.loads((root/"sf_audit.json").read_text())["cases"]["P8_GRAD_FULL"]
    req(report["completed"] and report["implementation_checks_pass"],"reference gate")
    files=manifest(src/"QH_INPUT_SHA256.txt")
    for rel,h in files.items():verify(src/rel,h)
    cfg=json.loads((src/"sf_config.json").read_text())
    cfg.update(radius=RADIUS,harmonics=HN)
    req(cfg["steps"]==40000 and cfg["ranks"]==16 and cfg["dt"]==2e-5
        and not cfg["ccmt"] and cfg["quadrature"]==16 and cfg["beta"]==.01,"reference configuration")
    frozen=frozen_screen(src)
    new_usr=patch_harmonics((src/"set.usr").read_text())
    case=out/NAME;case.mkdir(parents=True)
    for rel,h in files.items():
        if rel in ("set.usr","set.slurm","QH_RULE.dat","sf_config.json","QH_READY"):continue
        dst=case/rel;dst.parent.mkdir(parents=True,exist_ok=True)
        shutil.copy2(src/rel,dst);verify(dst,h)
    (case/"set.usr").write_text(new_usr)
    sh=once((src/"set.slurm").read_text(),"#SBATCH --job-name=SN9F_P8","#SBATCH --job-name=SN9J_HN5")
    (case/"set.slurm").write_text(sh)
    (case/"QH_READY").write_text("P8 HN5 40000 steps 16 MPI QE16 q/a=1.14\n")
    shutil.copy2(src/"QH_RULE.dat",case/"QH_RULE.dat")
    req(np.max(abs(np.loadtxt(case/"QH_RULE.dat")-split_rule(16)))<1e-13,"production QE16 rule")
    dump(case/"sf_config.json",cfg)
    dump(out/"sj_reference.json",report)
    dump(out/"sj_frozen_screen.json",frozen)
    for step in (20000,40000):
        np.savetxt(out/f"sj_reference_velocity_t{step:06d}.dat",common_grid(src,step),fmt="%.17e")
    dump(out/"QH_PAIR.json",dict(cases={NAME:cfg},reference_audit_sha256=PRIOR_AUDIT,
         reference_report_sha256=sha(out/"sj_reference.json"),
         frozen_sha256=sha(out/"sj_frozen_screen.json"),
         reference_velocity_sha256={str(k):sha(out/f"sj_reference_velocity_t{k:06d}.dat") for k in (20000,40000)},
         scope="single active harmonic expansion experiment; uniform mesh; no production claim"))
    subprocess.run(["bash","-n",str(case/"set.slurm")],check=True)
    make_manifest(case)
    (out/"QH_PAIR_READY").write_text(sha(out/"QH_PAIR.json")+"\n")
    check(out)

def check(root):
    verify(root/"QH_PAIR.json",(root/"QH_PAIR_READY").read_text().strip())
    meta=json.loads((root/"QH_PAIR.json").read_text())
    verify(root/"sj_reference.json",meta["reference_report_sha256"])
    verify(root/"sj_frozen_screen.json",meta["frozen_sha256"])
    for k,h in meta["reference_velocity_sha256"].items():
        verify(root/f"sj_reference_velocity_t{int(k):06d}.dat",h)
    req(set(meta["cases"])=={NAME},"case set")
    for name,cfg in meta["cases"].items():
        case=root/name
        req(cfg["radius"]==1.14 and cfg["harmonics"]==5 and cfg["ranks"]==16
            and cfg["steps"]==40000 and cfg["order"]==8 and not cfg["ccmt"],"config")
        for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items():verify(case/rel,h)
        req(json.loads((case/"sf_config.json").read_text())==cfg,"case metadata")
        print(name,"CHECKSUM PASS",flush=True)
    return meta["cases"]

def harmonic_selftest():
    # Every independent coefficient, not only a fortuitous combination.
    q,w=split_rule(16).T;r=np.sqrt(1-q*q)
    errors=[]
    for c in np.eye(NC):
        v=lamb(RADIUS*q,RADIUS*r,c,True)
        recovered=raw_from_rule(q,w,*v.T)
        errors.append(float(np.max(abs(recovered-c))))
        wall=lamb(q,r,c)
        req(np.max(abs(wall))<1e-12,"manufactured analytical no-slip")
    req(max(errors)<1e-10,"all-mode manufactured extraction")
    z,y,E,G=model(8,LAM)
    req(G.shape==(153,2,10) and np.isfinite(G).all(),"ten-column ghost map")
    print("All-mode extraction max abs error",max(errors))
    print("Mode 1..5 condition numbers",[float(np.linalg.cond(extraction_matrix(n,RADIUS))) for n in range(1,HN+1)])
    print("SELFTEST PASS; local algebra only; not CFD")

def harmonic_analyze(root):
    rc=analyze(root)
    result=json.loads((root/"sf_audit.json").read_text())
    ref=json.loads((root/"sj_reference.json").read_text())
    new=result["cases"][NAME]
    if new["completed"]:
        rows={}
        for k,v in new["milestones"].items():
            r=ref["milestones"][k]
            rows[k]={"time":v["time"],"reference":r["FINAL"],"candidate":v["FINAL"],
                     "reference_wall":r["wall"],"candidate_wall":v["wall"],
                     "reference_Cd":r["Cd"],"candidate_Cd":v["Cd"]}
        velocity={}
        for step in (20000,40000):
            d0=np.loadtxt(root/f"sj_reference_velocity_t{step:06d}.dat")
            d1=common_grid(root/NAME,step)
            req(np.array_equal(d0[:,:5],d1[:,:5]),"matched physical coordinates")
            dv=d1[:,5:7]-d0[:,5:7];w=d1[:,4]
            velocity[str(step)]={"time":step*DT,"points":len(d1),
                "component_RMS_difference":rms(dv,w).tolist(),
                "vector_RMS_difference":float(np.sqrt(np.average(np.sum(dv**2,axis=1),weights=w))),
                "scope":"HN sensitivity, not BF absolute error or p-convergence"}
        f=rows[str(N)]
        r0=f["reference"];r1=f["candidate"]
        e0=float(np.hypot(r0["Un_rms"],r0["Ut_rms"]))
        e1=float(np.hypot(r1["Un_rms"],r1["Ut_rms"]))
        guard=bool(r1["Un_rms"]<r0["Un_rms"] and r1["Ut_rms"]<r0["Ut_rms"]
           and e1<=.8*e0 and new["CFL_gate"] and new["steady_candidate_gate"]
           and f["candidate_wall"]["SEM_strong_div_rms"]<=1.1*f["reference_wall"]["SEM_strong_div_rms"]
           and f["candidate_wall"]["SEM_minus_Lamb_pressure_gf_rms"]<=1.1*f["reference_wall"]["SEM_minus_Lamb_pressure_gf_rms"])
        dump(root/"sj_harmonic_comparison.json",dict(milestones=rows,velocity_comparison=velocity,
             reference_harmonics=3,candidate_harmonics=5,reference_radius=1.14,candidate_radius=1.14,
             reference_wall_vector_RMS=e0,candidate_wall_vector_RMS=e1,
             research_screen_pass=guard,no_slip_gate=new["no_slip_gate"],
             final_quadrature_pass=new["milestones"][str(N)]["active_quadrature_pass"],
             active_quadrature_pass_all=new["active_quadrature_pass"],
             physical_improvement_proven=False,
             note="20% vector reduction and 10% continuity/pressure guard are research screens; BF raw velocity reference still needed."))
    return rc

def main():
    ap=argparse.ArgumentParser(description="Stage9J: P8 HN5 uniform-grid Physalis")
    sub=ap.add_subparsers(dest="action",required=True)
    sub.add_parser("selftest")
    pp=sub.add_parser("prepare")
    pp.add_argument("--previous",type=Path,required=True)
    pp.add_argument("--out",type=Path,required=True)
    for k in ("check","analyze","collect"):
        pp=sub.add_parser(k);pp.add_argument("--out",type=Path,required=True)
        if k=="collect":
            pp.add_argument("--archive",type=Path,required=True)
            pp.add_argument("--fields",action="store_true")
    a=ap.parse_args()
    if a.action=="selftest":harmonic_selftest()
    elif a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":return harmonic_analyze(a.out)
    elif a.action=="collect":collect(a.out,a.archive,a.fields)
    return 0
if __name__=="__main__":raise SystemExit(main())
