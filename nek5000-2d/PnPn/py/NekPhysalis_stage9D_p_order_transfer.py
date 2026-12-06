#!/usr/bin/env python3
"""Stage 9D: order-dependent Physalis cage transfer, short CFD diagnostic.
Standalone Python 3 / NumPy / SciPy. No new forcing or altered Lamb equations.
P6, P8, P12; fixed mesh, original graph cage mode, fixed QE8 extraction.
This is not a formal convergence proof or a production solver.
"""
import argparse, hashlib, json, re, shutil, struct, subprocess, tarfile, traceback
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi
from scipy.interpolate import BarycentricInterpolator
from numpy.polynomial.legendre import Legendre, leggauss

A=.005
NU=1e-4
DT=2e-5
N=100
RANKS=8
CUT=.5
LAM=(.001,.01)
ORDERS=(6,8,12)
PHASES=("PCORR_BEFORE","PCORR_AFTER","FINAL")
MILESTONES=(1,10,100)
AUDIT_SHA='4341ebcfd6ada12c1ffef0a3ed6b537f289d95323182668817957d2e85ea1d59'
MANIFEST_SHA='0bcc66631f2ec7129541af858475132f59432e22a9e8602c2454e7e4bf4e0cad'
MOD_SHA='5bb3a78d3ce6104b600fbcb8eb600b108a8edbe25cdc86346199271cd62884de'
PRIOR_AUDIT_SHA='8a3b3cb5fc4102e2a1a8a03ea9d32055e3f9140ece302aef6d724f22a9fca5a1'
PRIOR_HIST_SHA='3bd3f44c8d380ec46e56ec39cbc4f66fc84d5bbe4ea23de27bf9e2cc6817a17e'
PRIOR_CONV_SHA='62f0786627e814e172189cd52f11d8719461dfa2288bde67d0e6ee45361a0428'
SIZE_SHA='696405523823a67d7739fbc6c61d10f6d5eefb09276bd76e4d2523a2dbd839a0'
SLURM_SHA='9d4d21464f4fbb46d874f582ea7fb3db420a5ef167563e84f761c4b2868967bd'
FINAL_C=np.array([[-346.82402295083017, 523.9705383522437], [521.8392785764798, -135.2109140057381], [-204.34097835149345, 22.035490694751836]])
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

def extraction_replay(case,raw):
    d=np.loadtxt(case/"ne_samples_qe8.dat",ndmin=2)
    rule=np.loadtxt(case/"QH_RULE.dat",ndmin=2)
    required=sorted(set(range(11))|set(range(100,N+1,100)))
    req(d.shape==(48*len(required),11) and np.isfinite(d).all()
        and set(d[:,0])==set(required),"native extraction checkpoint coverage")
    req(rule.shape==(48,2),"quadrature rule shape")
    worst=0.
    for k in required:
        b=d[d[:,0]==k];b=b[b[:,1].argsort()]
        req(np.array_equal(b[:,1],np.arange(1,49)) and
            np.max(abs(b[:,2]-DT*k))<1e-10 and np.max(abs(b[:,3:5]-rule))<1e-13,
            "native extraction checkpoint identity")
        x,w,z,r,p=b[:,[3,4,8,9,10]].T
        ut=-z*np.sqrt(1-x*x)+r*x
        cp=[]
        for n in (1,2,3):
            L=Legendre.basis(n);norm=np.sqrt((2*n+1)/(4*np.pi))
            y=norm*L(x);dy=-norm*np.sqrt(1-x*x)*L.deriv()(x)
            rhs=2*np.pi*np.array([A*A/NU**2*np.dot(w*y,p-np.average(p,weights=w)),
                                    A/NU*np.dot(w*dy,ut)])
            cp.extend(np.linalg.solve(extraction_matrix(n,1.14),rhs))
        worst=max(worst,float(np.linalg.norm(np.array(cp)-raw[k])/
                              max(np.linalg.norm(raw[k]),1e-30)))
    return {"checkpoints":len(required),"max_relative_raw_replay":worst,"pass":worst<1e-10}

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

def quad_audit_source(original):
    # Reuse the actual native interpolator arithmetic; independent SAVE caches
    # ensure that the diagnostic cannot contaminate production QE8 weights.
    a=original.index("      subroutine es_native_extract(")
    b=original.index("      subroutine qg_rule8(",a)
    native=original[a:b]
    out="      subroutine sp_quadrature_audit\n"
    out+="      include 'SIZE'\n      include 'TOTAL'\n"
    out+="      if (istep.ne.100) return\n"
    for order in (8,16,32,64):
        out+=f"      call sp_qcheck{order}\n"
    out+="      return\n      end\n\n"
    for order in (8,16,32,64):
        rule=split_rule(order);n=len(rule)
        clone=native.replace("es_native_extract(",f"sp_native{n}(")
        clone=re.sub(r"\b48\b",str(n),clone)
        req(clone.count(f"subroutine sp_native{n}(")==1 and f"es_n.ne.{n}" in clone,
            "native diagnostic clone")
        out+=clone
        out+=f"      subroutine sp_qcheck{order}\n"
        out+="      include 'SIZE'\n      include 'TOTAL'\n"
        out+="      integer i,sp_fu\n"
        out+=f"      real sp_mu({n}),sp_w({n}),sp_z({n}),sp_r({n})\n"
        out+=f"      real sp_p({n}),sp_rs\n"
        for col,name in ((0,"sp_mu"),(1,"sp_w")):
            for j in range(0,n,64):
                end=min(j+64,n)
                out+=fdata(f"({name}(i),i={j+1},{end})",rule[j:end,col])
        out+="      sp_rs=0.005d0*1.14d0\n"
        out+=f"      call sp_native{n}({n},sp_mu,sp_rs,\n"
        out+="     $ sp_z,sp_r,sp_p)\n"
        out+="      if (nid.eq.0) then\n"
        out+=f"         open(newunit=sp_fu,file='sp_quad_QE{order}.dat',\n"
        out+="     $     status='replace')\n"
        out+=f"         do i=1,{n}\n"
        out+="            write(sp_fu,'(I8,1x,1p6e25.16)') istep,time,\n"
        out+="     $        sp_mu(i),sp_w(i),sp_z(i),sp_r(i),sp_p(i)\n"
        out+="         enddo\n         close(sp_fu)\n      endif\n"
        out+="      return\n      end\n\n"
    req(all(len(l)<=72 or l.startswith(("c","C","!","*")) for l in out.splitlines()),"quadrature audit fixed form")
    return out

def terminal_diagnostics(original):
    a=original.index("      subroutine es_audit(")
    b=original.index("      subroutine es_native_extract(",a)
    es=original[a:b]
    es=once(es,"     $ (istep.eq.1.or.mod(istep,1000).eq.0.or.lastep.eq.1)",
        "     $ (istep.eq.1.or.istep.eq.100.or.\n"
        "     $ mod(istep,1000).eq.0.or.lastep.eq.1)")
    es=once(es,"         close(es_fu)\n      endif\n      return\n      end",
        "         close(es_fu)\n      endif\n"
        "      if (es_phase.eq.'FINAL'.and.istep.eq.100)\n"
        "     $ call sp_quadrature_audit\n      return\n      end")
    return original[:a]+es+original[b:]+ "\n"+quad_audit_source(original)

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

def quadrature_compare(case):
    c={};rows={}
    for order in (8,16,32,64):
        d=np.loadtxt(case/f"sp_quad_QE{order}.dat",ndmin=2)
        req(d.shape==(6*order,7) and np.isfinite(d).all(),"terminal quadrature shape")
        req(np.all(d[:,0]==N) and np.max(abs(d[:,1]-N*DT))<1e-10,"terminal quadrature time")
        req(np.max(abs(d[:,2:4]-split_rule(order)))<1e-13,"terminal quadrature nodes/weights")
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

def order_source(original,p):
    if p==6:return original
    anchor="      subroutine sn_apply_ghost\n"
    req(original.count(anchor)==1,"ghost source anchor")
    pre,gh=original.split(anchor)
    pre=once(pre,"lx2.ne.lx1-2.or.lx1.ne.7) then",
                  f"lx2.ne.lx1-2.or.lx1.ne.{p+1}) then")
    pre=once(pre,"      if (lx1.ne.7.or.ly1.ne.7.or.lx2.ne.5\n"
                 "     $ .or.ly2.ne.5.or..not.ifaxis.or.ifsplit.or.ifstrs)",
             f"      if (lx1.ne.{p+1}.or.ly1.ne.{p+1}.or.lx2.ne.{p-1}\n"
             f"     $ .or.ly2.ne.{p-1}.or..not.ifaxis.or.ifsplit.or.ifstrs)")
    gh=once(gh,"real sn_z(13),sn_r(7),sn_map(13,7,2,6)",
              f"real sn_z({2*p+1}),sn_r({p+1}),sn_map({2*p+1},{p+1},2,6)")
    a=gh.index("      data sn_z /")
    b=gh.index("      sn_tol=1.0d-8",a)
    z,y,E,G=model(p,LAM)
    g=G.reshape(2*p+1,p+1,2,6)
    data=fdata("sn_z",z)+fdata("sn_r",y)
    for k in range(6):
        for c in range(2):
            for j in range(p+1):
                data+=fdata(f"(sn_map(i,{j+1},{c+1},{k+1}),i=1,{2*p+1})",g[:,j,c,k])
    gh=gh[:a]+data+"\n"+gh[b:]
    gh=once(gh,"lx1.ne.7.or.lx2.ne.5.or.lz1.ne.1)",
             f"lx1.ne.{p+1}.or.lx2.ne.{p-1}.or.lz1.ne.1)")
    req(gh.count("sn_ix=sn_i+6*(sn_patch(sn_e)-1)")==2,"ghost stride")
    gh=gh.replace("sn_ix=sn_i+6*(sn_patch(sn_e)-1)",f"sn_ix=sn_i+{p}*(sn_patch(sn_e)-1)")
    req(all(len(l)<=72 or l.startswith(("c","C","!","*")) for l in gh.splitlines()),"ghost fixed form")
    return pre+anchor+gh

def read_coeff(case):
    d=np.loadtxt(case/"ne_coeff_history.dat",ndmin=2)
    req(d.shape==(3*(N+1),8) and np.isfinite(d).all(),"coefficient history shape")
    req(np.array_equal(d[:,0],np.repeat(np.arange(N+1),3)) and
        np.array_equal(d[:,1],np.tile([1,2,3],N+1)),"coefficient history coverage")
    req(np.max(abs(d[:,2]-DT*d[:,0]))<1e-10 and np.max(abs(d[:,3]-.01))<1e-13,"coefficient time/beta")
    raw=d[:,4:6].reshape(-1,6); com=d[:,6:8].reshape(-1,6)
    prev=np.vstack([np.zeros((1,6)),com[:-1]])
    err=float(np.max(np.linalg.norm(com-.99*prev-.01*raw,axis=1)/np.maximum(np.linalg.norm(com,axis=1),1)))
    req(err<1e-10,"coefficient relaxation recurrence")
    return raw,com,err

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

def prior_report(prior):
    # Audit originally failed in postprocessing; check original archive provenance
    # plus the actual P6 source and histories. No dependency on a falsified PASS marker.
    req((prior/"sn_audit.json").is_file(),"prior report missing (original or corrected)")
    mod=prior/"GHOST_GRAD_MOD"
    verify(mod/"set.usr",MOD_SHA)
    verify(mod/"ne_coeff_history.dat",PRIOR_HIST_SHA)
    verify(mod/"stage37_convergence_history.dat",PRIOR_CONV_SHA)
    req((mod/"QH_COMPLETE").read_text().strip()=="1000 8","prior CFD incomplete")
    h=np.loadtxt(mod/"ne_coeff_history.dat",ndmin=2)
    req(h.shape==(3003,8) and np.isfinite(h).all(),"prior history")
    return h[:3*(N+1)],h[-3:,6:8].ravel()

def prepare(a):
    full=a.full.resolve();prior=a.prior.resolve();out=a.out.resolve()
    req(not out.exists(),"new output directory required")
    for q in (full,prior):
        req(out!=q and q not in out.parents and out not in q.parents,"overlapping output")
    verify(full/"qh_audit.json",AUDIT_SHA)
    aa=json.loads((full/"qh_audit.json").read_text())
    req(aa["full_run_pass"] and aa["Q48_control_pass"],"full run gate")
    src=full/"QE8"; verify(src/"QH_INPUT_SHA256.txt",MANIFEST_SHA)
    req((src/"QH_COMPLETE").read_text().strip()=="40000 16","full completion")
    files=manifest(src/"QH_INPUT_SHA256.txt")
    for rel,h in files.items():verify(src/rel,h)
    pref,c=prior_report(prior)
    old=prior/"GHOST_GRAD_MOD"
    original=(old/"set.usr").read_text()
    req("stage9_cage_mode = 1008" in original and "phys_replay_enabled=0" in original and "stage23_freeze = 0" in original,"unexpected formulation")
    par=once((src/"set.par").read_text(),"numSteps = 40000","numSteps = 100")
    par=once(par,"writeInterval = 10000","writeInterval = 100")
    req("startFrom" not in par and "dt = 2.0e-5" in par,"cold-start setting")
    size=(old/"SIZE").read_text()
    req("parameter (lpmin=8)" in size and "parameter (lx2=lx1-2)" in size,"prior SIZE")
    verify(old/"SIZE",SIZE_SHA)
    slurm=(old/"set.slurm").read_text()
    verify(old/"set.slurm",SLURM_SHA)
    slurm=once(slurm,"#SBATCH --job-name=SN9C_GHOST_GRAD_MOD","#SBATCH --job-name=SN9D_ORDER")
    slurm=once(slurm,"#SBATCH --cpus-per-task=1\n","#SBATCH --cpus-per-task=1\n#SBATCH --account=ccmt\n#SBATCH --qos=ccmt\n")
    slurm=once(slurm,"[[:space:]]*1000[[:space:]]*$","[[:space:]]*100[[:space:]]*$")
    slurm=once(slurm,"steps=1000, ranks=8","steps=100, ranks=8")
    slurm=once(slurm,"'1000 8' > QH_COMPLETE","'100 8' > QH_COMPLETE")
    req("--partition" not in slurm and slurm.count("--account=ccmt")==1 and slurm.count("--qos=ccmt")==1,"scheduler config")
    req(np.max(abs(np.loadtxt(src/"QH_RULE.dat",ndmin=2)-split_rule(8)))<1e-13,"original QE8 rule check")
    sources={p:terminal_diagnostics(order_source(original,p)) for p in ORDERS}
    sizes={}
    for p in ORDERS:
        st=size
        if p!=6:
            st=once(st,"parameter (lx1=7)   ! GLL nodes: P=6",f"parameter (lx1={p+1})  ! GLL nodes: P={p}")
            st=once(st,"parameter (lxd=14)",f"parameter (lxd={2*(p+1)})")
        sizes[p]=st
    report={"scope":"analytical nodal model; not CFD; exterior all Lamb",
            "coefficient_source":"Stage9C GRAD_MOD at step 1000",
            "orders":{str(p):{"rigid":model_metrics(p,None,c),"gradient":model_metrics(p,LAM,c)}
                      for p in (6,8,10,12,16)}}
    out.mkdir(parents=True)
    dump(out/"QH_PAIR.json",{"scope":"100-step P6/P8/P12 smoke experiment; not formal convergence",
        "steps":N,"ranks":RANKS,"orders":list(ORDERS),"dt":DT,"cage_mode":1008,
        "source":str(full),"source_manifest_sha":MANIFEST_SHA,"prior_mod_sha":MOD_SHA,
        "quadrature":"fixed QE8, 48 points; independent QE8/16/32/64 final-field native audit",
        "physical_improvement_proven":False,"ready_for_production":False})
    dump(out/"sp_model.json",report)
    np.savetxt(out/"sp_prior_p6_prefix.dat",pref,fmt="%.17e")
    for p in ORDERS:
        case=out/f"P{p}_GRAD_MOD";case.mkdir()
        for rel,h in files.items():
            if rel in ("set.usr","set.par","SIZE","set.slurm","QH_READY"):continue
            q=case/rel;q.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/rel,q);verify(q,h)
        (case/"set.usr").write_text(sources[p])
        (case/"set.par").write_text(par)
        (case/"SIZE").write_text(sizes[p])
        (case/"set.slurm").write_text(once(slurm,"SN9D_ORDER",f"SN9D_P{p}"))
        (case/"QH_READY").write_text(f"P{p} 100 steps 8 MPI\n")
        (case/"sp_source.diff").write_text("".join(__import__("difflib").unified_diff(
            original.splitlines(True),sources[p].splitlines(True),fromfile="verified_P6",tofile=f"P{p}")))
        z,y,E,G=model(p,LAM);np.savez(case/"sp_ghost_map.npz",z=z,y=y,E=E,G=G)
        subprocess.run(["bash","-n",str(case/"set.slurm")],check=True)
        make_manifest(case)
        for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items():verify(case/rel,h)
    (out/"QH_PAIR_READY").write_text(sha(out/"QH_PAIR.json")+"\n")
    check(out)
    print("All three short CFD cases created; all ccmt, 8 MPI. No automatic submission.")

def check(root):
    verify(root/"QH_PAIR.json",(root/"QH_PAIR_READY").read_text().strip())
    for p in ORDERS:
        case=root/f"P{p}_GRAD_MOD"
        for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items():verify(case/rel,h)
        print(case.name,"CHECKSUM PASS")

def analyze_case(case,p):
    req((case/"QH_COMPLETE").read_text().strip()=="100 8","incomplete run")
    log=(case/"qh_runtime.log").read_text()
    req(re.search(r"Number of MPI ranks\s*:\s*8\b",log) and "run successful: dying" in log.lower()
        and re.search(r"Mesh check complete for\s+6400 elements",log,re.I)
        and "QG RULE QE8" in log and "SN native geometry verified" in log
        and not re.search(r"\bNaN\b|[+-]Infinity\b",log,re.I),"runtime gate")
    raw,com,err=read_coeff(case)
    conv=np.loadtxt(case/"stage37_convergence_history.dat",ndmin=2)
    req(conv.shape==(N,13) and np.isfinite(conv).all() and np.array_equal(conv[:,0],np.arange(1,N+1))
        and np.max(abs(conv[:,1]-DT*conv[:,0]))<1e-9,"convergence coverage")
    surf={}
    for l in (case/"es_surface_history.dat").read_text().splitlines():
        v=l.split();req(len(v)==13,"surface history columns")
        row=np.array([float(x) for x in v[1:]]);key=(int(row[0]),v[0])
        req(np.isfinite(row).all() and key not in surf,"surface phase")
        surf[key]=row
    req(set(surf)=={(k,ph) for k in range(1,N+1) for ph in PHASES},"surface phase coverage")
    q,w=grid(512);qd=np.cos(np.linspace(np.pi,0,4097));q0,w0=leggauss(128)
    M=local_matrix(p,q); Md=local_matrix(p,qd); D=local_matrix(p,q,True); M0=local_matrix(p,q0)
    z,y,E,G=model(p,LAM); n=p+1
    zz,rr=np.meshgrid(z,y,indexing="ij")
    out={"completed":True,"coefficient_recurrence_error":err,"CFL_max":float(np.max(conv[:,10])),
        "extraction_replay":extraction_replay(case,raw),"Cd_final":drag(com[-1]),"milestones":{}}
    gh=np.loadtxt(case/"sn_ghost_history.dat",ndmin=2)
    req(gh.shape[1]==3 and np.isfinite(gh).all() and set(range(N+1)).issubset(set(gh[:,0].astype(int))),"ghost history coverage")
    out["max_abs_ghost_target"]=float(np.max(gh[:,2]))
    ghosterr=0.
    for step in MILESTONES:
        a={};uv={}
        for ph in PHASES:
            v,t,inside,cage,c,ids=read_patch(case,p,step,ph)
            rad=np.hypot(zz,rr).ravel()[ids]; supp=(rad>=CUT)&(rad<1-1e-12)
            req(np.all(inside[supp]),"ghost support mask")
            ge=float(np.max(abs(t[supp]-(G[ids]@c)[supp])));ghosterr=max(ghosterr,ge)
            req(ge<1e-9,"ghost target map mismatch")
            uu=rotate(M@v,q); dense=rotate(Md@v,qd)
            old=rms(rotate(M0@v,q0),w0)
            req(np.max(abs(old-surf[(step,ph)][2:4]))<2e-9,"native trace crosscheck")
            errnod=v-(E[ids]+G[ids])@c
            free=~(inside|cage)
            req(free.any() and cage.any(),"mask coverage")
            a[ph]={"Un_rms":float(rms(uu,w)[0]),"Ut_rms":float(rms(uu,w)[1]),
                "Un_sample_max":float(np.max(abs(dense[:,0]))),"Ut_sample_max":float(np.max(abs(dense[:,1]))),
                "signed_Un_mean":float(np.dot(w,uu[:,0])/sum(w)),
                "radial_gradient_error_per_s":(rms(rotate(D@v-lamb_radial(q,c),q),w)/A).tolist(),
                "ghost_target_error":ge,"inside_count":int(inside.sum()),"cage_count":int(cage.sum()),
                "free_count":int(free.sum()),"max_cage_radius_over_a":float(np.max(rad[cage])),
                "free_error_trace_rms":rms(rotate(M@(errnod*free[:,None]),q),w).tolist(),
                "analytical_model_trace_rms":rms(rotate(M@((E[ids]+G[ids])@c),q),w).tolist()}
            uv[ph]=uu
        a["pointwise_PCORR_delta_rms"]=rms(uv["PCORR_AFTER"]-uv["PCORR_BEFORE"],w).tolist()
        a["pointwise_POST_delta_rms"]=rms(uv["FINAL"]-uv["PCORR_AFTER"],w).tolist()
        out["milestones"][str(step)]=a
    out["ghost_target_max_map_error"]=ghosterr
    out["terminal_native_quadrature"]=quadrature_compare(case)
    d=native_wall(case,N,RANKS);ww=d[:,3];pp=d[:,8]-d[:,9];pp-=np.average(pp,weights=ww)
    out["wall"]={"SEM_minus_Lamb_pressure_gf_rms":float(np.sqrt(np.average(pp*pp,weights=ww))),
        "SEM_strong_div_rms":float(np.sqrt(np.average(d[:,12]**2,weights=ww))),
        "SEM_wall_shear_rms":float(np.sqrt(np.average(d[:,10]**2,weights=ww))),
        "Lamb_wall_max_abs":float(np.max(abs(d[:,6:8])))}
    sam=np.loadtxt(case/"ne_samples_qe8.dat",ndmin=2);b=sam[sam[:,0]==N];b=b[b[:,1].argsort()]
    x,wx=b[:,3],b[:,4]
    pred=lamb(1.14*x,1.14*np.sqrt(np.maximum(0,1-x*x)),com[-1],pressure=True)
    pr=b[:,10]-pred[:,2];pr-=np.average(pr,weights=wx)
    out["common_QE8_matching"]={"Un_Ut_RMS":rms(rotate(b[:,8:10]-pred[:,:2],x),wx).tolist(),
        "pressure_gaugefree_RMS":float(np.sqrt(np.average(pr**2,weights=wx)))}
    f=out["milestones"][str(N)]["FINAL"]
    out["no_slip_gate"]=bool(f["Un_rms"]<=1e-4 and f["Ut_rms"]<=1e-4 and f["Un_sample_max"]<=1e-3 and f["Ut_sample_max"]<=1e-3)
    out["implementation_checks_pass"]=bool(out["extraction_replay"]["pass"] and out["CFL_max"]<=.5
        and out["wall"]["Lamb_wall_max_abs"]<=1e-10 and ghosterr<1e-9)
    return out

def analyze(root):
    check(root)
    results={}
    for p in ORDERS:
        name=f"P{p}_GRAD_MOD"
        try:results[name]=analyze_case(root/name,p)
        except Exception as e:
            results[name]={"completed":False,"error":str(e)};traceback.print_exc()
    b=results["P6_GRAD_MOD"]
    if b.get("completed"):
        ref=np.loadtxt(root/"sp_prior_p6_prefix.dat",ndmin=2)
        raw,com,_=read_coeff(root/"P6_GRAD_MOD")
        b["prior_replay"]={}
        for k,arr,sl in (("raw",raw,slice(4,6)),("committed",com,slice(6,8))):
            rr=ref[:,sl].reshape(-1,6)
            b["prior_replay"][k]=float(np.max(np.linalg.norm(arr-rr,axis=1)/np.maximum(np.linalg.norm(rr,axis=1),1)))
        b["prior_replay_pass"]=max(b["prior_replay"].values())<=1e-3
        for d in results.values():
            if not d.get("completed"):continue
            f=d["milestones"][str(N)]["FINAL"];bf=b["milestones"][str(N)]["FINAL"]
            d["relative_to_P6"]={k:f[k]/max(bf[k],1e-30) for k in ("Un_rms","Ut_rms","Un_sample_max","Ut_sample_max")}
            d["wall_guards_vs_P6"]={k:d["wall"][k]<=1.1*b["wall"][k] for k in ("SEM_minus_Lamb_pressure_gf_rms","SEM_strong_div_rms")}
    report={"scope":"100-step smoke comparison, not formal p-convergence; graph cage geometry and pressure order change with p; separate final-field quadrature test",
        "cases":results,"physical_improvement_proven":False,"ready_for_production":False}
    dump(root/"sp_audit.json",report)
    print(json.dumps(report,indent=2))
    return 0 if all(d.get("completed") for d in results.values()) else 2

def collect(root,archive):
    req(not archive.exists(),"archive exists")
    req(root.is_dir(),"missing output")
    with tarfile.open(archive,"w:gz") as t:
        t.add(Path(__file__).resolve(),arcname=Path(__file__).name)
        for q in root.iterdir():
            if q.is_file():t.add(q,arcname=str(Path(root.name)/q.name))
        for p in ORDERS:
            case=root/f"P{p}_GRAD_MOD"
            if not case.is_dir():continue
            for q in case.iterdir():
                if q.is_file() and (q.name.startswith(("sp_","sn_","es_","ne_","stage37_","qh_","slurm_","QH_")) or q.name in ("SIZE","STAGE12","set.usr","set.par","set.slurm")):
                    t.add(q,arcname=str(Path(root.name)/case.name/q.name))
    print(archive,archive.stat().st_size)

def selftest():
    q,w=grid(64)
    for p in ORDERS:
        z,y=nodes(p);zz,rr=np.meshgrid(z,y,indexing="ij");M=trace_matrix(z,y,q);D=radial_trace_matrix(z,y,q)
        req(np.max(abs(M.sum(axis=1)-1))<1e-11,"partition unity")
        req(np.max(abs(M@(zz**2+rr**2).ravel()-1))<1e-11,"circle reproduction")
        req(np.max(abs(D@(zz**2+rr**2).ravel()-2))<1e-9,"circle derivative reproduction")
        print("P",p,model_metrics(p,LAM,FINAL_C))
    req(abs(drag(FINAL_C)["Cd"]-1.0932966707463398)<1e-9,"force check")
    print("SELFTEST PASS (analytical model only)")

def main():
    ap=argparse.ArgumentParser(description=__doc__);sub=ap.add_subparsers(dest="action",required=True)
    sub.add_parser("selftest")
    s=sub.add_parser("prepare");s.add_argument("--full",type=Path,required=True);s.add_argument("--prior",type=Path,required=True);s.add_argument("--out",type=Path,required=True)
    for k in ("check","analyze","collect"):
        s=sub.add_parser(k);s.add_argument("--out",type=Path,required=True)
        if k=="collect":s.add_argument("--archive",type=Path,required=True)
    a=ap.parse_args()
    if a.action=="selftest":selftest()
    elif a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":return analyze(a.out)
    elif a.action=="collect":collect(a.out,a.archive)
    return 0

if __name__=="__main__":raise SystemExit(main())
