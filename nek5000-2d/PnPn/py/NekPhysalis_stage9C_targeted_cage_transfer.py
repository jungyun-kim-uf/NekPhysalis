#!/usr/bin/env python3
"""Stage 9C: targeted exterior Lamb cage coverage, fixed sphere only.
Dependencies: Python 3, NumPy, SciPy; HPC uses existing verified Nek5000 tree.
No new forcing, no change to Lamb solution/extraction, pressure or core.
Two extra exterior coordinates in one candidate; gradient map unchanged.
Experimental fictitious interior target maps, NOT a proven no-slip solver.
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
N=1000
RANKS=8
MILESTONES=(1,10,100,1000)
PHASES=("PCORR_BEFORE","PCORR_AFTER","FINAL")
CASES={"QE8_CONTROL":None,"GHOST_GRAD_MOD":(1e-3,1e-2),"GHOST_GRAD_MOD_CAGE2":(1e-3,1e-2)}
CAGE_CASE="GHOST_GRAD_MOD_CAGE2"
CCMT_CASE=CAGE_CASE
PRIOR_AUDIT_SHA="e846dabe20486c6f67ee62ae44bbd09eb60a389d255b43275da7fb1447d8642e"
AUDIT_SHA="4341ebcfd6ada12c1ffef0a3ed6b537f289d95323182668817957d2e85ea1d59"
MANIFEST_SHA="0bcc66631f2ec7129541af858475132f59432e22a9e8602c2454e7e4bf4e0cad"
USR_SHA="14045fc5ee302d9200564675c2bfb6b5bdc17b9a99918d74e96bb4cbfa6a0158"
QE8_HISTORY_SHA="c1adbd124505c5bb76a5e69b4c8c4f902054dfdf65aa14bfbe72980af6ca1771"
CUT=.5
FINAL_C=np.array([[-346.82402295083017,523.9705383522437],
 [521.8392785764798,-135.2109140057381],[-204.34097835149345,22.035490694751836]])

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
def model_report():
    out={"scope":"frozen analytical nodal transfer model; not CFD; exterior all Lamb, not actual cage-only mask",
         "geometry":"[-a,0]x[0,a], [0,a]x[0,a]; GLL axial, GLJ radial",
         "coefficient_basis":"dynamic six Lamb coefficients; frozen vector used ONLY for report",
         "interior_support":"0.5<=s/a<1, radial axis component zero",
         "P6":{k:model_metrics(6,v,FINAL_C) for k,v in CASES.items()},
         "rigid_p_sweep":{str(p):model_metrics(p,None,FINAL_C) for p in (6,8,12,16,24)}}
    return out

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

def frozen_case(bb,d,c):
    """Read the actual verified XUP output polynomial; no pymech needed.
       Specific to the archived single-file FP64 7x7 axisym field.
       Cross-check output-grid interpolation against live native samples.
    """
    header=bb[:132].decode("ascii").split()
    req(header[:7]==["#std","8","7","7","1","6400","6400"]
        and abs(float(header[7])-.8)<1e-9 and header[8:12]==["40000","0","1","XUP"],
        "unexpected full checkpoint header")
    req(len(bb)==12569736 and abs(struct.unpack("<f",bb[132:136])[0]-6.54321)<1e-5,
        "unexpected checkpoint byte layout/endian")
    ids=np.frombuffer(bb,"<i4",count=6400,offset=136)
    req(np.array_equal(np.sort(ids),np.arange(1,6401)),"global element IDs")
    data=np.frombuffer(bb,"<f8",offset=136+6400*4)
    req(np.isfinite(data).all(),"nonfinite checkpoint")
    xy=data[:6400*2*49].reshape(6400,2,7,7)
    vel=data[6400*2*49:6400*4*49].reshape(6400,2,7,7)
    z,y=nodes(6); V=np.zeros((13,7,2)); cnt=np.zeros((13,7))
    err=0.; shared=0.
    for side,eid in [(-1,72),(1,73)]:
        idx=int(np.flatnonzero(ids==eid)[0])
        z0=xy[idx,0,0,:]/A; r0=xy[idx,1,:,0]/A
        nz=z[:7] if side==-1 else z[6:]
        req(max(abs(z0[0]-nz[0]),abs(z0[-1]-nz[-1]),
                abs(r0[0]),abs(r0[-1]-1))<1e-8,"output cut geometry")
        req(np.max(abs(xy[idx,0]/A-z0[None,:]))<1e-8 and
            np.max(abs(xy[idx,1]/A-r0[:,None]))<1e-8,"nonaffine output patch")
        mu=d[:,2]; mask=mu<0 if side==-1 else mu>=0
        q=mu[mask]; st=np.sqrt(np.maximum(0,1-q*q))
        v=np.einsum("qi,qj,cji->qc",weights(z0,q),weights(r0,st),vel[idx])
        err=max(err,float(np.max(abs(v-d[mask,13:15]))))
        nv=np.einsum("ki,lj,cji->klc",weights(z0,nz),weights(r0,y),vel[idx])
        iz=slice(0,7) if side==-1 else slice(6,13)
        if side==1:shared=float(np.max(abs(V[6]-nv[0])))
        V[iz]+=nv;cnt[iz]+=1
    req(err<1e-10 and shared<1e-10,"output/native crosscheck")
    V=(V/cnt[...,None]).reshape(-1,2)
    Z,R=np.meshgrid(z,y,indexing="ij"); rad=np.hypot(Z,R).ravel()
    inn=rad<1-1e-12;ext=rad>1+1e-12;supp=(rad>=CUT)&inn
    q,w=grid(512);M=trace_matrix(z,y,q)
    base=model(6,None)[2]@c
    out={"scope":"read-only full checkpoint; hypothetical substitutions are NOT CFD",
         "output_native_sample_max_abs":err,
         "shared_native_node_max_abs":shared,
         "actual_rms_Un_Ut":rms(rotate(M@V,q),w).tolist(),
         "rigid_analytical_model_rms_Un_Ut":rms(rotate(M@base,q),w).tolist(),
         "actual_minus_model_trace_rms_Un_Ut":rms(rotate(M@(V-base),q),w).tolist(),
         "actual_inside_node_max_abs":float(np.max(abs(V[inn]))),
         "exterior_nodal_actual_minus_Lamb_rms":float(np.sqrt(np.mean((V[ext]-base[ext])**2))),
         "hypothetical_interior_only_change":{}}
    for name,lam in CASES.items():
        if lam is None:continue
        G=model(6,lam)[3]
        vv=V.copy();vv[supp]=(G@c)[supp]
        out["hypothetical_interior_only_change"][name]=rms(rotate(M@vv,q),w).tolist()
    return out

def frozen_report(full):
    audit=json.loads((full/"qh_audit.json").read_text())
    result={}
    for label in ("Q48","QE8"):
        case=full/label
        c=np.asarray(audit["cases"][label]["milestones"]["40000"]["committed"]).ravel()
        result[label]=frozen_case((case/"set0.f00004").read_bytes(),
                                 native_wall(case,40000,16),c)
    return result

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

def ghost_source(lam):
    z,y,E,G=model(6,lam)
    g=G.reshape(13,7,2,6)
    lines=fdata("sn_z",z)+fdata("sn_r",y)
    for k in range(6):
        for m in range(2):
            lines+=fdata(f"((sn_map(i,j,{m+1},{k+1}),i=1,13),j=1,7)",
                         g[:,:,m,k].ravel(order="F"))
    return r"""
      subroutine sn_apply_ghost
c     Experimental SEM-compatible fictitious interior cage transfer.
c     The exterior Lamb solution and all masks are unchanged.
c     This modifies target arrays only, never vx/vy/pr.
      include 'SIZE'
      include 'TOTAL'
      integer mask_inside_u(lx1,ly1,lz1,lelv)
      integer mask_cage_u(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mask_inside_u,mask_cage_u
      real u_bc_cage(lx1,ly1,lz1,lelv)
      real v_bc_cage(lx1,ly1,lz1,lelv)
      real w_bc_cage(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ u_bc_cage,v_bc_cage,w_bc_cage
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      integer i,j,sn_e,sn_i,sn_j,sn_k,sn_m,sn_ix
      integer sn_patch(lelv),sn_l,sn_h,sn_bad,sn_fu
      real sn_z(13),sn_r(7),sn_map(13,7,2,6)
      real sn_c(6),sn_v(2),sn_s,sn_max,sn_err
      real sn_lo,sn_hi,sn_yl,sn_yh,sn_tol
      logical sn_init
      save sn_patch,sn_init
      data sn_init /.false./
"""+lines+r"""
      sn_tol=1.0d-8
      if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.
     $ lx1.ne.7.or.lx2.ne.5.or.lz1.ne.1) call exitt
      if (abs(phys_a-0.005d0).gt.1.0d-12.or.
     $ abs(phys_xp)+abs(phys_yp)+abs(phys_zp).gt.1.0d-12.or.
     $ abs(phys_up)+abs(phys_vp)+abs(phys_wp)+
     $ abs(phys_ox)+abs(phys_oy)+abs(phys_oz).gt.1.0d-12)
     $ call exitt
      if (abs(param(1)-1.0d0).gt.1.0d-12.or.
     $ abs(abs(param(2))-1.0d-4).gt.1.0d-12) call exitt
      if (.not.sn_init) then
         call izero(sn_patch,lelv)
         sn_l=0
         sn_h=0
         sn_err=0.0d0
         sn_bad=0
         do sn_e=1,nelv
            sn_lo=xm1(1,1,1,sn_e)/phys_a
            sn_hi=xm1(lx1,1,1,sn_e)/phys_a
            sn_yl=ym1(1,1,1,sn_e)/phys_a
            sn_yh=ym1(1,ly1,1,sn_e)/phys_a
            if (abs(sn_yl).gt.sn_tol.or.
     $          abs(sn_yh-1.0d0).gt.sn_tol) cycle
            if (abs(sn_lo+1.0d0).lt.sn_tol.and.
     $          abs(sn_hi).lt.sn_tol) then
               sn_patch(sn_e)=1
               sn_l=sn_l+1
            elseif (abs(sn_lo).lt.sn_tol.and.
     $          abs(sn_hi-1.0d0).lt.sn_tol) then
               sn_patch(sn_e)=2
               sn_h=sn_h+1
            else
               cycle
            endif
            if (.not.ifrzer(sn_e)) sn_bad=sn_bad+1
            do sn_j=1,ly1
            do sn_i=1,lx1
               sn_ix=sn_i+6*(sn_patch(sn_e)-1)
               sn_err=max(sn_err,
     $          abs(xm1(sn_i,sn_j,1,sn_e)/phys_a-sn_z(sn_ix)),
     $          abs(ym1(sn_i,sn_j,1,sn_e)/phys_a-sn_r(sn_j)))
            enddo
            enddo
         enddo
         sn_l=iglsum(sn_l,1)
         sn_h=iglsum(sn_h,1)
         sn_bad=iglsum(sn_bad,1)
         sn_err=glmax(sn_err,1)
         if (sn_l.ne.1.or.sn_h.ne.1.or.sn_bad.ne.0.or.
     $       sn_err.gt.sn_tol) then
            if (nid.eq.0) write(6,*) 'SN geometry mismatch',
     $        sn_l,sn_h,sn_bad,sn_err
            call exitt
         endif
         if (nid.eq.0) write(6,*) 'SN native geometry verified',
     $       sn_l,sn_h,sn_err
         sn_init=.true.
      endif
      do sn_k=1,3
         sn_c(2*sn_k-1)=s35p8(sn_k)
         sn_c(2*sn_k)=s35f8(sn_k)
      enddo
      sn_max=0.0d0
      sn_bad=0
      do sn_e=1,nelv
         if (sn_patch(sn_e).eq.0) cycle
         do sn_j=1,ly1
         do sn_i=1,lx1
            sn_ix=sn_i+6*(sn_patch(sn_e)-1)
            sn_s=sqrt(sn_z(sn_ix)**2+sn_r(sn_j)**2)
            if (sn_s.lt.0.5d0.or.
     $          sn_s.ge.1.0d0-1.0d-12) cycle
            if (mask_inside_u(sn_i,sn_j,1,sn_e).ne.1) then
               sn_bad=sn_bad+1
               cycle
            endif
            do sn_m=1,2
               sn_v(sn_m)=0.0d0
               do sn_k=1,6
                  sn_v(sn_m)=sn_v(sn_m)+sn_c(sn_k)*
     $             sn_map(sn_ix,sn_j,sn_m,sn_k)
               enddo
               if (sn_v(sn_m).ne.sn_v(sn_m).or.
     $             abs(sn_v(sn_m)).gt.10.0d0)
     $             sn_bad=sn_bad+1
            enddo
            u_bc_cage(sn_i,sn_j,1,sn_e)=sn_v(1)
            v_bc_cage(sn_i,sn_j,1,sn_e)=sn_v(2)
            w_bc_cage(sn_i,sn_j,1,sn_e)=0.0d0
            sn_max=max(sn_max,abs(sn_v(1)),abs(sn_v(2)))
         enddo
         enddo
      enddo
      sn_bad=iglsum(sn_bad,1)
      sn_max=glmax(sn_max,1)
      if (sn_bad.ne.0) then
         if (nid.eq.0) write(6,*) 'SN invalid ghost',sn_bad
         call exitt
      endif
      if (nid.eq.0) then
         open(newunit=sn_fu,file='sn_ghost_history.dat',
     $        status='unknown',position='append')
         write(sn_fu,'(I9,1x,1p2e24.15)') istep,time,sn_max
         close(sn_fu)
      endif
      return
      end
"""

DUMP_SOURCE=r"""
      subroutine sn_dump_nodes(sn_phase,sn_u,sn_v)
c     Read-only actual native nodal velocity and target diagnostic.
      include 'SIZE'
      include 'TOTAL'
      character*(*) sn_phase
      real sn_u(lx1,ly1,lz1,lelv),sn_v(lx1,ly1,lz1,lelv)
      integer es_cut(lelv)
      common /es_geom_i/ es_cut
      integer mask_inside_u(lx1,ly1,lz1,lelv)
      integer mask_cage_u(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mask_inside_u,mask_cage_u
      real u_bc_cage(lx1,ly1,lz1,lelv)
      real v_bc_cage(lx1,ly1,lz1,lelv)
      real w_bc_cage(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ u_bc_cage,v_bc_cage,w_bc_cage
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      integer sn_e,sn_i,sn_j,sn_k,sn_fu
      character*120 sn_name
      if (istep.ne.1.and.istep.ne.10.and.istep.ne.100.and.
     $    istep.ne.1000) return
      write(sn_name,'("sn_nodes_",A,"_r",I5.5,"_t",I6.6,
     $ ".dat")') trim(sn_phase),nid,istep
      open(newunit=sn_fu,file=sn_name,status='replace')
      write(sn_fu,'(A)') '# step side i j z r uz ur targetz '//
     $ 'targetr inside cage P1 F1 P2 F2 P3 F3'
      do sn_e=1,nelv
         if (es_cut(sn_e).eq.0) cycle
         do sn_j=1,ly1
         do sn_i=1,lx1
            write(sn_fu,'(4I9,1x,1p6e24.15,2I4,1x,1p6e24.15)')
     $        istep,es_cut(sn_e),sn_i,sn_j,
     $        xm1(sn_i,sn_j,1,sn_e),ym1(sn_i,sn_j,1,sn_e),
     $        sn_u(sn_i,sn_j,1,sn_e),sn_v(sn_i,sn_j,1,sn_e),
     $        u_bc_cage(sn_i,sn_j,1,sn_e),
     $        v_bc_cage(sn_i,sn_j,1,sn_e),
     $        mask_inside_u(sn_i,sn_j,1,sn_e),
     $        mask_cage_u(sn_i,sn_j,1,sn_e),
     $        (s35p8(sn_k),s35f8(sn_k),sn_k=1,3)
         enddo
         enddo
      enddo
      close(sn_fu)
      return
      end
"""

CAGE_SOURCE=r"""
      subroutine sn_extend_cage2
c     Fixed geometry only. Select both shared copies of two points.
c     Called before target seeding, mask recount and operator setup.
      include 'SIZE'
      include 'TOTAL'
      integer mask_inside_u(lx1,ly1,lz1,lelv)
      integer mask_cage_u(lx1,ly1,lz1,lelv)
      common /physalis_masks_u/ mask_inside_u,mask_cage_u
      integer i,j,e,nn,nb,nl,nr,nd
      real zz,rr,aa,tol
      aa=0.005d0
      tol=1.0d-8
      if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.
     $    lx1.ne.7.or.lx2.ne.5.or.lz1.ne.1) call exitt
      nn=0
      nb=0
      nl=0
      nr=0
      nd=0
      do e=1,nelv
      do j=1,ly1
      do i=1,lx1
         zz=xm1(i,j,1,e)/aa
         rr=ym1(i,j,1,e)/aa
         if (abs(abs(zz)-0.5d0).gt.tol.or.
     $       abs(rr-1.0d0).gt.tol) cycle
         nn=nn+1
         if (zz.lt.0.0d0) nl=nl+1
         if (zz.gt.0.0d0) nr=nr+1
         if (mask_inside_u(i,j,1,e).ne.0) nb=nb+1
         if (mask_cage_u(i,j,1,e).eq.0) nd=nd+1
         mask_cage_u(i,j,1,e)=1
      enddo
      enddo
      enddo
      nn=iglsum(nn,1)
      nb=iglsum(nb,1)
      nl=iglsum(nl,1)
      nr=iglsum(nr,1)
      nd=iglsum(nd,1)
      if (nn.ne.4.or.nl.ne.2.or.nr.ne.2.or.nb.ne.0)
     $    call exitt
      if (nd.ne.4) call exitt
      if (nid.eq.0.and.istep.le.1) write(6,*)
     $    'SN9C CAGE2 verified copies',nn,nl,nr,nd
      return
      end
"""

def patch_usr(src,lam,extra=False):
    start=src.index("      subroutine es_audit(")
    stop=src.index("      subroutine ",start+10)
    audit=src[start:stop]
    audit=once(audit,"      call es_setup\n",
               "      call es_setup\n      call sn_dump_nodes(es_phase,es_u,es_v)\n")
    audit=once(audit,"mod(istep,10000).eq.0","mod(istep,1000).eq.0")
    src=src[:start]+audit+src[stop:]
    src+="\n"+DUMP_SOURCE
    if lam is not None:
        start=src.index("      subroutine s35bd_direct_exterior_velocity_cage")
        stop=src.index("      subroutine ",start+10)
        sub=src[start:stop]
        sub=once(sub,"      call physalis_update_velocity_cage_residual\n",
                 "      call sn_apply_ghost\n      call physalis_update_velocity_cage_residual\n")
        src=src[:start]+sub+src[stop:]+"\n"+ghost_source(lam)
    if extra:
        src=once(src,"      call stage9_seed_velocity_bc\n      call stage9_recount_masks",
                 "      call sn_extend_cage2\n      call stage9_seed_velocity_bc\n      call stage9_recount_masks")
        src+="\n"+CAGE_SOURCE
    for l in (DUMP_SOURCE+(ghost_source(lam) if lam is not None else "")+
              (CAGE_SOURCE if extra else "")).splitlines():
        req(len(l)<=72 or l.startswith("c"),"new fixed-form line exceeds 72: "+l)
    return src

def patch_slurm(s):
    # exact source is verified in manifest, then surgical changes only.
    s=once(s,"#SBATCH --job-name=QI40000","#SBATCH --job-name=SN9A")
    s=once(s,"#SBATCH --ntasks=16","#SBATCH --ntasks=8")
    s=once(s,"#SBATCH --ntasks-per-node=16","#SBATCH --ntasks-per-node=8")
    s=once(s,"#SBATCH --time=12:00:00",
           "#SBATCH --account=ccmt\n#SBATCH --qos=ccmt\n#SBATCH --time=02:00:00")
    s=once(s,'== "16" ]] || fail "requires exactly 16 MPI tasks"',
           '== "8" ]] || fail "requires exactly 8 MPI tasks"')
    s=once(s,"*40000[[:space:]]*$","*1000[[:space:]]*$")
    s=once(s,"*16[[:space:]]*\\)","*8[[:space:]]*\\)")
    s=once(s,"steps=40000, ranks=16","steps=1000, ranks=8")
    s=once(s,"--mpi=pmix_v4 -n 16","--mpi=pmix_v4 -n 8")
    s=once(s,"--mpi=pmix -n 16","--mpi=pmix -n 8")
    s=once(s,"mpiexec -np 16","mpiexec -np 8")
    s=once(s,"*16([[:space:]]|$)","*8([[:space:]]|$)")
    s=once(s,"'40000 16'","'1000 8'")
    req("--partition" not in s and "ccmt" in s,"Slurm selection")
    return s

def prior_trace_report(prior_dir):
    z,y,E,G=model(6,(1e-3,1e-2))
    idx=local_map(); q,w=grid(512); M=local_trace(z,y,q)
    zz,rr=np.meshgrid(z,y,indexing="ij")
    rad=np.hypot(zz,rr).ravel()[idx]
    v,tg,inside,cage,c,shared=read_nodes(prior_dir/"GHOST_GRAD_MOD",1000,"FINAL")
    diff=v-((E+G)@c)[idx]
    new=(~inside)&(~cage)&(rad<1.14)
    req(new.sum()==2 and np.allclose(np.abs(zz.ravel()[idx][new]),.5)
        and np.allclose(rr.ravel()[idx][new],1),"unexpected prior cage/free geometry")
    def evalr(v): return rms(rotate(M@v,q),w).tolist()
    groups={"interior":inside,"cage":cage&~inside,
            "free":~(inside|cage),"free_below_q":new,
            "free_at_or_above_q":(~(inside|cage))&(~new)}
    return {"scope":"fixed Stage9B numerical field, not a coupled prediction",
            "actual_RMS":evalr(v),"model_RMS":evalr(v-diff),
            "difference_RMS":evalr(diff),
            "groups":{k:{"local_count":int(m.sum()),"error_trace_RMS":evalr(diff*m[:,None]),
                "hypothetical_RMS_if_group_matches_model":evalr(v-diff*m[:,None])}
                for k,m in groups.items()},
            "new_coordinates_over_a":np.c_[zz.ravel()[idx],rr.ravel()[idx]][new].tolist(),
            "old_cut_element_cage_max_radius":float(rad[cage].max()),
            "new_radius":float(rad[new].max()),"q_over_a":1.14}

def prepare(a):
    full=a.full.resolve(); src=full/"QE8"; out=a.out.resolve()
    req(not out.exists(),"new output directory required")
    req(out!=full and out not in full.parents and full not in out.parents,
        "output must not overlap full run")
    verify(full/"qh_audit.json",AUDIT_SHA)
    verify(src/"QH_INPUT_SHA256.txt",MANIFEST_SHA)
    audit=json.loads((full/"qh_audit.json").read_text())
    req(audit["full_run_pass"] and audit["Q48_control_pass"],"full gate")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 16","full completion")
    files=manifest(src/"QH_INPUT_SHA256.txt")
    for name,h in files.items(): verify(src/name,h)
    verify(src/"set.usr",USR_SHA)
    verify(src/"ne_coeff_history.dat",QE8_HISTORY_SHA)
    original=(src/"set.usr").read_text()
    req("stage9_cage_mode = 1008" in original,"unexpected cage topology")
    req("phys_replay_enabled=0" in original and "stage23_freeze = 0" in original,
        "unexpected replay/freeze")
    par=once((src/"set.par").read_text(),"numSteps = 40000","numSteps = 1000")
    par=once(par,"writeInterval = 10000","writeInterval = 1000")
    req("startFrom" not in par and "dt = 2.0e-5" in par,"cold-start time")
    size=once((src/"SIZE").read_text(),"parameter (lpmin=16)","parameter (lpmin=8)")
    slurm=patch_slurm((src/"set.slurm").read_text())
    verify(a.prior/"sn_audit.json",PRIOR_AUDIT_SHA)
    prior=json.loads((a.prior/"sn_audit.json").read_text())
    req(prior["control_reproduction_pass"] and all(x["implementation_checks_pass"] for x in prior["cases"].values()),"Stage9B implementation gate")
    # Validate all source transformations before creating cases.
    source_hashes={"QE8_CONTROL":"35a9ee9206da7d3e3db6d8feb161dbb6d8e4a0fb87fb77bd7874573c8656835a",
                   "GHOST_GRAD_MOD":"5bb3a78d3ce6104b600fbcb8eb600b108a8edbe25cdc86346199271cd62884de"}
    sources={}
    for key,h in source_hashes.items():
        p=a.prior/key/"set.usr"
        verify(p,h)
        sources[key]=p.read_text()
    sources[CAGE_CASE]=once(sources["GHOST_GRAD_MOD"],
        "      call stage9_seed_velocity_bc\n      call stage9_recount_masks",
        "      call sn_extend_cage2\n      call stage9_seed_velocity_bc\n      call stage9_recount_masks")+"\n"+CAGE_SOURCE
    req(all(len(l)<=72 or l.startswith("c") for l in CAGE_SOURCE.splitlines()),"fixed-form CAGE2")
    req(sources[CAGE_CASE].replace("      call sn_extend_cage2\n","",1).removesuffix("\n"+CAGE_SOURCE)
        ==sources["GHOST_GRAD_MOD"],"unexpected MOD source changes")
    verify(a.prior/"GHOST_GRAD_MOD/sn_ghost_map.npz","40d225bd0760cf43161874fc4889f415f198cff8cbc950f7e972277cca26897d")
    report=model_report()
    trace_report=prior_trace_report(a.prior)
    frozen=frozen_report(full)
    ref=np.loadtxt(src/"ne_coeff_history.dat",ndmin=2)
    req(ref.shape==(120003,8) and np.isfinite(ref).all(),"full reference history")
    ref=ref[ref[:,0]<=N]
    req(ref.shape==(3003,8),"reference prefix")
    out.mkdir(parents=True)
    meta={"scope":"three 1000-step cold starts; QE8 baseline, GRAD_MOD repeat, GRAD_MOD with two extra exterior cage points",
        "steps":N,"ranks":RANKS,"dt":DT,"source":str(full),
        "source_manifest_sha":MANIFEST_SHA,"source_usr_sha":USR_SHA,
        "cases":CASES,"production_ready":False,
        "only_algorithm_change":"GRAD_MOD ghost map unchanged; CAGE2 alone adds two physical exterior coordinates to velocity mask; no pressure, core or Lamb changes"}
    dump(out/"QH_PAIR.json",meta)
    dump(out/"sn_model.json",report)
    dump(out/"sn_stage9b_reference.json",prior)
    dump(out/"sn_prior_trace_report.json",trace_report)
    dump(out/"sn_frozen.json",frozen)
    for name,lam in CASES.items():
        case=out/name; case.mkdir()
        for rel in files:
            if rel in ("set.usr","set.par","SIZE","set.slurm","QH_READY"):
                continue
            p=case/rel; p.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,p)
        (case/"set.usr").write_text(sources[name])
        (case/"set.par").write_text(par)
        (case/"SIZE").write_text(size)
        job=once(slurm,"#SBATCH --job-name=SN9A","#SBATCH --job-name=SN9C_"+name)
        if name!=CCMT_CASE:
            job=once(job,"#SBATCH --account=ccmt\n#SBATCH --qos=ccmt\n","")
        req("--partition" not in job and (("--account=ccmt" in job)==(name==CCMT_CASE)),
            "unexpected scheduler selection")
        (case/"set.slurm").write_text(job)
        (case/"QH_READY").write_text(name+" 1000 steps 8 MPI\n")
        np.savetxt(case/"sn_QE8_full_reference_prefix.dat",ref,fmt="%.17e")
        (case/"sn_source.diff").write_text("".join(__import__("difflib").unified_diff(
            original.splitlines(True),sources[name].splitlines(True),
            fromfile="original_QE8",tofile=name)))
        if lam is not None:
            mapfile=a.prior/"GHOST_GRAD_MOD/sn_ghost_map.npz"
            verify(mapfile,"40d225bd0760cf43161874fc4889f415f198cff8cbc950f7e972277cca26897d")
            shutil.copy2(mapfile,case/"sn_ghost_map.npz")
        subprocess.run(["bash","-n",str(case/"set.slurm")],check=True)
        make_manifest(case)
        for rel,h in files.items():
            if rel not in ("set.usr","set.par","SIZE","set.slurm","QH_READY"):
                verify(case/rel,h)
    for name in CASES:
        case=out/name
        for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items(): verify(case/rel,h)
    (out/"QH_PAIR_READY").write_text(sha(out/"QH_PAIR.json")+"\n")
    print("READY",out,":",", ".join(CASES))
    print("8 ranks each; ccmt only:",CCMT_CASE,"; all others default account/QoS/partition.")
    print(json.dumps(report["P6"],indent=2))

def read_nodes(case,step,phase):
    paths=sorted(case.glob(f"sn_nodes_{phase}_r*_t{step:06d}.dat"))
    req(len(paths)==RANKS,f"{phase}/{step}: expected {RANKS} rank files, got {len(paths)}")
    rows=[]
    for p in paths:
        text=[l for l in p.read_text().splitlines() if l.strip() and not l.startswith("#")]
        if text: rows.append(np.loadtxt(text,ndmin=2))
    req(bool(rows),"missing native nodes")
    d=np.vstack(rows)
    req(d.shape==(98,18) and np.isfinite(d).all(),"native nodal shape")
    req(np.all(d[:,0]==step),"wrong step")
    req(np.max(abs(d[:,12:18]-d[0,12:18]))<1e-9,"coefficients differ across nodes")
    z,y=nodes(6)
    vv=np.zeros((2,7,7,2)); tg=vv.copy()
    inside=np.zeros((2,7,7),bool); cage=inside.copy()
    filled=np.zeros((2,7,7),int)
    for row in d:
        side,i,j=map(int,row[1:4])
        req(side in (-1,1) and 1<=i<=7 and 1<=j<=7,"node index")
        ss=0 if side==-1 else 1; ii=i-1; jj=j-1
        req(max(abs(row[4]/A-z[ii+6*ss]),abs(row[5]/A-y[jj]))<1e-8,
            "actual native geometry differs from model")
        req(row[10] in (0,1) and row[11] in (0,1),"mask value")
        vv[ss,ii,jj]=row[6:8];tg[ss,ii,jj]=row[8:10]
        inside[ss,ii,jj]=bool(row[10]);cage[ss,ii,jj]=bool(row[11])
        filled[ss,ii,jj]+=1
    req(np.all(filled==1),"missing/duplicate native nodes")
    shared={"velocity_max_abs":float(np.max(abs(vv[0,-1]-vv[1,0]))),
            "target_max_abs":float(np.max(abs(tg[0,-1]-tg[1,0]))),
            "mask_mismatch_count":int(np.sum(inside[0,-1]!=inside[1,0])+
                                      np.sum(cage[0,-1]!=cage[1,0]))}
    return vv.reshape(-1,2),tg.reshape(-1,2),inside.ravel(),cage.ravel(),d[0,12:18],shared

def local_map():
    return np.r_[np.arange(49),np.arange(42,91)]

def local_trace(z,y,mu):
    r=np.sqrt(np.maximum(0,1-mu*mu));M=np.zeros((len(mu),98))
    for i,mask in [(0,mu<0),(1,mu>=0)]:
        M[np.ix_(mask,np.arange(49*i,49*(i+1)))]=np.einsum("qi,qj->qij",
             weights(z[6*i:6*i+7],mu[mask]),weights(y,r[mask])).reshape(mask.sum(),49)
    return M

def history(case):
    d=np.loadtxt(case/"ne_coeff_history.dat",ndmin=2)
    req(d.shape==(3003,8) and np.isfinite(d).all(),"coefficient history shape")
    req(np.array_equal(d[:,0],np.repeat(np.arange(N+1),3)) and
        np.array_equal(d[:,1],np.tile([1,2,3],N+1)),"coefficient history coverage")
    req(np.max(abs(d[:,2]-DT*d[:,0]))<1e-10 and
        np.max(abs(d[:,3]-.01))<1e-13,"coefficient time/beta")
    raw=d[:,4:6].reshape(-1,6); com=d[:,6:8].reshape(-1,6)
    prev=np.vstack([np.zeros((1,6)),com[:-1]])
    err=np.max(np.linalg.norm(com-.99*prev-.01*raw,axis=1)/
                  np.maximum(np.linalg.norm(com,axis=1),1))
    req(err<1e-10,"relaxation recurrence")
    return raw,com,float(err)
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

def analyze_case(case,lam):
    req((case/"QH_COMPLETE").read_text().strip()=="1000 8","incomplete run")
    log=(case/"qh_runtime.log").read_text()
    req(re.search(r"Number of MPI ranks\s*:\s*8\b",log) and
        "run successful: dying" in log.lower() and
        re.search(r"Mesh check complete for\s+6400 elements",log,re.I) and
        "QG RULE QE8" in log and
        not re.search(r"\bNaN\b|[+-]Infinity\b",log,re.I),"runtime gate")
    if case.name==CAGE_CASE:
        req("SN9C CAGE2 verified copies" in log,"missing CAGE2 runtime verification")
    raw,com,err=history(case)
    d=np.loadtxt(case/"stage37_convergence_history.dat",ndmin=2)
    req(d.shape==(N,13) and np.isfinite(d).all() and
        np.array_equal(d[:,0],np.arange(1,N+1)),"convergence coverage")
    req(np.max(abs(d[:,1]-DT*d[:,0]))<1e-9,"time coverage")
    z,y,E,G=model(6,lam)
    q,w=grid(512); M=local_trace(z,y,q)
    qd=np.cos(np.linspace(np.pi,0,4097)); Md=local_trace(z,y,qd)
    idx=local_map();E=E[idx];G=G[idx]
    # local duplicated-element representation; distribute shared-node derivative
    # by using the actual local element polynomial on each side.
    D=radial_trace_matrix(z,y,q)
    DL=np.zeros((len(q),98))
    DL[q<0,:49]=D[q<0,:49]
    DL[q>=0,49:]=D[q>=0,42:]

    # Existing surface history provides independent 128 GL + 3 point check.
    surf={}
    for l in (case/"es_surface_history.dat").read_text().splitlines():
        v=l.split(); req(len(v)==13,"surface history columns")
        ph=v[0]; row=np.array([float(x) for x in v[1:]])
        req(np.isfinite(row).all(),"nonfinite surface data")
        key=(int(row[0]),ph);req(key not in surf,"duplicate surface phase")
        surf[key]=row
    req(set(surf)=={(s,p) for s in range(1,N+1) for p in PHASES},
        "surface phase coverage")
    q0,w0=leggauss(128); M0=local_trace(z,y,q0)
    out={"completed":True,"run_completed":True,"coefficient_recurrence_error":err,
         "CFL_max":float(np.max(d[:,10])),"cage_U_final":float(d[-1,5]),
         "cage_P_final":float(d[-1,6]),"exterior_div_diagnostic_max":float(np.max(abs(d[:,7]))),
         "Cd_final":drag(com[-1]),"milestones":{}}
    out["extraction_replay"]=extraction_replay(case,raw)
    samples=np.loadtxt(case/"ne_samples_qe8.dat",ndmin=2)
    b=samples[samples[:,0]==N]; b=b[b[:,1].argsort()]
    x,w=b[:,3],b[:,4]
    pred=lamb(1.14*x,1.14*np.sqrt(np.maximum(0,1-x*x)),com[-1],pressure=True)
    vr=rotate(b[:,8:10]-pred[:,:2],x)
    pp=b[:,10]-pred[:,2]; pp-=np.average(pp,weights=w)
    out["final_common_QE8_extraction_matching"]={
        "Un_Ut_RMS":rms(vr,w).tolist(),
        "pressure_gaugefree_RMS":float(np.sqrt(np.average(pp**2,weights=w))),
        "scope":"same extraction nodes; committed coefficients, not independent BF reference"}
    ref=np.loadtxt(case/"sn_QE8_full_reference_prefix.dat",ndmin=2)
    req(ref.shape==(3003,8),"reference prefix shape")
    for key,arr,cols in [("raw",raw,slice(4,6)),("committed",com,slice(6,8))]:
        rr=ref[:,cols].reshape(-1,6)
        out[f"vs_full_16rank_QE8_{key}_max_scaled"]=float(np.max(
            np.linalg.norm(arr-rr,axis=1)/np.maximum(np.linalg.norm(rr,axis=1),1)))
    if lam is not None:
        gh=np.loadtxt(case/"sn_ghost_history.dat",ndmin=2)
        req(gh.shape[1]==3 and np.isfinite(gh).all(),"ghost history")
        out["missing_ghost_update_steps"]=sorted(set(range(N+1))-set(gh[:,0].astype(int)))
        out["ghost_update_coverage_pass"]=not out["missing_ghost_update_steps"]
        out["max_abs_ghost_target"]=float(np.max(gh[:,2]))
    ghost_errors=[]
    for step in MILESTONES:
        phases={}; actual={}
        for ph in PHASES:
            v,tg,inside,cage,c,mismatch=read_nodes(case,step,ph)
            u=rotate(M@v,q); dense=rotate(Md@v,qd)
            predicted=rotate(M@(E@c+G@c),q)
            # Reproduce old surface diagnostic using actual native nodes.
            old=rms(rotate(M0@v,q0),w0)
            req(np.max(abs(old-surf[(step,ph)][2:4]))<2e-9,
                "native trace does not reproduce old surface audit")
            zz,rr=np.meshgrid(z,y,indexing="ij")
            new=(np.abs(np.abs(zz.ravel()[idx])-.5)<1e-8)&(np.abs(rr.ravel()[idx]-1)<1e-8)
            req(new.sum()==2 and not np.any(inside[new]),"CAGE2 surface element geometry")
            extra=case.name==CAGE_CASE
            req(np.all(cage[new]) if extra else not np.any(cage[new]),
                "CAGE2 mask not as requested")
            if extra:
                req(np.max(abs(tg[new]-(E@c)[new]))<1e-9,
                    "CAGE2 analytical target mismatch")
            constrained=inside|cage
            req(np.any(constrained) and np.any(~constrained),"mask coverage")
            resid=v-tg
            phase={"Un_rms":float(rms(u,w)[0]),"Ut_rms":float(rms(u,w)[1]),
                "Un_sample_max":float(np.max(abs(dense[:,0]))),
                "Ut_sample_max":float(np.max(abs(dense[:,1]))),
                "signed_Un_mean":float(np.dot(w,u[:,0])/sum(w)),
                "analytical_nodal_model_Un_Ut_rms":rms(predicted,w).tolist(),
                "actual_minus_model_trace_rms":rms(u-predicted,w).tolist(),
                "physical_radial_gradient_error_Un_Ut_rms_per_s":
                    (rms(rotate(DL@v-lamb_radial(q,c),q),w)/A).tolist(),

                "constrained_node_target_max_abs":float(np.max(abs(resid[constrained]))),
                "constrained_node_trace_contribution_rms":
                    rms(rotate(M@(resid*constrained[:,None]),q),w).tolist(),
                "free_node_trace_contribution_rms":
                    rms(rotate(M@(v*(~constrained)[:,None]),q),w).tolist(),
                "shared_node_checks":mismatch,
                "inside_count":int(inside.sum()),"cage_count":int(cage.sum()),
                "coefficient_at_phase":c.tolist(),
                "CAGE2_selected_mask":cage[new].astype(int).tolist(),
                "CAGE2_target_residual_max":float(np.max(abs(resid[new]))),
                "actual_minus_model_interior_trace_rms":rms(rotate(M@((v-(E+G)@c)*inside[:,None]),q),w).tolist(),
                "actual_minus_model_cage_trace_rms":rms(rotate(M@((v-(E+G)@c)*(cage&~inside)[:,None]),q),w).tolist(),
                "actual_minus_model_free_trace_rms":rms(rotate(M@((v-(E+G)@c)*(~constrained)[:,None]),q),w).tolist()}
            # Verify that all eligible interior nodes actually got the intended map.
            s=np.hypot(*np.meshgrid(z,y,indexing="ij")).ravel()[idx]
            supp=(s>=CUT)&(s<1-1e-12)
            if lam is not None:
                req(np.all(inside[supp]),"ghost support is not interior")
                phase["ghost_target_map_error"]=float(np.max(abs(tg[supp]-(G@c)[supp])))
                ghost_errors.append(phase["ghost_target_map_error"])
                phase["ghost_target_map_pass"]=phase["ghost_target_map_error"]<1e-9
            phases[ph]=phase;actual[ph]=u
        phases["pointwise_PCORR_delta_rms"]=rms(actual["PCORR_AFTER"]-actual["PCORR_BEFORE"],w).tolist()
        phases["pointwise_POST_delta_rms"]=rms(actual["FINAL"]-actual["PCORR_AFTER"],w).tolist()
        phases["Cd"]=drag(com[step])
        out["milestones"][str(step)]=phases
    if lam is not None:
        out["ghost_target_max_sampled_map_error"]=max(ghost_errors)
        out["ghost_target_consistency_pass"]=max(ghost_errors)<1e-9
    d=native_wall(case,N,RANKS);w=d[:,3];x=d[:,2];st=np.sqrt(np.maximum(0,1-x*x))
    pp=d[:,8]-d[:,9];pp-=np.average(pp,weights=w)
    out["actual_native_wall_diagnostics"]={
        "SEM_minus_Lamb_pressure_gf_rms":float(np.sqrt(np.average(pp*pp,weights=w))),
        "SEM_wall_shear_rms":float(np.sqrt(np.average(d[:,10]**2,weights=w))),
        "SEM_strong_div_rms":float(np.sqrt(np.average(d[:,12]**2,weights=w))),
        "Lamb_wall_max_abs":float(np.max(abs(d[:,6:8]))),
        "raw_SEM_traction_Cd_pressure":float(-4*np.dot(w,d[:,8]*x)),
        "raw_SEM_traction_Cd_viscous":float(4*np.dot(w,(d[:,11]+d[:,8])*x-d[:,10]*st)),
        "scope":"raw SEM traction diagnostics, not validated physical force"}
    final=out["milestones"]["1000"]["FINAL"]
    out["numerical_no_slip_initial_gate"]=bool(final["Un_rms"]<=1e-4 and final["Ut_rms"]<=1e-4
         and final["Un_sample_max"]<=1e-3 and final["Ut_sample_max"]<=1e-3)
    out["smoke_CFL_pass"]=out["CFL_max"]<=.5
    out["implementation_checks_pass"]=bool(out["extraction_replay"]["pass"] and out["smoke_CFL_pass"]
      and out["actual_native_wall_diagnostics"]["Lamb_wall_max_abs"]<=1e-10
      and (lam is None or (out["ghost_update_coverage_pass"] and out["ghost_target_consistency_pass"])))
    return out
def analyze(a):
    root=a.out.resolve()
    verify(root/"QH_PAIR.json",(root/"QH_PAIR_READY").read_text().strip())
    results={}
    for name,lam in CASES.items():
        case=root/name
        try:
            for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items():
                verify(case/rel,h)
            results[name]=analyze_case(case,lam)
        except Exception as e:
            marker=case/"QH_COMPLETE"
            results[name]={"completed":False,"run_completed":marker.is_file() and
                marker.read_text().strip()=="1000 8","error":str(e)}
            traceback.print_exc()
    ctl=results["QE8_CONTROL"]
    control_pass=bool(ctl.get("completed") and ctl.get("implementation_checks_pass")
        and ctl["vs_full_16rank_QE8_raw_max_scaled"]<=1e-3
        and ctl["vs_full_16rank_QE8_committed_max_scaled"]<=1e-3)
    for name,d in results.items():
        if d.get("completed") and ctl.get("completed"):
            f=d["milestones"]["1000"]["FINAL"]
            b=ctl["milestones"]["1000"]["FINAL"]
            d["relative_to_control"]={k:f[k]/max(b[k],1e-30)
                                    for k in ("Un_rms","Ut_rms","Un_sample_max","Ut_sample_max")}
            d["Cd_relative_change_vs_control"]=(d["Cd_final"]["Cd"]/ctl["Cd_final"]["Cd"]-1)
            d["both_rms_improved"]=f["Un_rms"]<b["Un_rms"] and f["Ut_rms"]<b["Ut_rms"]
            dd=d["actual_native_wall_diagnostics"]; bb=ctl["actual_native_wall_diagnostics"]
            d["physical_smoke_guards"]={
              "pressure_mismatch_not_worse_than_control_10pct":
                  dd["SEM_minus_Lamb_pressure_gf_rms"]<=1.1*bb["SEM_minus_Lamb_pressure_gf_rms"],
              "strong_div_not_worse_than_control_10pct":
                  dd["SEM_strong_div_rms"]<=1.1*bb["SEM_strong_div_rms"]}
            d["short_no_slip_gate_pass"]=bool(control_pass and d["implementation_checks_pass"]
                and d["numerical_no_slip_initial_gate"] and all(d["physical_smoke_guards"].values()))
    mod=results["GHOST_GRAD_MOD"]
    cand=results[CAGE_CASE]
    prior=json.loads((root/"sn_stage9b_reference.json").read_text())
    reference=prior["cases"]["GHOST_GRAD_MOD"]["milestones"]["1000"]["FINAL"]
    repeat_pass=False
    if mod.get("completed"):
        mf=mod["milestones"]["1000"]["FINAL"]
        mod["vs_prior_MOD_final_RMS_relative_difference"]={
            k:abs(mf[k]-reference[k])/max(reference[k],1e-30)
            for k in ("Un_rms","Ut_rms")}
        repeat_pass=bool(mod["implementation_checks_pass"] and
            max(mod["vs_prior_MOD_final_RMS_relative_difference"].values())<=.01)
    if mod.get("completed") and cand.get("completed"):
        mf=mod["milestones"]["1000"]["FINAL"]
        cf=cand["milestones"]["1000"]["FINAL"]
        cand["relative_to_repeated_MOD"]={k:cf[k]/max(mf[k],1e-30)
            for k in ("Un_rms","Ut_rms","Un_sample_max","Ut_sample_max")}
        cand["both_rms_improved_vs_MOD"]=all(cand["relative_to_repeated_MOD"][k]<1
            for k in ("Un_rms","Ut_rms"))
        md=mod["actual_native_wall_diagnostics"]
        cd=cand["actual_native_wall_diagnostics"]
        cand["physical_guards_vs_repeated_MOD"]={
            k:cd[k]<=1.1*md[k] for k in
            ("SEM_minus_Lamb_pressure_gf_rms","SEM_strong_div_rms")}
        cand["short_no_slip_gate_pass"]=bool(cand["short_no_slip_gate_pass"] and repeat_pass
            and all(cand["physical_guards_vs_repeated_MOD"].values()))
    out={"scope":"1000-step transient experimental comparison, no production decision",
         "MOD_repeat_pass":repeat_pass,
         "cases":results,"control_reproduction_pass":control_pass,
         "physical_improvement_proven":False,"ready_for_production":False}
    dump(root/"sn_audit.json",out)
    print("case                     Un RMS        Ut RMS       Cd")
    for name,d in results.items():
        if not d.get("completed"): print(name,"FAIL",d.get("error"));continue
        f=d["milestones"]["1000"]["FINAL"]
        print(f'{name:22s} {f["Un_rms"]:12.5e} {f["Ut_rms"]:12.5e} {d["Cd_final"]["Cd"]:12.7f}')
    print("Report:",root/"sn_audit.json")
    return 0 if all(d.get("completed") for d in results.values()) else 2
def collect(a):
    root=a.out.resolve(); archive=a.archive.resolve()
    req(not archive.exists(),"archive already exists")
    req(root.is_dir(),"missing output")
    with tarfile.open(archive,"w:gz") as t:
        t.add(Path(__file__).resolve(),arcname=Path(__file__).name)
        for p in root.glob("*"):
            if p.is_file():t.add(p,arcname=str(Path(root.name)/p.name))
        for name in CASES:
            case=root/name
            if not case.is_dir():continue
            for p in sorted(case.iterdir()):
                if not p.is_file():continue
                if p.name.startswith(("sn_","es_","ne_","stage37_","qh_","slurm_","QH_")) or p.name in (
                    "SIZE","STAGE12","set.usr","set.par","set.slurm"):
                    t.add(p,arcname=str(Path(root.name)/name/p.name))
    print(archive,archive.stat().st_size)
def selftest():
    r=model_report()
    ref=drag(FINAL_C)
    req(abs(ref["Cd"]-1.0932966707463398)<1e-9,"force crosscheck")
    q,w=grid(64)
    req(np.max(abs(lamb(q,np.sqrt(1-q*q),FINAL_C)))<1e-12,"Lamb wall")
    for p in (6,8,12,16,24):
        z,y=nodes(p)
        M=trace_matrix(z,y,q)
        req(np.max(abs(M.sum(axis=1)-1))<1e-11,"partition unity")
        zz,rr=np.meshgrid(z,y,indexing="ij")
        req(np.max(abs(M@(zz**2+rr**2).ravel()-1))<1e-11,"circle polynomial reproduction")
        D=radial_trace_matrix(z,y,q)
        req(np.max(abs(D@(zz**2+rr**2).ravel()-2))<1e-9,"radial derivative polynomial reproduction")
    for name,lam in CASES.items():
        if lam is None:continue
        z,y,E,G=model(6,lam)
        c=np.arange(1.,7.)
        req(np.allclose(G@(2*c),2*(G@c),rtol=1e-13,atol=1e-14),"linear ghost map")
        req(r["P6"][name]["Ut_rms"]<r["P6"]["QE8_CONTROL"]["Ut_rms"],"model tangent")
        req(r["P6"][name]["Un_rms"]<r["P6"]["QE8_CONTROL"]["Un_rms"],"model normal")
        ghost_source(lam)
    print(json.dumps(r,indent=2))
    req(all(len(l)<=72 or l.startswith("c") for l in CAGE_SOURCE.splitlines()),"fixed form cage")
    print("SELFTEST PASS: frozen analytical model only, no Nek/MPI execution")
def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="action",required=True)
    sub.add_parser("selftest")
    q=sub.add_parser("frozen");q.add_argument("--full",type=Path,required=True);q.add_argument("--report",type=Path)
    q=sub.add_parser("prepare");q.add_argument("--full",type=Path,required=True);q.add_argument("--prior",type=Path,required=True);q.add_argument("--out",type=Path,required=True)
    q=sub.add_parser("check");q.add_argument("--out",type=Path,required=True)
    q=sub.add_parser("analyze");q.add_argument("--out",type=Path,required=True)
    q=sub.add_parser("collect");q.add_argument("--out",type=Path,required=True);q.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.action=="selftest":selftest()
    elif a.action=="frozen":
        verify(a.full/"qh_audit.json",AUDIT_SHA)
        r=frozen_report(a.full)
        if a.report:dump(a.report,r)
        print(json.dumps(r,indent=2))
    elif a.action=="prepare":prepare(a)
    elif a.action=="check":
        verify(a.out/"QH_PAIR.json",(a.out/"QH_PAIR_READY").read_text().strip())
        for name in CASES:
            case=a.out/name
            for rel,h in manifest(case/"QH_INPUT_SHA256.txt").items(): verify(case/rel,h)
            print(name,"CHECKSUM PASS")

    elif a.action=="analyze":return analyze(a)
    elif a.action=="collect":collect(a)
    return 0
if __name__=="__main__":
    raise SystemExit(main())
