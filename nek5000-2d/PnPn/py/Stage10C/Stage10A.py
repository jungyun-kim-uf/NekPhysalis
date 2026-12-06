#!/usr/bin/env python3
"""Stage10A: independent, axisymmetric P8 local solved weak-form audit.
No production Nek5000 change. 0 CFD steps. Eight independent CPU workers.
Exact Stokes tests on connected 8-element patch; mature PPE is a separate
frozen continuum-PPE diagnostic, NOT the transient PLAN4 equation.
All integrals use dimensionless z/a,r/a and weight r dr dz (no 2*pi).
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","NUMEXPR_NUM_THREADS"):
    os.environ[key]="1"
import argparse, json, math, shutil, tarfile, hashlib
from pathlib import Path
import numpy as np
from scipy.linalg import eigh
from scipy.spatial import cKDTree
from numpy.polynomial.legendre import leggauss, Legendre
from scipy.interpolate import BarycentricInterpolator
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import Stage9Y as sy
import sy_regular as yr
from Stage9W_rootcause_audit import modes, shear_div_modes
HERE=Path(__file__).resolve().parent
A=sp.A; NU=sp.NU; DT=2e-5
sp.ACTIVE_HN=5
LABELS=("classical_full","classical_cut_mask","classical_cut_outer",
        "HN5_full","HN5_cut_mask","HN5_cut_outer","mature_t0p4","mature_t0p8")
def req(ok,msg):
    if not ok: raise RuntimeError(msg)
def dump(path,obj):
    Path(path).write_text(json.dumps(obj,indent=2,allow_nan=False)+"\n")
def norm(x): return float(np.linalg.norm(x))
def rms(x,w): return float(np.sqrt(np.sum(w*np.asarray(x)**2)/np.sum(w)))
def rel(x,y): return norm(x-y)/max(norm(y),1e-30)
def sha(p):return sp.sha(p)
def grid(n,lo=0.,hi=1.):
    x,w=leggauss(n);return lo+(hi-lo)*(x+1)/2,w*(hi-lo)/2
def tensor(x,r):
    X,R=np.meshgrid(x,r,indexing="ij");return X.ravel(),R.ravel()
def exact(z,r,c):
    # analytic derivatives in dimensionless coordinates, physical values.
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    s=np.hypot(z,r);req(np.all(s>1e-10),"singular exact evaluation")
    m=z/s;h=r/s
    val=np.zeros((len(s),3));ds=val.copy();th=val.copy()
    for n,(P,F) in enumerate(np.asarray(c).reshape(-1,2),1):
        # f is streamfunction radial factor; u_R=n(n+1)*f/s^2 Y,
        # u_theta=f'/s dY/dtheta.
        terms=((n+3,P/(2*(2*n+3)*(n+1))),
               (-n,P*(2*n+1)/(4*(2*n+3)*(n+1))+F*(2*n-1)/(2*(n+1))),
               (2-n,-P/(4*(n+1))-F*(2*n+1)/(2*(n+1))),
               (n+1,F/(n+1)))
        ar=sum(n*(n+1)*b*s**(k-2) for k,b in terms)*NU/A
        at=sum(k*b*s**(k-2) for k,b in terms)*NU/A
        ars=sum(n*(n+1)*b*(k-2)*s**(k-3) for k,b in terms)*NU/A
        ats=sum(k*b*(k-2)*s**(k-3) for k,b in terms)*NU/A
        L=Legendre.basis(n); scale=np.sqrt((2*n+1)/(4*np.pi))
        Y=scale*L(m);Yt=-scale*h*L.deriv()(m)
        Ytt=scale*(h*h*L.deriv(2)(m)-m*L.deriv()(m))
        ur=ar*Y;ut=at*Yt
        val[:,0]+=ur*m-ut*h;val[:,1]+=ur*h+ut*m
        ds[:,0]+=ars*Y*m-ats*Yt*h;ds[:,1]+=ars*Y*h+ats*Yt*m
        th[:,0]+=ar*Yt*m-ur*h-at*Ytt*h-ut*m
        th[:,1]+=ar*Yt*h+ur*m+at*Ytt*m-ut*h
        B=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        p=(P*s**n+B*s**(-n-1))*NU**2/A**2
        ps=(n*P*s**(n-1)-(n+1)*B*s**(-n-2))*NU**2/A**2
        val[:,2]+=p*Y;ds[:,2]+=ps*Y;th[:,2]+=p*Yt
    return val,m[:,None]*ds-h[:,None]*th/s[:,None],h[:,None]*ds+m[:,None]*th/s[:,None]
class Patch:
    def __init__(self):
        z,y=sp.nodes(8);g=z[9:];g=np.r_[0.,g]
        req(len(g)==9 and abs(g[-1]-1)<1e-14,"GLL nodes")
        self.z=np.concatenate([g+i for i in (-2,-1,0,1)]) # de-duplicate interface
        self.z=np.r_[g-2,(g-1)[1:],g[1:],(g+1)[1:]]
        self.r=np.r_[y,(g+1)[1:]]
        self.xy=np.c_[tensor(self.z,self.r)]
        self.n=len(self.xy);self.nr=len(self.r)
        self.outer=(np.isclose(abs(self.xy[:,0]),2)|np.isclose(self.xy[:,1],2))
        self.axis=np.isclose(self.xy[:,1],0);self.inside=np.hypot(*self.xy.T)<1-1e-12
        self.els=[]
        for j in range(2):
            for i in range(4):
                iz=np.arange(8*i,8*i+9);ir=np.arange(8*j,8*j+9)
                ids=(iz[:,None]*self.nr+ir[None,:]).ravel()
                x=self.z[iz];r=self.r[ir]
                e={"i":i,"j":j,"ids":ids,"x":x,"r":r,"cut":j==0 and i in (1,2),
                   "X":BarycentricInterpolator(x,np.eye(9),axis=0),
                   "R":BarycentricInterpolator(r,np.eye(9),axis=0)}
                self.els.append(e)
        self.cutids=np.unique(np.concatenate([e["ids"] for e in self.els if e["cut"]]))
        self.tree=cKDTree(self.xy)
    def basis(self,e,z,r):
        X=e["X"];R=e["R"];xx=X(z);rr=R(r)
        f=lambda a,b:np.einsum("qi,qj->qij",a,b).reshape(len(z),81)
        return f(xx,rr),f(X.derivative(z),rr),f(xx,R.derivative(r))
    def quad(self,e,kind,n):
        if kind=="native":
            z,r=tensor(e["x"],e["r"])
            q,w=grid(24,e["x"][0],e["x"][-1])
            wz=e["X"](q).T@w
            q,w=grid(24,e["r"][0],e["r"][-1])
            wr=e["R"](q).T@(w*q)
            return z,r,np.outer(wz,wr).ravel()
        if kind=="solid" and not e["cut"]:return None
        if kind=="full" or not e["cut"]:
            x,wx=grid(n,e["x"][0],e["x"][-1]);r,wr=grid(n,e["r"][0],e["r"][-1])
            z,r=tensor(x,r);return z,r,np.outer(wx,wr).ravel()*r
        # z = +/- cos(theta); split exact circle, smooth integrands.
        t,wt=grid(n,0,np.pi/2);q,wq=grid(n)
        s=np.sin(t);x=np.cos(t)*(-1 if e["i"]==1 else 1)
        lo=np.zeros_like(s) if kind=="solid" else s
        hi=s if kind=="solid" else np.ones_like(s)
        r=(lo[:,None]+(hi-lo)[:,None]*q[None,:]).ravel()
        z=np.repeat(x,n)
        wt=(wt*s*(hi-lo))[:,None]*wq[None,:]
        return z,r,wt.ravel()*r
    def parts(self,kind,n):
        for e in self.els:
            q=self.quad(e,kind,n)
            if q is None:continue
            z,r,w=q;B,DZ,DR=self.basis(e,z,r)
            # radial-vector u_r/r factor. Axis DOFs are fixed to zero.
            ratio=np.zeros_like(B)
            k=r>1e-13
            ratio[k]=B[k]/r[k,None]
            ratio[~k]=DR[~k]
            ratio[:,self.axis[e["ids"]]]=0
            yield e,z,r,w,B,DZ,DR,ratio
    def assemble(self,kind,n):
        out={name:np.zeros((self.n,self.n)) for name in ("K","M","R","Gz","Gr")}
        for e,z,r,w,B,DZ,DR,rat in self.parts(kind,n):
            ix=np.ix_(e["ids"],e["ids"]);W=w[:,None]
            for key,mat in (("K",DZ.T@(W*DZ)+DR.T@(W*DR)),
                            ("M",B.T@(W*B)),("R",rat.T@(W*rat)),
                            ("Gz",B.T@(W*DZ)),("Gr",B.T@(W*DR))):
                out[key][ix]+=mat
        return out
    def wall(self,n=96):
        # n per half of sphere; dS/(2*pi*a^2)=sin(theta)dtheta.
        t,w=grid(n,0,np.pi/2);s=np.sin(t);mu=np.r_[-np.cos(t),np.cos(t)]
        r=np.r_[s,s];w=np.tile(w*s,2)
        return mu,r,w
    def sample(self,vals,z,r):
        vals=np.asarray(vals);vector=vals.ndim==2
        if not vector:vals=vals[:,None]
        out=[np.zeros((len(z),vals.shape[1])) for _ in range(3)]
        # z=0 and r=1 ties assigned to right/top; trace values continuous,
        # derivatives one-sided per selected element.
        i=np.clip(np.floor(z+2+1e-13).astype(int),0,3)
        j=np.clip(np.floor(r+1e-13).astype(int),0,1)
        req(np.all(abs(z)<=2+1e-10) and np.all((r>=-1e-10)&(r<=2+1e-10)),"sample outside patch")
        for e in self.els:
            q=(i==e["i"])&(j==e["j"])
            if not q.any():continue
            B,DZ,DR=self.basis(e,z[q],r[q])
            for a,b in zip(out,(B,DZ,DR)):a[q]=b@vals[e["ids"]]
        return out if vector else [x[:,0] for x in out]
    def flux(self,mu,r,w,flux):
        # outward normal from fluid is -particle normal.
        out=np.zeros((self.n,flux.shape[1]))
        for e in self.els:
            if not e["cut"]:continue
            q=mu<0 if e["i"]==1 else mu>=0
            B,_,_=self.basis(e,mu[q],r[q])
            out[e["ids"]]+=B.T@(w[q,None]*flux[q])
        return out
    def exact_flux(self,c,n=96):
        mu,r,w=self.wall(n);_,dz,dr=exact(mu,r,c)
        return self.flux(mu,r,w,-(mu[:,None]*dz+r[:,None]*dr))
    def forced(self,c,kind,n):
        # independent analytic source; evaluated only in fictitious solid.
        out=np.zeros((self.n,3))
        for e,z,r,w,B,DZ,DR,rat in self.parts(kind,n):
            k=np.hypot(z,r)<1-1e-12
            if not k.any():continue
            f=yr.regular(z[k],r[k],c)[:,3:]
            # weak -lap(p)=-div(f); momentum -nu lap(u)+grad(p)=f.
            f=f*np.array([A,A,-A*A])
            out[e["ids"]]+=B[k].T@(w[k,None]*f)
        return out
    def exact_weak(self,c,n):
        # independent exact volume gradients vs independently integrated wall flux.
        # exact pressure harmonic, no physical source. outer test functions vanish.
        out=np.zeros((self.n,3))
        for e,z,r,w,B,DZ,DR,rat in self.parts("fluid",n):
            val,dz,dr=exact(z,r,c)
            tmp=DZ.T@(w[:,None]*dz)+DR.T@(w[:,None]*dr)
            tmp[:,:2]*=NU/A
            tmp[:,0]+=B.T@(w*dz[:,2])
            tmp[:,1]+=B.T@(w*(dr[:,2]+NU/A*val[:,1]/r**2))
            out[e["ids"]]+=tmp
        fl=self.exact_flux(c,max(96,2*n));fl[:,:2]*=NU/A
        out-=fl
        return {name:norm(out[~(self.outer|(self.axis if k==1 else False)),k]) for k,name in enumerate(("uz","ur","p"))}
def model(P,c,G,s0,kind):
    xy=P.xy;s=np.hypot(*xy.T);m=s>=1-1e-12;out=np.zeros((P.n,3))
    out[m]=sp.lamb(*xy[m].T,c,True)
    z,y=sp.nodes(8);X,R=np.meshgrid(z,y,indexing="ij")
    dd,ii=P.tree.query(np.c_[X.ravel(),R.ravel()])
    req(dd.max()<1e-10,"9R target geometry")
    out[ii,0:2]=np.where((np.hypot(X,R).ravel()<1-1e-12)[:,None],G@c,out[ii,:2])
    if kind=="regular":
        out[~m]=yr.regular(*xy[~m].T,c)[:,:3]
    elif kind=="surface_c2":
        out[~m,2]=yr.core_c2(*xy[~m].T,c,1.)
    elif kind=="core_c2":
        out[~m,2]=yr.core_c2(*xy[~m].T,c,s0)
    else:
        out[~m,2]=sy.core_pressure(*xy[~m].T,c,s0)
    return out
def masks(P,raw):
    fixed=np.repeat(P.outer[:,None],3,axis=1);fixed[:,1]|=P.axis
    dd,ids=P.tree.query(raw[:,4:6]/A);req(dd.max()<1e-9,"9Y mask coordinate mismatch")
    for k,row in zip(ids,raw):
        fixed[k]|=row[9:12]<.5
    return fixed
def verify_native(P,Q,raw,vals_by_probe):
    # Compare independently assembled matrix-vector products to actual 9Y MPI rows.
    # pressure and velocity weak residuals have physical scaling (a or a^2).
    dd,idx=P.tree.query(raw[:,4:6]/A);req(dd.max()<1e-9,"native control coordinates")
    ret={}
    for mode,vals in vals_by_probe.items():
        mask=raw[:,0]==mode;a=raw[mask];ii=idx[mask]
        res=np.c_[NU*A*(Q["K"]@vals[:,0])+A*A*(Q["Gz"]@vals[:,2]),
                  NU*A*((Q["K"]+Q["R"])@vals[:,1])+A*A*(Q["Gr"]@vals[:,2]),
                  A*Q["K"]@vals[:,2]]
        # assembled mass from native matrix diagonal, binvm1 is inverse assembled mass
        mass=np.diag(Q["M"])[ii]*A**3
        errs={}
        for k,(name,col) in enumerate((("uz",12),("ur",13),("p",15))):
            q=a[:,9+k]>.5
            # raw pressure probe uses pressure free mask; velocity axis excluded.
            errs[name+"_free_relative"]=rel(res[ii[q],k],a[q,col])
            errs[name+"_free_absolute"]=float(np.max(abs(res[ii[q],k]-a[q,col])))
        errs["assembled_mass_relative"]=rel(mass,1/a[:,7])
        ret[str(mode)]=errs
    return ret
def solve(A0,b,fixed,values,cutoff=1e-12):
    # symmetric diagonal scaling, explicit spectral rank truncation if needed.
    u=np.zeros(len(b));u[fixed]=values[fixed]
    i=np.flatnonzero(~fixed);K=A0[np.ix_(i,i)]
    rhs=b[i]-A0[i]@u
    d=np.diag(K);req(np.all(d>0),"nonpositive active diagonal")
    sc=1/np.sqrt(d);S=K*sc[:,None]*sc[None,:]
    lam,V=eigh((S+S.T)/2,check_finite=True)
    lim=max(lam[-1]*cutoff,0);keep=lam>lim
    req(lam[0]>-max(lam[-1]*1e-10,1e-14),"indefinite weak stiffness")
    u[i]=sc*(V[:,keep]@((V[:,keep].T@(sc*rhs))/lam[keep]))
    rr=A0[i]@u-b[i]
    return u,{"free":len(i),"retained":int(keep.sum()),"dropped":int((~keep).sum()),
              "scaled_min_eigenvalue":float(lam[0]),"scaled_max_eigenvalue":float(lam[-1]),
              "scaled_retained_condition":float(lam[-1]/lam[keep][0]),
              "scaled_full_condition":float(lam[-1]/lam[0]) if lam[0]>0 else None,
              "rank_cutoff":cutoff,"scaled_rhs_norm":norm(sc*rhs),
              "relative_free_residual":norm(sc*rr)/max(norm(sc*rhs),1e-30),
              "free_residual_norm":norm(rr),"max_abs_dof":float(np.max(abs(u))),
              "fixed_error":float(np.max(abs(u[fixed]-values[fixed])))}
def exact_solution(P,Q,c,vals,fixed,flux,force,cutoff=1e-12):
    p,pa=solve(Q["K"],flux[:,2]+force[:,2],fixed[:,2],vals[:,2],cutoff)
    fields=[None,None,p];audit={"pressure":pa}
    # Two velocity BVPs: supplied exact pressure gradient vs numerical pressure.
    exactg=np.zeros((P.n,2))
    # handled outside, using volume source projected from exact p only for CUT.
    for k,key in enumerate(("Gz","Gr")):
        K=NU/A*(Q["K"]+(Q["R"] if k==1 else 0))
        b=NU/A*flux[:,k]+force[:,k]-Q[key]@p
        fields[k],audit[("uz","ur")[k]]=solve(K,b,fixed[:,k],vals[:,k],cutoff)
    return np.stack(fields,axis=1),audit
def wall_metrics(P,vals,c,q,w,bf=None):
    mu,r,ww=P.wall(160);vv,dz,dr=P.sample(vals,mu,r)
    v9=np.c_[vv,dz[:,0]/A,dr[:,0]/A,dz[:,1]/A,dr[:,1]/A]
    trace,_=sp.wall_values(v9,mu,ww/ww.sum())
    l,_=sp.lamb_wall(mu,c,ww/ww.sum())
    pn=(mu*dz[:,2]+r*dr[:,2])/A
    target=sy.exact_wall_pn(mu,c)/A
    am=modes(pn,mu,ww);tm=shear_div_modes(trace[:,3],mu,ww)
    pe=vv[:,2]-exact(mu,r,c)[0][:,2];pe-=np.average(pe,weights=ww)
    sh=1.14*np.c_[q,np.sqrt(1-q*q)]
    sam=P.sample(vals,*sh.T)[0]
    raw=sp.raw_from_rule(q,w,*sam.T)
    ans={"Un_RMS":rms(trace[:,0],ww),"Ut_RMS":rms(trace[:,1],ww),
         "surface_vector_RMS":float(np.sqrt(np.average(trace[:,0]**2+trace[:,1]**2,weights=ww))),
         "pressure_gauge_free_RMS_vs_Lamb_Pa":rms(pe,ww),
         "normal_gradient_RMS_vs_Lamb_Pa_m":rms(pn-target,ww),
         "mean_normal_gradient_Pa_m":float(am[0]),
         "normal_gradient_modes":am.tolist(),"wall_compat_0_12_Pa_m":norm(am+tm),
         "coefficient_relative_vs_applied":norm(raw-c)/max(norm(c),1e-30),
         "wall_divergence_RMS_s_inv":rms(trace[:,5],ww),
         "shear_RMS_vs_Lamb_Pa":rms(trace[:,3]-l[:,1],ww),
         "traction_RMS_vs_Lamb_Pa":float(np.sqrt(np.average((trace[:,3]-l[:,1])**2+(trace[:,4]-l[:,2])**2,weights=ww))),
         "raw_coefficients":raw.tolist()}
    # dense maxima (exclude exact poles for derivative routines)
    mm=np.cos(np.linspace(1e-8,np.pi-1e-8,14401))
    vel=P.sample(vals,mm,np.sqrt(np.maximum(0,1-mm*mm)))[0]
    un=vel[:,0]*mm+vel[:,1]*np.sqrt(1-mm*mm)
    ut=-vel[:,0]*np.sqrt(1-mm*mm)+vel[:,1]*mm
    ans.update(max_Un=float(np.max(abs(un))),max_Ut=float(np.max(abs(ut))),
               flux_m3_s=float(2*np.pi*A*A*np.sum(ww*trace[:,0])))
    if bf is not None:
        bm,bw,bv=bf
        br=np.sqrt(1-bm*bm)
        vv,dz,dr=P.sample(vals,bm,br)
        nv,_=sp.wall_values(np.c_[vv,dz[:,0]/A,dr[:,0]/A,dz[:,1]/A,dr[:,1]/A],bm,bw/bw.sum())
        ref,_=sp.wall_values(bv,bm,bw/bw.sum())
        # columns wall_values inspect and use named existing conventions below
        ans["BF_wall_metrics"]=bf_compare(nv,ref,bw)
    return ans
def bf_compare(nv,ref,w):
    # wall_values columns: Un, Ut, gauge-free p, shear, normal traction,
    # divergence, viscous normal stress.
    p=nv[:,2]-ref[:,2];p-=np.average(p,weights=w)
    r=ref[:,2]-np.average(ref[:,2],weights=w)
    return {"pressure_RMS_Pa":rms(p,w),"pressure_relative":rms(p,w)/max(rms(r,w),1e-30),
            "shear_RMS_Pa":rms(nv[:,3]-ref[:,3],w),
            "shear_relative":rms(nv[:,3]-ref[:,3],w)/max(rms(ref[:,3],w),1e-30),
            "traction_RMS_Pa":float(np.sqrt(np.average((nv[:,3]-ref[:,3])**2+(nv[:,4]-ref[:,4])**2,weights=w))),
            "traction_relative":float(np.sqrt(np.average((nv[:,3]-ref[:,3])**2+(nv[:,4]-ref[:,4])**2,weights=w)/np.average(ref[:,3]**2+ref[:,4]**2,weights=w)))}
def volume_metrics(P,vals,c,n=32):
    # physical exterior volume RMS (dimensionless r dr dz cancels).
    acc=np.zeros(6);den=0.;pp=0.;p2=0.;pm=0.
    for e,z,r,w,B,DZ,DR,rat in P.parts("fluid",n):
        vv=B@vals[e["ids"]];dz=DZ@vals[e["ids"]];dr=DR@vals[e["ids"]]
        ex,ez,er=exact(z,r,c);err=vv-ex
        acc[:3]+=np.sum(w[:,None]*err**2,axis=0)
        acc[3]+=np.sum(w*(dz[:,0]+dr[:,1]+vv[:,1]/r)**2)/A**2
        acc[4]+=np.sum(w*np.sum((dz[:,2:]-ez[:,2:])**2+(dr[:,2:]-er[:,2:])**2,axis=1))/A**2
        acc[5]+=np.sum(w*np.sum(ex[:,:2]**2,axis=1))
        pp+=np.sum(w*err[:,2]);den+=w.sum()
    return {"exterior_volume_velocity_RMS":float(np.sqrt((acc[0]+acc[1])/den)),
            "exterior_volume_velocity_relative":float(np.sqrt((acc[0]+acc[1])/max(acc[5],1e-30))),
            "exterior_volume_pressure_gauge_free_RMS_Pa":float(np.sqrt(max(0,acc[2]/den-(pp/den)**2))),
            "exterior_volume_divergence_RMS_s_inv":float(np.sqrt(acc[3]/den)),
            "exterior_pressure_gradient_RMS_error_Pa_m":float(np.sqrt(acc[4]/den))}
def compare_matrices(P,N,F,C,S,vals,fixed):
    free=np.zeros(P.n,bool);free[P.cutids]=True
    free&=~fixed[:,2]&~P.inside
    out={}
    for k in N:
        out[k]={"partition_relative_closure":rel(C[k]+S[k],F[k]),
                "native_vs_exact_full_relative":rel(N[k],F[k])}
    out["pressure_action"]={k:norm((a["K"]@vals[:,2])[free]) for k,a in (("native",N),("exact_full",F),("fluid",C),("solid",S))}
    out["pressure_action"]["native_minus_exact_full"]=norm(((N["K"]-F["K"])@vals[:,2])[free])
    out["pressure_action"]["cut_free_rows"]=int(free.sum())
    return out
def mature_source(P,vals,n=64):
    # physical solenoidal continuum PPE: -lap(p)=rho tr(grad u)^2.
    # Gradients in z/a,r/a so no explicit a^2. No BDF/curl-curl history.
    b=np.zeros(P.n);div2=0.;vol=0.
    for e,z,r,w,B,DZ,DR,rat in P.parts("fluid",n):
        vv=B@vals[e["ids"]];dz=DZ@vals[e["ids"]];dr=DR@vals[e["ids"]]
        g=dz[:,0]**2+dr[:,1]**2+2*dz[:,1]*dr[:,0]+(vv[:,1]/r)**2
        b[e["ids"]]+=B.T@(w*g)
        div2+=np.sum(w*(dz[:,0]+dr[:,1]+vv[:,1]/r)**2)/A**2;vol+=w.sum()
    return b,float(np.sqrt(div2/vol))
def mature_solve(P,C,base,c,fixed,q,w,bf=None):
    fl=P.exact_flux(c);src,div=mature_source(P,base)
    N=P.assemble("native",9);F=P.assemble("full",24)
    out={"scope":"frozen physical continuum PPE, local outer values from 9R, exact Lamb wall Neumann; NOT actual PLAN4 or full coupled solution",
         "source_norm":norm(src),"wall_flux_norm":norm(fl[:,2]),"input_exterior_divergence_RMS":div,"variants":{}}
    fields={"baseline":base}
    out["baseline"]=wall_metrics(P,base,c,q,w,bf)
    # Fixed physical volume source/flux comparisons separate matrix, quadrature,
    # masks, and source changes. FULL + interface flux is an algebraic control,
    # not a physically valid full-domain PDE.
    variants=(
      ("NATIVE_MASK_SOURCE_NO_FLUX",N,fixed[:,2],True,False),
      ("NATIVE_MASK_SOURCE_FLUX",N,fixed[:,2],True,True),
      ("FULL_MASK_SOURCE_FLUX",F,fixed[:,2],True,True),
      ("CUT_MASK_NO_FLUX",C,fixed[:,2],True,False),
      ("CUT_MASK_ZERO_SOURCE",C,fixed[:,2],False,True),
      ("CUT_MASK",C,fixed[:,2],True,True),
      ("CUT_OUTER",C,P.outer,True,True),
      ("CUT_OUTER_ZERO_SOURCE",C,P.outer,False,True))
    for tag,Q,mask,use_src,use_flux in variants:
        rhs=(src if use_src else np.zeros(P.n))+(fl[:,2] if use_flux else 0)
        pn,pa=solve(Q["K"],rhs,mask,base[:,2])
        dp=pn-base[:,2];new=base.copy();new[:,2]=pn
        # All variants use identical cut-domain BDF2 velocity response.
        # This is only one frozen increment, not a simultaneous PPE/continuity solve.
        for k,g in enumerate(("Gz","Gr")):
            H=1.5*A/DT*C["M"]+NU/A*(C["K"]+(C["R"] if k==1 else 0))
            du,ha=solve(H,-C[g]@dp,fixed[:,k],np.zeros(P.n))
            new[:,k]+=du
            if k==0:ha0=ha
        out["variants"][tag]={"pressure_solve":pa,"velocity_response_z":ha0,"velocity_response_r":ha,
                "max_dp":float(np.max(abs(dp))),"max_du":float(np.max(abs(new[:,:2]-base[:,:2]))),
                "pressure_only_wall":wall_metrics(P,np.c_[base[:,:2],pn],c,q,w,bf),
                "response_wall":wall_metrics(P,new,c,q,w,bf)}
        fields[tag]=new
        if tag=="CUT_MASK":
            # Isolate whether the cut Helmholtz/gradient changes the velocity response.
            nn=base.copy();nn[:,2]=pn;na={}
            for k,g in enumerate(("Gz","Gr")):
                H=1.5*A/DT*N["M"]+NU/A*(N["K"]+(N["R"] if k==1 else 0))
                du,ha=solve(H,-N[g]@dp,fixed[:,k],np.zeros(P.n))
                nn[:,k]+=du;na[g]=ha
            out["native_velocity_response_to_CUT_MASK_pressure"]={"linear":na,"wall":wall_metrics(P,nn,c,q,w,bf)}
            fields["CUT_MASK_NATIVE_VELOCITY"]=nn
    return out,fields

def prepare(args):
    src,manifest,bf,com=v.verify_base(args.previous)
    P=Patch();req(P.n==561,"patch DOFs")
    out=args.out;req(not out.exists(),"output exists, choose fresh directory");out.mkdir(parents=True)
    raw=np.loadtxt(HERE/"native_9Y_control_rows.dat",ndmin=2)
    req(raw.shape==(324,17),"9Y reference rows")
    fixed=masks(P,raw)
    G=v.parse_map((src/"set.usr").read_text(),8).reshape(-1,2,10)
    s0=v.read_s0(src);q,w=np.loadtxt(src/"QH_RULE.dat").T
    c0=np.zeros(10);c0[1]=A/(NU*np.sqrt(3/(4*np.pi)))
    c1=com[-1]
    # verify exact formula and analytic derivatives against previous implementation.
    x=np.array([1.0,1.2,-1.6,0.4]);r=np.array([.1,.6,.2,1.1])
    for c in (c0,c1):
        z,dx,dy=exact(x,r,c);req(rel(z,sp.lamb(x,r,c,True))<1e-12,"analytic formula mismatch")
        h=1e-4
        fd=sum(k*sp.lamb(x+j*h,r,c,True) for j,k in zip((-2,-1,1,2),(1,-8,8,-1)))/(12*h)
        req(rel(dx,fd)<1e-8,"analytic derivative mismatch")
        fd=sum(k*sp.lamb(x,r+j*h,c,True) for j,k in zip((-2,-1,1,2),(1,-8,8,-1)))/(12*h)
        req(rel(dy,fd)<1e-8,"analytic derivative mismatch")
    native=P.assemble("native",9)
    control=verify_native(P,native,raw,{1:model(P,c0,G,s0,"base"),7:model(P,c1,G,s0,"base")})
    # Actual 9Y reference is independent native MPI evidence; fail closed on scalar/axial mismatch.
    for a in control.values():
        req(a["p_free_relative"]<2e-7 and a["uz_free_relative"]<2e-7 and a["ur_free_relative"]<2e-7
            and a["assembled_mass_relative"]<2e-7,"native row/mass reconstruction mismatch: "+str(a))
    mature={};elemids=None
    for step in (20000,40000):
        f=sp.Field(src/f"set0.f{step//10000:05d}")
        req(f.affine and f.n==9 and f.step==step,"baseline field geometry")
        vals=np.zeros((P.n,3));cnt=np.zeros(P.n);ids=[]
        for e in P.els:
            center=np.array([(e["x"][0]+e["x"][-1])/2,(e["r"][0]+e["r"][-1])/2])*A
            d,k=f.tree.query(center);req(d<1e-10,"patch element not found")
            ids.append(int(f.ids[k]))
            xy=P.xy[e["ids"]]*A
            u=f._affine_eval(np.full(81,k),xy[:,0],xy[:,1])[:,:3]
            vals[e["ids"]]+=u;cnt[e["ids"]]+=1
        vals/=cnt[:,None]
        if elemids is None:elemids=ids
        req(ids==elemids,"checkpoint geometry mismatch")
        m0,ww=sp.gauss_wall();mvv,_,_=P.sample(vals,m0,np.sqrt(1-m0*m0))
        err=float(np.max(abs(mvv-f.wall(m0)[:,:3])));req(err<1e-9,"wall reconstruction")
        mature[str(step)]={"time":f.time,"wall_reconstruction_max":err}
        np.savez(out/f"mature_{step}.npz",field=vals,coeff=com[step-1])
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    np.savez(out/"input.npz",G=G,s0=s0,q=q,w=w,c0=c0,c1=c1,fixed=fixed,xy=P.xy)
    dump(out/"preflight.json",{"scope":__doc__,"native_controls":control,"mature":mature,
         "patch_element_ids":elemids,"patch_dofs":P.n,"cut_dofs":len(P.cutids),
         "pressure_fixed_in_patch":int(fixed[:,2].sum()),"inputs_9R":len(manifest),
         "masks_scope":"archived actual masks on 2 cut elements, plus exact artificial outer boundaries; no mask assertion outside those cut elements",
         "workers":8,"steps":0,"slurm_account":"ccmt","slurm_qos":"ccmt"})
    names=["input.npz","mature_20000.npz","mature_40000.npz","bf_reference_t0p4.npz","preflight.json"]
    (out/"INPUT_SHA256.txt").write_text("".join(f"{sha(out/n)}  {n}\n" for n in names))
    print(json.dumps(json.loads((out/"preflight.json").read_text()),indent=2))
def check(out):
    for h,n in sp.readmanifest(out/"INPUT_SHA256.txt"):
        req(sha(out/n)==h,"input checksum mismatch "+n)
def worker(args):
    out=args.out;check(out)
    rank=args.rank if args.rank is not None else int(os.environ["SLURM_PROCID"])
    req(0<=rank<8,"rank range");label=LABELS[rank]
    dst=out/f"{label}.json";req(not dst.exists(),"worker output already exists")
    P=Patch()
    with np.load(out/"input.npz") as x:
        G,s0,q,w,c0,c1,fixed,xy=[x[k] for k in ("G","s0","q","w","c0","c1","fixed","xy")]
    req(np.max(abs(xy-P.xy))<1e-13,"geometry mismatch")
    s0=float(s0)
    C=P.assemble("fluid",64)
    fields={}
    if rank>=6:
        step=20000 if rank==6 else 40000
        with np.load(out/f"mature_{step}.npz") as m:base=m["field"];c=m["coeff"]
        bf=None
        if rank==6:
            with np.load(out/"bf_reference_t0p4.npz") as m:bf=tuple(m[k] for k in ("mu","w","wall"))
        report,fields=mature_solve(P,C,base,c,fixed,q,w,bf)
    else:
        c=c0 if rank<3 else c1;group=rank%3
        N=P.assemble("native",9);F=P.assemble("full",24);S=P.assemble("solid",64)
        base=model(P,c,G,s0,"base")
        report={"label":label,"exact_weak":{str(n):P.exact_weak(c,n) for n in (24,48,64)},
                "matrix_decomposition":compare_matrices(P,N,F,C,S,base,fixed),
                "cut_quadrature_K_32_vs_64":rel(P.assemble("fluid",32)["K"],C["K"]),
                "models":{},"solves":{}}
        for k in ("K","M","Gz","Gr","R"):
            req(report["matrix_decomposition"][k]["partition_relative_closure"]<1e-8,"cut partition closure "+k)
        zero=np.zeros((P.n,3));flux=P.exact_flux(c)
        for k in ("base","surface_c2","regular"):
            vals=model(P,c,G,s0,k)
            report["models"][k]={"wall":wall_metrics(P,vals,c,q,w),"volume":volume_metrics(P,vals,c)}
        if group==0:
            variants=[("NATIVE_BASE",N,base,fixed,zero,zero,1e-12),
                      ("NATIVE_CORE_C2",N,model(P,c,G,s0,"core_c2"),fixed,zero,zero,1e-12),
                      ("NATIVE_SURFACE_C2",N,model(P,c,G,s0,"surface_c2"),fixed,zero,zero,1e-12),
                      ("FULL_REGULAR_FORCED",F,model(P,c,G,s0,"regular"),fixed,zero,P.forced(c,"solid",64),1e-12)]
        elif group==1:
            variants=[("CUT_MASK_BASE",C,base,fixed,flux,zero,1e-12),
                      ("CUT_MASK_SURFACE_C2",C,model(P,c,G,s0,"surface_c2"),fixed,flux,zero,1e-12),
                      ("CUT_MASK_NO_FLUX_CONTROL",C,base,fixed,zero,zero,1e-12)]
        else:
            fm=np.repeat(P.outer[:,None],3,axis=1);fm[:,1]|=P.axis
            variants=[(f"CUT_OUTER_{cutoff:.0e}",C,base,fm,flux,zero,cutoff) for cutoff in (1e-10,1e-12,1e-14)]
        for name,Q,vals,mask,bnd,force,cutoff in variants:
            sol,au=exact_solution(P,Q,c,vals,mask,bnd,force,cutoff)
            report["solves"][name]={"linear":au,"wall":wall_metrics(P,sol,c,q,w),
                "volume":volume_metrics(P,sol,c),"scope":"decoupled Poisson then viscous BVP, not monolithic incompressible Stokes solve"}
            fields[name]=sol
    np.savez(out/f"{label}_fields.npz",xy=P.xy,**fields)
    dump(dst,report);print(label,"COMPLETE",flush=True)
def analyze(args):
    out=args.out;check(out)
    res={"scope":__doc__,"preflight":json.loads((out/"preflight.json").read_text()),"workers":{}}
    for label in LABELS:
        path=out/f"{label}.json";req(path.is_file() and (out/f"{label}_fields.npz").is_file(),"missing worker "+label)
        res["workers"][label]=json.loads(path.read_text())
    dump(out/"Stage10A_summary.json",res)
    print("8 independent workers complete; summary:",out/"Stage10A_summary.json")
def collect(args):
    out=args.out;req(not args.archive.exists(),"archive exists")
    # Include all results/logs; no original 9R or new field checkpoints.
    with tarfile.open(args.archive,"w:gz") as t:t.add(out,arcname=out.name)
    print(args.archive,args.archive.stat().st_size)
def main():
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest="cmd",required=True)
    a=s.add_parser("prepare");a.add_argument("--previous",type=Path,required=True);a.add_argument("--out",type=Path,required=True);a.set_defaults(fn=prepare)
    for cmd,fn in (("worker",worker),("analyze",analyze),("collect",collect),("check",lambda x:check(x.out))):
        a=s.add_parser(cmd);a.add_argument("--out",type=Path,required=True);a.set_defaults(fn=fn)
        if cmd=="worker":a.add_argument("--rank",type=int)
        if cmd=="collect":a.add_argument("--archive",type=Path,required=True)
    args=p.parse_args();args.fn(args)
if __name__=="__main__":main()
