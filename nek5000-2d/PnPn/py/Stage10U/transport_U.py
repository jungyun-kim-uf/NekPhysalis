#!/usr/bin/env python3
"""Stage10U: independent forced spherical Stokes transport diagnostic, no CFD changes."""
import argparse,json,os,multiprocessing as mp
from concurrent.futures import ProcessPoolExecutor
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from scipy.interpolate import CubicSpline
from numpy.polynomial.legendre import Legendre
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
from model_O import rule,extract,wall_errors,errors
sp.ACTIVE_HN=5
N=np.arange(1,6); L=N*(N+1)
A=sp.A; NU=sp.NU; PS=NU/A; FS=A*A/NU
BF_HASH="0d061ca9bbdabc68fb7872b6bf447dfd14a84925c0e85a9e5469e4be942b53f6"
QS=(1.10,1.12,1.14,1.16,1.18,1.20)
def basis(m):
    st=np.sqrt(1-m*m)
    Y=np.array([np.sqrt((2*n+1)/(4*np.pi))*Legendre.basis(n)(m) for n in N]).T
    D=np.array([-np.sqrt((2*n+1)/(4*np.pi))*st*Legendre.basis(n).deriv()(m) for n in N]).T
    return Y,D
def project(m,w,ur,ut):
    Y,D=basis(m)
    return np.stack([2*np.pi*Y.T@(w*ur),2*np.pi*D.T@(w*ut)/L],axis=1)
def ode(x,state,force):
    U,V,W,P=state.reshape(5,4).T
    fr,ft=force(x).T
    return np.stack([(L*V-2*U)/x,W,ft+P/x-2*W/x+L*V/x**2-2*U/x**2,
                     L*(W/x+(V-U)/x**2)-fr],axis=1).ravel()
def integrate(force):
    sol=solve_ivp(lambda x,y:ode(x,y,force),(1.,1.2),np.zeros(20),
                  rtol=2e-10,atol=2e-12,max_step=.0025,dense_output=True)
    if not sol.success:raise RuntimeError(sol.message)
    return lambda x:sol.sol(x).reshape((5,4)+np.shape(x))
def particular(m,s):
    Y,D=basis(m);st=np.sqrt(1-m*m)
    ur=Y@s[:,0];ut=D@s[:,1]
    return np.c_[m*ur-st*ut,st*ur+m*ut,PS*(Y@s[:,3])]
def particular_points(xy,sol):
    q=np.linalg.norm(xy,axis=1); m=xy[:,0]/q; st=xy[:,1]/q
    Y,D=basis(m); s=sol(q)
    ur=np.einsum("ij,ji->i",Y,s[:,0]);ut=np.einsum("ij,ji->i",D,s[:,1])
    return np.c_[m*ur-st*ut,st*ur+m*ut,PS*np.einsum("ij,ji->i",Y,s[:,3])]
def selftest():
    c=np.array([-342.,526.,508.,-133.,-199.,21.,-5.,.9,14.,-.8])
    def ex(x):
        d=x-1; k=np.arange(1.,6.)
        U=k*d**3; Up=3*k*d*d; Upp=6*k*d; Uppp=6*k
        V=(x*Up+2*U)/L;W=(x*Upp+3*Up)/L; Wp=(x*Uppp+4*Upp)/L
        P=k*d*d; Pp=2*k*d
        f=np.stack([Upp+2*Up/x-(L+2)*U/x**2+2*L*V/x**2-Pp,
                    Wp+2*W/x-L*V/x**2+2*U/x**2-P/x],axis=1)
        return np.stack([U,V,W,P],axis=1),f
    sol=integrate(lambda x:ex(x)[1]); e=[]; ec=[]
    for q in QS:
        m,w=rule(q,16); xy=q*np.c_[m,np.sqrt(1-m*m)]
        s=sol(q);e.append(np.max(abs(s-ex(q)[0])))
        data=sp.lamb(*xy.T,c,True)+particular(m,ex(q)[0])
        ec.append(np.linalg.norm(extract(q,m,w,data-particular(m,s))-c)/np.linalg.norm(c))
    # Homogeneous ODE check with independently obtained Lamb wall state.
    m,w=rule(1.14,16);Y,D=basis(m); wall,_=sp.lamb_wall(m,c,w)
    p0=2*np.pi*Y.T@(w*wall[:,0])/PS
    W0=2*np.pi*D.T@(w*wall[:,1])/L/PS
    y0=np.stack([np.zeros(5),np.zeros(5),W0,p0],axis=1)
    hom=solve_ivp(lambda x,y:ode(x,y,lambda x:np.zeros((5,2))),(1,1.2),y0.ravel(),
                  rtol=1e-11,atol=1e-12,max_step=.0025,dense_output=True)
    eh=[]
    for q in QS:
        m,w=rule(q,16);xy=q*np.c_[m,np.sqrt(1-m*m)]
        pred=particular(m,hom.sol(q).reshape(5,4));ref=sp.lamb(*xy.T,c,True)
        # Pressure gauge of n>=1; all Lamb modes here have zero surface mean.
        eh.append(np.max(abs(pred-ref)))
    assert max(e)<1e-9 and max(ec)<1e-8 and max(eh)<1e-8,(e,ec,eh)
    return dict(forced_state_max_error=float(max(e)),forced_coeff_relative=float(max(ec)),homogeneous_Lamb_max_error=float(max(eh)))
def sample(f,q,m):
    xy=q*np.c_[m,np.sqrt(1-m*m)]
    if f.affine:return f.affine_sample(xy)
    a,valid=f.curved_sample(xy)
    if not valid.all():raise RuntimeError(f"missing BF samples q={q} {sum(~valid)}")
    return a
def projected_force(f,prev,q,m,w,wall_zero=False):
    if wall_zero and q==1.:
        return np.zeros((5,2)),np.zeros((5,2))
    a=sample(f,q,m);st=np.sqrt(1-m*m)
    az=a[:,0]*a[:,3]+a[:,1]*a[:,4]
    ar=a[:,0]*a[:,5]+a[:,1]*a[:,6]
    conv=FS*project(m,w,m*az+st*ar,-st*az+m*ar)
    if prev is None:return conv,np.zeros_like(conv)
    b=sample(prev,q,m);v=(a[:,:2]-b[:,:2])/(f.time-prev.time)
    sec=FS*project(m,w,m*v[:,0]+st*v[:,1],-st*v[:,0]+m*v[:,1])
    return conv,sec
def metrics(c,ref):
    m,w,bwall,grid,vals=ref
    pred,_=sp.lamb_wall(m,c,w)
    ans=wall_errors(bwall,pred,w)
    sel=grid[:,3]==1
    ans["near_wall"]=errors(vals[sel,:3],sp.lamb(*grid[sel,:2].T,c,True),grid[sel,2])
    return ans
def shellerr(obs,pred,m,w):
    st=np.sqrt(1-m*m); d=pred-obs[:,:3]
    d[:,2]-=np.average(d[:,2],weights=w)
    p=obs[:,2]-np.average(obs[:,2],weights=w)
    un=d[:,0]*m+d[:,1]*st;ut=-d[:,0]*st+d[:,1]*m
    return dict(Un_RMS=sp.wrms(un,w),Ut_RMS=sp.wrms(ut,w),pressure_RMS=sp.wrms(d[:,2],w),
                pressure_relative=sp.wrms(d[:,2],w)/max(sp.wrms(p,w),1e-30))
_WORK=None
_LIMIT=None
def worker_init(f,prev,qe):
    global _WORK,_LIMIT
    _LIMIT=threadpool_limits(limits=1)
    _WORK=(f,prev,qe)
def worker_q(q):
    f,prev,qe=_WORK
    m,w=rule(q,qe)
    return projected_force(f,prev,q,m,w,wall_zero=not f.affine)
def analyze(f,prev,ref,nrad,qe,workers=1):
    # Axisymmetric angular integration split where uniform Cartesian cell edges cross a shell.
    radii=np.linspace(1.,1.2,nrad)
    if workers>1:
        with threadpool_limits(limits=1), ProcessPoolExecutor(
            max_workers=min(workers,nrad),mp_context=mp.get_context("fork"),
            initializer=worker_init,initargs=(f,prev,qe)) as pool:
            force=list(pool.map(worker_q,radii))
    else:
        worker_init(f,prev,qe)
        force=[worker_q(q) for q in radii]
    cv=np.array([x[0] for x in force]);tv=np.array([x[1] for x in force])
    obs={}
    for q in QS:
        m,w=rule(q,qe);d=sample(f,q,m)
        obs[q]=(m,w,d)
    result={"nrad":nrad,"QE":qe,"models":{}}
    models={"homogeneous":np.zeros_like(cv),"convective":cv}
    if prev is not None:models["convective_plus_snapshot_secant"]=cv+tv
    for name,force in models.items():
        sol=integrate(CubicSpline(radii,force,axis=0))
        coeff={};row={"shells":{}}
        for q,(m,w,a) in obs.items():
            c=extract(q,m,w,a[:,:3]-particular(m,sol(q)))
            coeff[q]=c
            row["shells"][str(q)]={"coeff":c.tolist(),"Lamb_vs_BF":metrics(c,ref),
                                   "particular_state":sol(q).tolist()}
        # Fixed q=1.14 training shell. Every other shell and radial velocity
        # are hold-outs, no fitting to BF or extra shell.
        c=coeff[1.14];row["cross_shell"]={}
        _,_,_,grid,vals=ref
        sel=grid[:,3]==1; xy=grid[sel,:2]
        row["composite_near_wall_vs_BF"]=errors(vals[sel,:3],
            sp.lamb(*xy.T,c,True)+particular_points(xy,sol),grid[sel,2])
        row["particular_wall_state_max"]=float(np.max(abs(sol(1.))))
        row["fit_note"]="p and tangential modes at q=1.14 used; radial velocity is withheld even there"

        for q,(m,w,a) in obs.items():
            xy=q*np.c_[m,np.sqrt(1-m*m)]
            pred=sp.lamb(*xy.T,c,True)+particular(m,sol(q))
            row["cross_shell"][str(q)]=shellerr(a,pred,m,w)
        cs=np.array(list(coeff.values()))
        row["coefficient_radius_spread"]=float(np.sqrt(np.mean(np.sum((cs-c)**2,axis=1)))/np.linalg.norm(c))
        result["models"][name]=row
    return result,dict(radii=radii,convective=cv,temporal_secant=tv)
def main(args):
    refpath=args.reference
    assert sp.sha(refpath)=="f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350","BF NPZ hash"
    with np.load(refpath,allow_pickle=False) as b:
        m,w=b["mu"].copy(),b["w"].copy()
        v,_=sp.wall_values(b["wall"],m,w)
        ref=(m,w,v[:,2:5],b["grid"].copy(),b["data"].copy())
    f=sp.Field(args.field);prev=sp.Field(args.previous) if args.previous else None
    assert abs(f.time-.4)<1e-8,"only matched t=.4"
    if args.expected_sha:assert sp.sha(args.field)==args.expected_sha,"current field hash"
    if args.expected_previous_sha:assert prev is not None and sp.sha(args.previous)==args.expected_previous_sha,"previous field hash"
    if not f.affine:assert f.n==25 and sp.sha(args.field)==BF_HASH,"BF P24 provenance"
    else:assert f.n==9 and f.word==8,"P8 FP64 expected"
    if prev is not None:
        assert prev.time<f.time and prev.affine==f.affine and prev.n==f.n and prev.ne==f.ne
        assert np.array_equal(prev.ids,f.ids) and np.max(abs(prev.X-f.X))<1e-12,"previous grid mismatch"
    report={"scope":__doc__,"field":str(args.field),"field_sha256":sp.sha(args.field),"time":f.time,
            "previous_time":None if prev is None else prev.time,
            "previous_sha256":None if prev is None else sp.sha(args.previous),
            "temporal_note":"snapshot secant is NOT instantaneous BDF or actual native AB forcing",
            "BF_note":"stored common reference is for evaluation only; exact BF no-slip force at x=1 assumed; ideal sphere geometry",
            "selftest":selftest(),"workers":getattr(args,"workers",1),"resolutions":[]}
    args.out.mkdir(parents=True,exist_ok=False)
    for nrad,qe in ((33,16),(65,32)):
        ans,arr=analyze(f,prev,ref,nrad,qe,getattr(args,"workers",1))
        report["resolutions"].append(ans)
        np.savez(args.out/f"force_{nrad}_{qe}.npz",**arr)
        (args.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    lo,hi=report["resolutions"]
    report["resolution_relative"]={}
    for name,r in hi["models"].items():
        x=np.array(r["shells"]["1.14"]["coeff"]);y=np.array(lo["models"][name]["shells"]["1.14"]["coeff"])
        report["resolution_relative"][name]=float(np.linalg.norm(x-y)/np.linalg.norm(x))
    (args.out/"report.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    print("Stage10U complete",args.out,flush=True)
if __name__=="__main__":
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--field",type=Path,required=True);p.add_argument("--previous",type=Path)
    p.add_argument("--expected-sha");p.add_argument("--expected-previous-sha")
    p.add_argument("--reference",type=Path,required=True);p.add_argument("--out",type=Path,required=True)
    p.add_argument("--workers",type=int,default=int(os.environ.get("SLURM_CPUS_PER_TASK","1")))
    args=p.parse_args()
    assert 1<=args.workers<=32,"workers must be between 1 and 32"
    with threadpool_limits(limits=1):main(args)
