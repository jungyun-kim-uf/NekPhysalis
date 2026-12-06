#!/usr/bin/env python3
"""Stage9N: two regular analytical core pressure extensions of verified Stage9M PIN_CORE. 32-MPI-rank strong-scaling variant; no independent velocity trace constraint."""
import argparse, hashlib, json, os, re, shutil, tarfile
from pathlib import Path

BASE_MANIFEST="d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512"
CASES={"P8_PNPN_FREE":0,"P8_PNPN_PIN":1,"P8_PNPN_PIN_CORE":2}
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v): p.write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")
def readmanifest(p):
    rows=[]
    for line in p.read_text().splitlines():
        h,s=line.split("  ",1)
        q=Path(s)
        require(not q.is_absolute() and ".." not in q.parts,"unsafe path "+s)
        rows.append((h,s))
    require(len({s for h,s in rows})==len(rows),"duplicate input")
    return rows
def verify(d):
    rows=readmanifest(d/"QH_INPUT_SHA256.txt")
    for h,s in rows:
        require((d/s).is_file() and sha(d/s)==h,"input hash mismatch: "+str(d/s))
    return rows
def once(s,a,b):
    require(s.count(a)==1,"expected one match: "+a[:100])
    return s.replace(a,b,1)
def patchfile(p,a,b):
    p.write_text(once(p.read_text(),a,b))
BASE9M="f55287df6b6e3fa25dbc297d7badb92c610a27225dbc3222705fc9c54917de82"
CASES={"P8_CORE_HARMONIC":2,"P8_CORE_C2":2}
EXT=r"""
c     Regular continuation of the original HN3 pressure into the
c     fictitious core only. Exterior/cage Lamb solution unchanged.
      subroutine sn9n_core_pressure(xx,yy,zz,rr,aa,s0,pt)
      include 'SIZE'
      include 'TOTAL'
      real xx,yy,zz,rr,aa,s0,pt,s,x,q,fn,y,dy,b,c,coef
      real rho,mu,nu,fac
      integer n
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      pt=0.0
      if (rr.le.1.d-30) return
      s=rr/aa
      if (s.ge.s0) then
         call s35ad_axisym8_press(xx,yy,zz,rr,aa,pt)
         return
      endif
      x=s/s0
      q=x*x-1.0
      do n=1,3
         fn=float(n)
         call s35ad_y0(n,zz/rr,y,dy)
         coef=-0.5*fn*(2.0*fn-1.0)/(fn+1.0)*s35p8(n)
     $       -fn*(2.0*fn-1.0)*(2.0*fn+1.0)/(fn+1.0)
     $       *s35f8(n)
         b=__B__
         c=__C__
         fac=x**n*(1.0+b*q+c*q*q)*s0**(-n-1)
         pt=pt+(s35p8(n)*s**n+coef*fac)*y
      enddo
      rho=max(abs(param(1)),1.d-30)
      mu=abs(param(2))
      nu=mu/rho
      pt=pt*mu*nu/(aa*aa)
      return
      end
"""
def prepare(args):
    src=args.previous/"P8_PNPN_PIN_CORE"
    require(sha(src/"QH_INPUT_SHA256.txt")==BASE9M,"not exact 9M PIN_CORE manifest")
    require((src/"QH_COMPLETE").read_text().strip()=="40000 16","9M incomplete")
    rows=verify(src)
    require(not args.out.exists(),"out exists; never overwrite")
    # verify saved common-coordinate 9F reference
    for h,s in readmanifest(args.previous/"SM_REFERENCE_SHA256.txt"):
        require(sha(args.previous/s)==h,"reference hash mismatch")
    args.out.mkdir(parents=True)
    configs={}
    for name in CASES:
        d=args.out/name; d.mkdir()
        for h,s in rows:
            dst=d/s;dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/s,dst)
        usr=(d/"set.usr").read_text()
        start=usr.index("      subroutine sm_lift_begin(pp)")
        stop=usr.index("      subroutine sm_rhs_save(r)",start)
        sub=usr[start:stop]
        old="""         endif
         if (mark(h).gt.0.5) pmask(i,j,k,e)=0.0"""
        rep="""         else if (mark(h).gt.0.5) then
c           Regular dynamic analytical core lift, same cage gauge.
            xx=ym1(i,j,k,e)-xp
            yy=-yp
            zz=xm1(i,j,k,e)-zp
            rr=sqrt(xx*xx+yy*yy+zz*zz)
            call sn9n_core_pressure(xx,yy,zz,rr,aa,sm_min,pt)
            call physalis_sp_pressure_frame_shift(xx,yy,zz,ps)
            tar(h)=pt+ps
            pp(i,j,k,e)=tar(h)-shift
         endif
         if (mark(h).gt.0.5) pmask(i,j,k,e)=0.0"""
        sub=once(sub,old,rep)
        usr=usr[:start]+sub+usr[stop:]
        pstart=usr.index("      subroutine sm_post_pressure")
        pend=usr.index("      subroutine sm_velocity_check",pstart)
        post=usr[pstart:pend]
        post=once(post,"      real sw,sd,mean,err,ss,share,pscale",
                  "      real sw,sd,mean,err,ss,share,pscale\n"
                  "      real core_err,core_cnt")
        post=once(post,"      pscale=max(1.0,glamax(pr,n))",
                  """      pscale=max(1.0,glamax(pr,n))
      core_err=0.0
      core_cnt=0.0
      h=0
      do e=1,nelv
      do k=1,lz1
      do j=1,ly1
      do i=1,lx1
         h=h+1
         if (mark(h).lt.0.5.or.sel(h).gt.0.5) cycle
         core_cnt=core_cnt+1.0
         core_err=max(core_err,abs(pr(i,j,k,e)-tar(h)-mean))
      enddo
      enddo
      enddo
      enddo
      core_cnt=glsum(core_cnt,1)
      core_err=glmax(core_err,1)
      if (nid.eq.0) then
         open(newunit=fu,file='sm_core_history.dat',
     $    status='unknown',position='append')
         write(fu,'(I10,1p4e24.15)') istep,time,
     $      core_err,core_cnt,pscale
         close(fu)
      endif
      if (.not.ieee_is_finite(core_err).or.core_cnt.le.0.0
     $    .or.core_err.gt.1.d-8*pscale) call exitt""")
        usr=usr[:pstart]+post+usr[pend:]
        ext=EXT.replace("__B__","0.0" if name.endswith("HARMONIC") else "-0.5*(2.0*fn+1.0)").replace("__C__","0.0" if name.endswith("HARMONIC") else "(2.0*fn+1.0)*(2.0*fn+3.0)/8.0")
        (d/"set.usr").write_text(usr+"\n"+ext)
        patchfile(d/"SIZE","parameter (lpmin=16)","parameter (lpmin=32)")
        sl=(d/"set.slurm").read_text()
        # Change resource controls only; preserve the 16-rank source check above.
        for old,new in (
            ("#SBATCH --ntasks=16","#SBATCH --ntasks=32"),
            ("#SBATCH --ntasks-per-node=16","#SBATCH --ntasks-per-node=32"),
            ('[[ "${SLURM_NTASKS:-0}" == "16" ]] || fail "requires exactly 16 MPI tasks"',
             '[[ "${SLURM_NTASKS:-0}" == "32" ]] || fail "requires exactly 32 MPI tasks"'),
            ("lpmin[[:space:]]*=[[:space:]]*16","lpmin[[:space:]]*=[[:space:]]*32"),
            ("srun --mpi=pmix_v4 -n 16","srun --mpi=pmix_v4 -n 32"),
            ("srun --mpi=pmix -n 16","srun --mpi=pmix -n 32"),
            ("mpiexec -np 16","mpiexec -np 32"),
            ("Number of MPI ranks[[:space:]]*:[[:space:]]*16","Number of MPI ranks[[:space:]]*:[[:space:]]*32"),
            ("'40000 16' > QH_COMPLETE","'40000 32' > QH_COMPLETE"),
        ):
            sl=once(sl,old,new)
        sl=once(sl,"#SBATCH --job-name=SN9M_PIN_CORE","#SBATCH --job-name=SN9N32_"+name.removeprefix("P8_CORE_"))
        sl=once(sl,"echo \"SM PNPN PLAN4 experimental cold-start, mode=2, ranks=16\"","echo \"SN9N "+name+" cold-start, ranks=32\"")
        sl=once(sl,'test -s sm_velocity_history.dat || fail "missing applied cage check"',
                   'test -s sm_velocity_history.dat || fail "missing applied cage check"\n'
                   'test -s sm_core_history.dat || fail "missing core check"')
        (d/"set.slurm").write_text(sl)
        cfg=json.loads((d/"sf_config.json").read_text())
        cfg.update(ranks=32,source_case="9M P8_PNPN_PIN_CORE",stage9n_variant=name,
                   pressure_treatment="dynamic regular core continuation",
                   status="experimental_unvalidated_MPI")
        dump(d/"sf_config.json",cfg)
        (d/"QH_READY").write_text("Stage9N regular analytical core pressure; no exact trace\n")
        (d/"QH_INPUT_SHA256.txt").write_text("".join(sha(d/s)+"  "+s+"\n" for h,s in rows))
        configs[name]=cfg
    dump(args.out/"QH_PAIR.json",configs)
    for h,s in readmanifest(args.previous/"SM_REFERENCE_SHA256.txt"):
        shutil.copy2(args.previous/s,args.out/s)
    shutil.copy2(args.previous/"SM_REFERENCE_SHA256.txt",args.out/"SM_REFERENCE_SHA256.txt")
    (args.out/"QH_PAIR_READY").write_text(sha(args.out/"QH_PAIR.json")+"\n")
    check(args.out)

def check(root):
    require(sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    for h,s in readmanifest(root/"SM_REFERENCE_SHA256.txt"):
        require(sha(root/s)==h,"reference sample checksum")
    configs=json.loads((root/"QH_PAIR.json").read_text())
    require(set(configs)==set(CASES),"wrong cases")
    for name in CASES:
        verify(root/name)
        require(configs[name]["ranks"]==32,"not a 32-rank case")
        print(name,"CHECKSUM PASS")
    return configs
A=0.005
NU=1e-4
def lamb(z,r,c,pressure=False):
    """Direct translation of verified s35ad_axisym8_vel/press.
       z,r dimensionless by a. Never evaluate singular solution at center."""
    import numpy as np
    from numpy.polynomial.legendre import Legendre
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    s=np.hypot(z,r)
    require(np.all(s>1e-12),"singular Lamb evaluation")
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

def drag(c):
    import numpy as np
    from numpy.polynomial.legendre import leggauss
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


def analyze(root):
    import numpy as np
    cfg=check(root); result={}
    for name,mode in CASES.items():
        d=root/name; r={"mode":mode,"ranks":32,"completed":(d/"QH_COMPLETE").is_file() and (d/"QH_COMPLETE").read_text().strip()=="40000 32"}
        try:
            f=d/"es_surface_history.dat"
            rows=[l.split() for l in f.read_text().splitlines() if l.startswith("FINAL ")] if f.exists() else []
            if rows:
                x=rows[-1];r.update(step=int(x[1]),time=float(x[2]),Un_rms=float(x[3]),Ut_rms=float(x[4]),Un_max=float(x[5]),Ut_max=float(x[6]),mean_Un=float(x[7]))
                r["surface_vector_rms"]=(r["Un_rms"]**2+r["Ut_rms"]**2)**.5
            for k,fname in [("pressure","sm_pressure_history.dat"),("pressure_cage","sm_pressure_cage_history.dat"),("velocity","sm_velocity_history.dat"),("core","sm_core_history.dat")]:
                f=d/fname
                if f.exists():
                    a=np.loadtxt(f,ndmin=2)
                    r[k+"_last"]=a[-1].tolist()
                    r[k+"_max_abs_cols"]=np.max(abs(a),axis=0).tolist()
            for step in (20000,40000):
                files=sorted(d.glob(f"es_native_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>150])
                    a=a[np.argsort(a[:,1])];w=a[:,3]/2
                    require(len(a)==131 and np.isclose(w.sum(),1),"wall quadrature")
                    dp=a[:,8]-a[:,9];dp-=np.dot(w,dp)
                    mu=a[:,2]; st=np.sqrt(np.maximum(0,1-mu*mu))
                    pwall=a[:,8]-np.dot(w,a[:,8])
                    cp=float(8*np.dot(w,-pwall*mu))
                    cv=float(8*np.dot(w,(a[:,11]+a[:,8])*mu-a[:,10]*st))
                    r[f"wall_{step}"]={"div_rms":float(np.sqrt(w@(a[:,12]**2))),
                        "pressure_mismatch_rms":float(np.sqrt(w@(dp**2))),
                        "shear_rms":float(np.sqrt(w@(a[:,10]**2))),
                        "SEM_surface_stress_diagnostic":{"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}}
                files=sorted(d.glob(f"stage37_samples_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>200])
                    a=a[np.argsort(a[:,0])]
                    b=np.loadtxt(root/f"sm_reference_t{step:06d}.dat",ndmin=2)
                    require(a.shape==b.shape and np.max(abs(a[:,:5]-b[:,:5]))<1e-8,"reference coordinates mismatch")
                    # stage37 format gid step time z/a R/a Uz Ur ...
                    mask=np.hypot(a[:,3],a[:,4])>=1.3
                    w=a[mask,4];du=a[mask,5:7]-b[mask,5:7]
                    rms=np.sqrt(np.sum(w[:,None]*du**2,axis=0)/w.sum())
                    div=a[mask,8]+a[mask,11]+a[mask,6]/(A*a[mask,4])
                    db=b[mask,8]+b[mask,11]+b[mask,6]/(A*b[mask,4])
                    r[f"exterior_difference_vs_9F_{step}"]={"count":int(mask.sum()),
                        "axial_rms":float(rms[0]),"radial_rms":float(rms[1]),
                        "vector_rms":float(np.linalg.norm(rms)),
                        "candidate_div_rms":float(np.sqrt(np.dot(w,div**2)/w.sum())),
                        "reference_9F_div_rms":float(np.sqrt(np.dot(w,db**2)/w.sum())),
                        "scope":"sample grid, not exact volume quadrature; 9F is not BF"}
            # Actual committed active Lamb coefficients; force formula
            # follows Stage9F's axisymmetric mode-1 convention.
            f=d/"ne_coeff_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                r["coefficient_last_rows"]=a[-3:].tolist()
                for step in (20000,40000):
                    c=a[a[:,0]==step]
                    if c.shape==(3,8) and np.array_equal(c[:,1],[1,2,3]):
                        cd=drag(c[:,6:8])
                        r[f"Lamb_drag_{step}"]=cd
                        if step==20000:
                            bf={"Cd_pressure":0.5119577047717532,
                                "Cd_viscous":0.5766151366409902,
                                "Cd":1.0885728414127434}
                            r["BF_P24_t0p4_Cd_reference"]=bf
                            r["BF_Cd_relative_errors_t0p4"]={k:(cd[k]-v)/v for k,v in bf.items()}
            if rows:
                r["no_slip_screen"]=bool(r["Un_rms"]<=1e-4 and r["Ut_rms"]<=1e-4
                                         and r["Un_max"]<=1e-3 and r["Ut_max"]<=1e-3)
            f=d/"stage37_convergence_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                if a.shape[1]==13:
                    r["CFL_max"]=float(np.max(a[:,10]))
            f=d/"qh_runtime.log"
            if f.exists():
                r["last_runtime_lines"]=f.read_text(errors="replace").splitlines()[-30:]
        except Exception as e: r["analysis_error"]=str(e)
        r["physical_improvement_proven"]=False
        result[name]=r
        print(name,r.get("step"),r.get("surface_vector_rms"),r.get("analysis_error",""))
    dump(root/"sm_audit.json",result)
def collect(root,archive):
    check(root);require(not archive.exists(),"archive exists")
    with tarfile.open(archive,"w:gz",compresslevel=3) as t:
        t.add(Path(__file__),arcname=Path(__file__).name)
        for f in root.iterdir():
            if f.is_file(): t.add(f,arcname=str(Path(root.name)/f.name))
        for name in CASES:
            d=root/name
            for f in d.iterdir():
                if f.is_file() and (f.name.startswith(("sm_","sf_","sp_","sn_","es_","ne_","stage37_","stage38_","stage39_","stage35AD_","stage23_","stage27_","stage33c_","stage19_","stage24_","qh_","slurm_","QH_","set0.f")) or f.name in ("SIZE","STAGE12","set.usr","set.par","set.slurm")):
                    t.add(f,arcname=str(Path(root.name)/name/f.name))
            for f in ("drive2.f","plan4.f","gmres.f"):
                t.add(d/"ACTIVE_CORE_BK/core"/f,arcname=str(Path(root.name)/name/"ACTIVE_CORE_BK/core"/f))
    print(archive,archive.stat().st_size)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest="action",required=True)
    q=s.add_parser("prepare");q.add_argument("--previous",type=Path,required=True);q.add_argument("--out",type=Path,required=True)
    for act in ("check","analyze","collect"):
        q=s.add_parser(act);q.add_argument("--out",type=Path,required=True)
        if act=="collect":q.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":analyze(a.out)
    else:collect(a.out,a.archive)
if __name__=="__main__":main()
