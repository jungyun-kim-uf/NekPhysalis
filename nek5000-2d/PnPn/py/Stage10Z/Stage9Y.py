#!/usr/bin/env python3
"""9Y: factorial manufactured operator audit, no production CFD.
Zero-source mixed probes are diagnostic, not exact extended PDEs.
Regular forced probes use independent continuous forcing.
P_CORE_C2 preserves pressure cage values; P_REG does not necessarily.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"): os.environ[k]="1"
import argparse,json,shutil,subprocess,tarfile
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag
from numpy.polynomial import Polynomial as Poly
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9Q_parallel_improvements as sq
import NekPhysalis_stage9V_verify_32 as v
import sy_regular as yr
A=sp.A; NU=sp.NU
LABELS={1: 'classical_BASE', 2: 'classical_P_REG', 3: 'classical_U_REG', 4: 'classical_UP_REG_ZERO', 5: 'classical_UP_REG_FORCED', 6: 'classical_P_CORE_C2', 7: 'HN5_BASE', 8: 'HN5_P_REG', 9: 'HN5_U_REG', 10: 'HN5_UP_REG_ZERO', 11: 'HN5_UP_REG_FORCED', 12: 'HN5_P_CORE_C2'}
NMODES=len(LABELS)
def require(x,msg):
    if not x: raise RuntimeError(msg)
def map_new(z,y,E,etaI):
    Z,R=np.meshgrid(z,y,indexing="ij");xy=np.c_[Z.ravel(),R.ravel()]
    ss=np.hypot(*xy.T);support=(ss>=sp.CUT)&(ss<1-1e-12)
    ids=[np.flatnonzero(support&((xy[:,1]>1e-12)|(k==0))) for k in range(2)]
    q,ww=sp.grid(256); W=np.sqrt(ww/2); M=sp.trace_matrix(z,y,q); D=sp.radial_trace_matrix(z,y,q)
    exact=np.stack([sp.lamb_radial(q,c) for c in np.eye(10)],axis=-1)
    reg,eta=sp.LAM; B=[];b=[]
    for k,i in enumerate(ids):
        B.append(np.vstack([M[:,i]*W[:,None],eta*D[:,i]*W[:,None],reg*np.eye(len(i))]))
        b.append(np.vstack([-M@E[:,k,:]*W[:,None],eta*(exact[:,k,:]-D@E[:,k,:])*W[:,None],np.zeros((len(i),10))]))
    B=block_diag(*B);b=np.vstack(b)
    ze,re,we=sq.exterior_rule()
    xr,wr=np.polynomial.legendre.leggauss(32);xm,wm=np.polynomial.legendre.leggauss(96)
    sr,mr=np.meshgrid((xr+1)/2,xm,indexing="ij")
    zi=(sr*mr).ravel();ri=(sr*np.sqrt(1-mr*mr)).ravel()
    wi=(wr[:,None]*wm[None,:]*sr**2).ravel();wi/=wi.sum()
    for zq,rq,wq,weight in [(ze,re,we,eta),(zi,ri,wi,etaI)]:
        M,DZ,DR=sq.matrices(z,y,zq,rq); ROP=DR+M/rq[:,None]
        B=np.vstack([B,weight*np.sqrt(wq)[:,None]*np.hstack([DZ[:,ids[0]],ROP[:,ids[1]]])])
        b=np.vstack([b,-weight*np.sqrt(wq)[:,None]*(DZ@E[:,0,:]+ROP@E[:,1,:])])
    sol=np.linalg.lstsq(B,b,rcond=None)[0];G=np.zeros_like(E)
    G[ids[0],0]=sol[:len(ids[0])];G[ids[1],1]=sol[len(ids[0]):]
    return G
def classical(z,r):
    s=np.hypot(z,r)
    g=1-1.5/s+.5/s**3; gt=.75/s**3-.75/s**5
    return np.c_[g+r*r*gt,-z*r*gt,-1.5*NU/A*z/s**3]
# g(t)=1-1.5*t^-1/2+.5*t^-3/2. Match Taylor through t derivative 3 at t=1.
# h(t)=-1.5*t^-3/2, match through derivative 2.
G=Poly([0,0,0.375,-0.625])(Poly([-1,1]))
H=Poly([-1.5,2.25,-2.8125])(Poly([-1,1]))
def regular(z,r):
    t=z*z+r*r
    g,g1,g2,g3=[G.deriv(k)(t) for k in range(4)]
    h,h1,h2=[H.deriv(k)(t) for k in range(3)]
    uz=g+r*r*g1;ur=-z*r*g1;p=z*h*NU/A
    L=14*g2+4*t*g3
    lz=10*g1+4*t*g2+r*r*L;lr=-z*r*L
    fz=NU/A**2*(h+2*z*z*h1-lz);fr=NU/A**2*(2*z*r*h1-lr)
    df=NU/A**3*z*(10*h1+4*t*h2)
    return np.c_[uz,ur,p,fz,fr,df]
def core_pressure(z,r,c,s0):
    s=np.hypot(z,r);p=np.zeros_like(s)
    nz=s>1e-12
    for n,(P,F) in enumerate(c.reshape(-1,2),1):
        coef=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        q=s[nz];rad=np.where(q>=s0,q**(-n-1),s0**(-n-1)*(q/s0)**n)
        p[nz]+=NU**2/A**2*(P*q**n+coef*rad)*np.sqrt((2*n+1)/(4*np.pi))*sp.Legendre.basis(n)(z[nz]/q)
    return p
def weak_test(z,y,vals,order):
    # Physical exterior r dr dz, dimensionless coordinates, physical u,p.
    # Test functions vanish on all rectangular element faces.
    # Viscous wall flux is -d_n u_L on fluid outward normal.
    # No 2pi factor; dimensionless momentum scale mu/a, pressure scale mu/a.
    q,wq=sp.grid(order); x,wx=sp.leggauss(order)
    zz=np.repeat(q,len(x));lo=np.sqrt(1-zz*zz)
    rr=lo+(1-lo)*np.tile((x+1)/2,len(q))
    wt=np.repeat(wq,len(x))*np.tile(wx/2,len(q))*(1-lo)*rr
    M,DZ,DR=sq.matrices(z,y,zz,rr)
    mu,ww=sp.grid(order*2);st=np.sqrt(1-mu*mu)
    W=sp.trace_matrix(z,y,mu)
    # exact classical Stokes normal derivative of velocity = -1.5 sin(theta) e_theta / a
    dn=np.c_[1.5*st*st,-1.5*st*mu] # derivative w.r.t. s
    dp=3*mu*NU/A
    # exact gradients with dimensionless z,r derivatives.
    s=np.hypot(zz,rr);gt=.75/s**3-.75/s**5;gtt=-1.125/s**5+1.875/s**7
    duz=2*zz*(gt+rr*rr*gtt);dur=4*rr*gt+2*rr**3*gtt
    dvz=-rr*gt-2*zz*zz*rr*gtt;dvr=-zz*gt-2*zz*rr*rr*gtt
    exact=classical(zz,rr)
    pz=-1.5*NU/A*(1/s**3-3*zz**2/s**5);pr=4.5*NU/A*zz*rr/s**5
    # only local interior tensor basis; no shared faces.
    keep=np.array([i*len(y)+j for i in list(range(1,8))+list(range(9,16)) for j in range(1,8)])
    def assemble(u,uz,ur,vz,vr,ppz,ppr):
        # pressure gradient weak form as volume mass-weighted strong gradient
        a1=NU/A*(DZ.T@(wt*uz)+DR.T@(wt*ur))+M.T@(wt*ppz)+NU/A*W.T@(ww*dn[:,0])
        a2=NU/A*(DZ.T@(wt*vz)+DR.T@(wt*vr)+M.T@(wt*u[:,1]/rr**2))+M.T@(wt*ppr)+NU/A*W.T@(ww*dn[:,1])
        rp=DZ.T@(wt*ppz)+DR.T@(wt*ppr)+W.T@(ww*dp)
        dc=M.T@(wt*(uz+vr+u[:,1]/rr))
        return dict(momentum_z=float(np.linalg.norm(a1[keep])),momentum_r=float(np.linalg.norm(a2[keep])),pressure=float(np.linalg.norm(rp[keep])),continuity=float(np.linalg.norm(dc[keep])))
    return {"exact":assemble(exact,duz,dur,dvz,dvr,pz,pr),
            "model":assemble(M@vals[:,:2],DZ@vals[:,0],DR@vals[:,0],DZ@vals[:,1],DR@vals[:,1],DZ@vals[:,2],DR@vals[:,2])}
def exact_wall_pn(mu,c):
    ans=np.zeros_like(mu)
    for n,(P,F) in enumerate(c.reshape(-1,2),1):
        b=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        ans+=(n*P-(n+1)*b)*np.sqrt((2*n+1)/(4*np.pi))*sp.Legendre.basis(n)(mu)*NU**2/A**2
    return ans  # derivative in dimensionless radial coordinate

def pressure_weak(z,y,vals,c,order=96):
    q,wq=sp.grid(order);x,wx=sp.leggauss(order)
    zz=np.repeat(q,len(x));lo=np.sqrt(1-zz*zz)
    rr=lo+(1-lo)*np.tile((x+1)/2,len(q))
    wt=np.repeat(wq,len(x))*np.tile(wx/2,len(q))*(1-lo)*rr
    M,DZ,DR=sq.matrices(z,y,zz,rr)
    mu,ww=sp.grid(order*2);W=sp.trace_matrix(z,y,mu)
    pn=exact_wall_pn(mu,c)
    keep=np.array([i*len(y)+j for i in list(range(1,8))+list(range(9,16)) for j in range(1,8)])
    def weak(pz,pr):
        return (DZ.T@(wt*pz)+DR.T@(wt*pr)+W.T@(ww*pn))[keep]
    rad=np.hypot(zz,rr);co=zz/rad;si=rr/rad
    ps=np.zeros_like(rad);pt=np.zeros_like(rad)
    for n,(P,F) in enumerate(c.reshape(-1,2),1):
        b=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        norm=np.sqrt((2*n+1)/(4*np.pi))*NU**2/A**2
        L=sp.Legendre.basis(n)
        ps+=norm*(n*P*rad**(n-1)-(n+1)*b*rad**(-n-2))*L(co)
        pt-=norm*(P*rad**n+b*rad**(-n-1))*si*L.deriv()(co)/rad
    return {"exact":float(np.linalg.norm(weak(ps*co-pt*si,ps*si+pt*co))),
            "model":float(np.linalg.norm(weak(DZ@vals,DR@vals)))}

def wall_pressure_metrics(z,y,model,c,mu,ww):
    M=sp.trace_matrix(z,y,mu);D=sp.radial_trace_matrix(z,y,mu)
    p=M@model[:,2];p0=sp.lamb(mu,np.sqrt(1-mu*mu),c,True)[:,2]
    pe=p-p0;pe-=np.average(pe,weights=ww)
    pn=D@model[:,2]/A;pn0=exact_wall_pn(mu,c)/A
    return {"gauge_free_pressure_RMS_Pa":float(sp.wrms(pe,ww)),
            "normal_pressure_gradient_RMS_error_Pa_m":float(sp.wrms(pn-pn0,ww)),
            "normal_pressure_gradient_mean_Pa_m":float(np.average(pn,weights=ww))}

def make_inside(z,r,old_u,c,s0,kind):
    vals=np.zeros((len(z),6))
    vals[:,:2]=old_u
    vals[:,2]=core_pressure(z,r,c,s0)
    if kind in (1,2,3,4):
        reg=yr.regular(z,r,c)
        if kind in (2,3,4):vals[:,:2]=reg[:,:2]
        if kind in (1,3,4):vals[:,2]=reg[:,2]
        if kind==4:vals[:,3:]=reg[:,3:]
    if kind==5:vals[:,2]=yr.core_c2(z,r,c,s0)
    return vals

def regular_checks(c0):
    # Each basis mode: compare exterior and regular values at the interface.
    mu=np.linspace(-1,1,101);r=np.sqrt(1-mu*mu)
    out={}
    for k in range(10):
        c=np.eye(10)[k]
        a=yr.regular(mu,r,c)[:,:3];b=sp.lamb(mu,r,c,True)
        err=float(np.max(abs(a-b)))
        require(err<1e-10,"regular interface mismatch")
        out[str(k)]=err
    z=np.array([0.,.2,.5,.8]);r=np.array([0.,.3,0.,.1])
    err=float(np.max(abs(yr.regular(z,r,c0)-regular(z,r))))
    require(err<1e-8,"classical regular control")
    return {"unit_mode_interface_max":out,"classical_forced_max_difference":err}

def prepare(args):
    src,manifest,bf,com=v.verify_base(args.previous)
    require(not args.out.exists(),"output already exists")
    f=sp.Field(src/"set0.f00004"); require(f.affine and f.n==9,"unexpected mesh")
    z,y,E,G0=v.target_map(8); Z,R=np.meshgrid(z,y,indexing="ij");xy=np.c_[Z.ravel(),R.ravel()]
    old=v.parse_map((src/"set.usr").read_text(),8).reshape(-1,2,10)
    require(np.max(abs(old-G0))<1e-10,"baseline map mismatch")
    s0=v.read_s0(src)
    c0=np.zeros(10);c0[1]=A/(NU*np.sqrt(3/(4*np.pi)))
    # n=1 F gives U = NU/A F Ynormal
    zz=np.array([1.2,1.8,2.3]);rr=np.array([.3,.5,.7])
    require(np.max(abs(sp.lamb(zz,rr,c0,True)-classical(zz,rr)))<1e-12,"classical analytic control")
    dest=args.out/"P8_Y_NATIVE";dest.mkdir(parents=True)
    for h,n in manifest:
        target=dest/n;target.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/n,target)
    script=Path(__file__).parent
    usr=dest/"set.usr";usr.write_text(usr.read_text()+"\n"+(script/"sy_probe.f").read_text())
    core=dest/"ACTIVE_CORE_BK/core/plan4.f";t=core.read_text()
    anchor="         call bcdirvc  (vx,vy,vz,v1mask,v2mask,v3mask) "
    require(t.count(anchor)==1,"PLAN4 hook anchor")
    core.write_text(t.replace(anchor,anchor+"\n         call sy_probe"))
    # Short diagnostic, never a full-time integration.
    size=dest/"SIZE"; st=size.read_text()
    require(st.count("lpmin=32")==1,"SIZE lpmin")
    size.write_text(st.replace("lpmin=32","lpmin=8"))
    par=dest/"set.par"; st=par.read_text()
    require(st.count("numSteps = 40000")==1,"numSteps")
    par.write_text(st.replace("numSteps = 40000","numSteps = 1"))
    sl=dest/"set.slurm";s=sl.read_text()
    s=s.replace("SN9R_COMBINED","SN9Y_NATIVE").replace("SN9R P8_HARMONIC_HN5_DIV_TARGET cold-start","SN9Y native operator probe")
    s=s.replace("#SBATCH --nodes=1","#SBATCH --account=ccmt\n#SBATCH --qos=ccmt\n#SBATCH --nodes=1")
    s=s.replace("--ntasks=32","--ntasks=8").replace("--ntasks-per-node=32","--ntasks-per-node=8")
    s=s.replace('"32"','"8"').replace("exactly 32 MPI","exactly 8 MPI").replace("ranks=32","ranks=8")
    s=s.replace("*40000[","*1[").replace("*32[","*8[")
    s=s.replace("-n 32 ","-n 8 ").replace("-np 32 ","-np 8 ")
    stop=s.index("grep -qi 'run successful: dying'")
    s=s[:stop]+"""
test -s SY_COMPLETE || fail "native probe did not finish"
grep -Eq 'Number of MPI ranks[[:space:]]*:[[:space:]]*8([[:space:]]|$)' qh_runtime.log || fail "runtime rank mismatch"
grep -q 'STAGE9Y PROBE COMPLETE' qh_runtime.log || fail "missing completion log"
test "$(find . -maxdepth 1 -name 'sy_rows_rank*.dat' | wc -l)" = 8 || fail "missing rank outputs"
"""
    sl.write_text(s)
    patches=np.flatnonzero(np.linalg.norm(f.center/A,axis=1)<7.0)
    summary={"labels":LABELS,"scope":__doc__,"patch_elements":len(patches),"classical_coefficients":c0.tolist(),"HN5_coefficients":com[-1].tolist(),"weak":{},"models":{}}
    allrows=[]
    for mode in LABELS:
        c=c0 if mode<=6 else com[-1]
        kind=(mode-1)%6
        for k in patches:
            cx,cy=f.center[k]/A
            zz,rr=np.meshgrid(cx+z[:9]+.5,cy-.5+y if abs(cy-.5)<1e-8 else cy+f.x/2,indexing="ij")
            zz=zz.ravel();rr=rr.ravel();ss=np.hypot(zz,rr)
            ext=ss>=1-1e-12; vals=np.zeros((81,6))
            vals[ext,:3]=sp.lamb(zz[ext],rr[ext],c,True)
            inside=~ext
            if np.any(inside):
                require(f.ids[k] in (72,73),"unexpected solid element")
                base=0 if f.ids[k]==72 else 8
                ids=(np.arange(base,base+9)[:,None]*9+np.arange(9)[None,:]).ravel()
                vals[inside]=make_inside(zz[inside],rr[inside],(old[ids]@c)[inside],c,s0,kind)
            # local exact patch: zero outside 6a; artificial cutoff far from sampled rows.
            q=np.clip(ss-5,0,1); taper=1-q*q*(3-2*q)
            vals*=taper[:,None]
            ii,jj=np.meshgrid(np.arange(1,10),np.arange(1,10),indexing="ij")
            allrows.append(np.c_[np.full(81,mode),np.full(81,f.ids[k]),ii.ravel(),jj.ravel(),A*zz,A*rr,vals])
        model=np.zeros((len(xy),3));ss=np.hypot(*xy.T);ext=ss>=1-1e-12
        model[ext]=sp.lamb(*xy[ext].T,c,True)
        model[~ext]=make_inside(*xy[~ext].T,(old@c)[~ext],c,s0,kind)[:,:3]
        mu,ww=sp.gauss_wall();M=sp.trace_matrix(z,y,mu)
        vel=sp.rotate(M@model[:,:2],mu)
        summary["models"][str(mode)]={"Un":float(sp.wrms(vel[:,0],ww)),"Ut":float(sp.wrms(vel[:,1],ww))}
        summary["models"][str(mode)].update(wall_pressure_metrics(z,y,model,c,mu,ww))
        summary["models"][str(mode)]["physical_exterior_pressure_weak"]={str(o):pressure_weak(z,y,model[:,2],c,o) for o in (32,64,96)}
        if mode<=6:summary["weak"][str(mode)]={str(o):weak_test(z,y,model,o) for o in (32,64,96)}
    arr=np.vstack(allrows);require(np.isfinite(arr).all(),"nonfinite manufactured data")
    # Actual archived QE16 rule and scalar products; evaluate native GLJ/GLL interpolation.
    q,weights=np.loadtxt(src/"QH_RULE.dat").T
    sh=1.14*np.c_[q,np.sqrt(1-q*q)]
    _,loc=f.tree.query(A*sh)
    summary["extraction"]={}
    for mode in LABELS:
        c=c0 if mode<=6 else com[-1]
        data=np.zeros((len(q),3))
        for k in np.unique(loc):
            sel=loc==k
            table=arr[(arr[:,0]==mode)&(arr[:,1]==f.ids[k])]
            require(len(table)==81,"extraction patch incomplete")
            gx=table[:,4].reshape(9,9)[:,0]/A
            gy=table[:,5].reshape(9,9)[0,:]/A
            mat=np.einsum("qi,qj->qij",sp.weights(gx,sh[sel,0]),sp.weights(gy,sh[sel,1])).reshape(sel.sum(),81)
            data[sel]=mat@table[:,6:9]
        exact=sp.lamb(*sh.T,c,True)
        ce=sp.raw_from_rule(q,weights,*exact.T)
        cn=sp.raw_from_rule(q,weights,*data.T)
        summary["extraction"][str(mode)]={"exact_rule_relative":float(np.linalg.norm(ce-c)/np.linalg.norm(c)),
              "native_rule_relative":float(np.linalg.norm(cn-c)/np.linalg.norm(c)),
              "native_minus_exact_rule_relative":float(np.linalg.norm(cn-ce)/np.linalg.norm(c)),
              "raw_coefficients":cn.tolist()}

    with (dest/"sy_manufactured.dat").open("w") as h:
        h.write(f"{NMODES} {len(arr)}\n");np.savetxt(h,arr,fmt=["%d"]*4+["%.17e"]*8)
    summary["rows"]=len(arr)
    summary["regular_checks"]=regular_checks(c0)
    (args.out/"SY_preflight.json").write_text(json.dumps(summary,indent=2))
    (dest/"QH_READY").write_text("Stage9Y native probe\n")
    names=[n for h,n in manifest]+["sy_manufactured.dat"]
    (dest/"QH_INPUT_SHA256.txt").write_text("".join(f"{sp.sha(dest/n)}  {n}\n" for n in sorted(names)))
    (args.out/"QH_PAIR.json").write_text(json.dumps({"case":dest.name,"scope":"diagnostic stop before pressure solve"}))
    (args.out/"QH_PAIR_READY").write_text(sp.sha(args.out/"QH_PAIR.json")+"\n")
    subprocess.run(["bash","-n",str(sl)],check=True)
    sp.verify(dest)
    print(json.dumps(summary,indent=2))
def analyze(args):
    d=args.out/"P8_Y_NATIVE";sp.verify(d)
    require((d/"SY_COMPLETE").is_file(),"native probe incomplete")
    files=sorted(d.glob("sy_rows_rank*.dat"));require(len(files)==8,"rank files missing")
    arr=np.vstack([np.loadtxt(p,ndmin=2) for p in files if p.stat().st_size])
    require(arr.shape==(162*NMODES,17) and np.isfinite(arr).all(),"unexpected rows")
    result={}
    for mode,label in LABELS.items():
        a=arr[arr[:,0]==mode];require(len(a)==162,"missing cut rows")
        require(len(np.unique(a[:,1:4],axis=0))==162,"duplicate element-local rows")
        require(np.all(a[:,7]>0) and np.all(a[:,8]>0),"bad mass or multiplicity")
        require(np.any(a[:,9]<.5) and np.any(a[:,11]<.5),"masks not applied")
        # Deduplicate cut-patch nodes by physical coordinate, including edge
        # nodes whose other copies belong to non-cut elements. Use full
        # assembled mass once per unique node; vmult alone would underweight
        # those edges when only cut-element copies have been exported.
        _,first,groups=np.unique(np.round(a[:,4:6]/A,11),axis=0,return_index=True,return_inverse=True)
        for j in range(len(first)):
            same=a[groups==j]
            require(np.allclose(same[:,7],same[0,7],rtol=1e-11,atol=0),"assembled inverse mass mismatch")
            require(np.allclose(same[:,9:17],same[0,9:17],rtol=1e-9,atol=1e-12),"assembled duplicate row mismatch")
        local=a.copy()
        a=a[first];inv=a[:,7]; rows={"unique_cut_nodes":len(a)}
        for name,col,maskcol in [("momentum_z",12,9),("momentum_r",13,10),("continuity",14,11),("pressure_poisson",15,11),("PLAN4_steady_volume",16,11)]:
            for scope,mask in [("all_free",a[:,maskcol]>.5),("strict_exterior_free",(a[:,maskcol]>.5)&(np.hypot(a[:,4],a[:,5])>A*(1+1e-10)))]:
                require(mask.any(),"empty mask")
                value=a[mask,col]*inv[mask];weight=1/inv[mask]
                rows[name+"_"+scope]={"mass_RMS":float(np.sqrt(np.average(value*value,weights=weight))),"max":float(np.max(abs(value))),"unique_nodes":int(mask.sum())}
        if mode>1:
            a0=arr[arr[:,0]==1]
            require(np.array_equal(local[:,1:4],a0[:,1:4]) and np.array_equal(local[:,9:12],a0[:,9:12]),"mask or row ordering changed across probes")
        result[label]=rows
    closure={}
    for family,base in [("classical",1),("HN5",7)]:
        rows=[arr[arr[:,0]==base+i][:,12:17] for i in range(6)]
        # For fixed linear operators, u/p changes add exactly; source-only
        # difference isolates independent manufactured source.
        delta=rows[3]-rows[2]-rows[1]+rows[0]
        closure[family]={"factorial_absolute_max":np.max(abs(delta),axis=0).tolist(),
          "factorial_relative":(np.linalg.norm(delta,axis=0)/np.maximum(np.linalg.norm(rows[0],axis=0),1e-30)).tolist(),
          "source_only_delta_norm":np.linalg.norm(rows[4]-rows[3],axis=0).tolist()}
    result["signed_factorial_checks"]=closure
    ref=json.loads((Path(__file__).parent/"9X_native_reference.json").read_text())
    comparisons={}
    for new,old in [("classical_BASE","X1_classical_9R"),("classical_UP_REG_FORCED","X3_classical_regular_forced"),("HN5_BASE","X1_HN5_9R")]:
        comparisons[new]={k:{"old_32_rank":v["mass_RMS"],"new_8_rank":result[new][k]["mass_RMS"],
             "relative_difference":abs(result[new][k]["mass_RMS"]-v["mass_RMS"])/max(abs(v["mass_RMS"]),1e-30)}
             for k,v in ref[old].items() if k.endswith("_strict_exterior_free")}
    result["cross_rank_9X_controls"]=comparisons
    (args.out/"SY_native_audit.json").write_text(json.dumps(result,indent=2))
    print(json.dumps(result,indent=2))
def main():
    p=argparse.ArgumentParser(description=__doc__);sub=p.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("prepare");a.add_argument("--previous",type=Path,required=True);a.add_argument("--out",type=Path,required=True)
    for mode in ("check","analyze","collect"):
        a=sub.add_parser(mode);a.add_argument("--out",type=Path,required=True)
        if mode=="collect":a.add_argument("--archive",type=Path,required=True)
    args=p.parse_args()
    if args.mode=="prepare":prepare(args)
    elif args.mode=="check":print(len(sp.verify(args.out/"P8_Y_NATIVE")),"CHECKSUM PASS")
    elif args.mode=="analyze":analyze(args)
    else:
        require(not args.archive.exists(),"archive exists")
        with tarfile.open(args.archive,"w:gz") as t:
            for x in args.out.glob("SY*.json"):t.add(x,arcname=x.name)
            d=args.out/"P8_Y_NATIVE"
            for pat in ("sy_rows_rank*.dat","SY_COMPLETE","qh*.log","slurm*.out","slurm*.err","QH_INPUT_SHA256.txt","set.usr","set.slurm","set.par","SIZE","sy_manufactured.dat","ACTIVE_CORE_BK/core/plan4.f"):
                for x in d.glob(pat):t.add(x,arcname=str(x.relative_to(args.out)))
if __name__=="__main__":main()
