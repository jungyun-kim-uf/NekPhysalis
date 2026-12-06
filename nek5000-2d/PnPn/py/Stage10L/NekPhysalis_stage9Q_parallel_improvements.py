#!/usr/bin/env python3
"""Stage9Q: independent 9N HARMONIC improvement experiments and read-only audits.

Requires NekPhysalis_stage9P_all_orders.py in the same directory, NumPy/SciPy.
Two 32-rank full runs (P8/P8, dt=2e-5, 40000 steps):
  HN5: active Lamb modes 1..5 (same pressure/tangential scalar products),
       harmonic pressure continuation, regenerated original GRAD_MOD map.
  DIV_TARGET: HN3, same operators/masks/pressure, coupled least-squares
       ghost targets with an additional dimensionless exterior-divergence term.
No exact-trace projector, IBM forcing, local mesh refinement, grad-div RHS
correction, or numerical field overwrite. Actual MPI build/runtime unvalidated.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(key,"1")
import argparse, json, shutil, subprocess, traceback
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag
import NekPhysalis_stage9P_all_orders as sp

A=sp.A
NU=sp.NU
DT=2e-5
STEPS=40000
BETA=.01
RANKS=32
VARIANTS={"P8_HARMONIC_HN5":5,"P8_HARMONIC_DIV_TARGET":3}
def req(ok,msg): sp.req(ok,msg)

def verify_base(previous):
    src=Path(previous)/"P8_CORE_HARMONIC"
    req(sp.sha(src/"QH_INPUT_SHA256.txt")==sp.BASE_MANIFEST,"unexpected baseline manifest")
    rows=sp.verify(src)
    req(len(rows)==165,"unexpected input count")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 32","baseline incomplete")
    for k,h in sp.BASE_BINARY_SHA.items():
        req(sp.sha(src/f"set0.f{k//10000:05d}")==h,"baseline field checksum")
    sp.ACTIVE_HN=3
    hist,raw,com,last,rec=sp.coefficient_history(src)
    req(last==STEPS and rec<1e-10,"baseline coefficient history")
    return src,rows,hist,raw,com

def matrices(z,y,zz,rr):
    p=len(y)-1
    M=np.zeros((len(zz),len(z)*len(y)))
    Dz=M.copy(); Dr=M.copy()
    for start,mask in ((0,zz<0),(p,zz>=0)):
        iz=np.arange(start,start+p+1)
        ids=(iz[:,None]*len(y)+np.arange(len(y))[None,:]).ravel()
        X=sp.BarycentricInterpolator(z[iz],np.eye(len(iz)),axis=0)
        Y=sp.BarycentricInterpolator(y,np.eye(len(y)),axis=0)
        a,b=X(zz[mask]),Y(rr[mask])
        for dest,aa,bb in ((M,a,b),(Dz,X.derivative(zz[mask]),b),
                           (Dr,a,Y.derivative(rr[mask]))):
            dest[np.ix_(mask,ids)]=np.einsum("qi,qj->qij",aa,bb).reshape(mask.sum(),-1)
    return M,Dz,Dr

def exterior_rule(order=40):
    # Exterior of the true sphere in the two cut elements.
    # Measure r dr dz, dimensionless, normalized independently of wall measure.
    x,w=sp.leggauss(order); Q,WQ=sp.grid(order)
    zz=np.repeat(Q,len(x))
    lo=np.sqrt(1-zz*zz)
    rr=lo+(1-lo)*np.tile((x+1)/2,len(Q))
    ww=np.repeat(WQ,len(x))*np.tile(w/2,len(Q))*(1-lo)*rr
    return zz,rr,ww/ww.sum()

def target_map(hn,div_target=False):
    z,y=sp.nodes(8)
    Z,R=np.meshgrid(z,y,indexing="ij")
    ss=np.hypot(Z,R).ravel(); rr=R.ravel(); zz=Z.ravel()
    nc=2*hn
    E=np.zeros((len(ss),2,nc)); G=E.copy()
    ext=ss>1+1e-12
    for k,c in enumerate(np.eye(nc)):
        E[ext,:,k]=sp.lamb(zz[ext],rr[ext],c)
    support=(ss>=sp.CUT)&(ss<1-1e-12)
    ids=[np.flatnonzero(support&((rr>1e-12)|(k==0))) for k in range(2)]
    q,w=sp.grid(256); W=np.sqrt(w/2)
    M=sp.trace_matrix(z,y,q); D=sp.radial_trace_matrix(z,y,q)
    exact=np.stack([sp.lamb_radial(q,v) for v in np.eye(nc)],axis=-1)
    reg,eta=sp.LAM
    blocks=[]; rhs=[]
    for k,i in enumerate(ids):
        blocks.append(np.vstack([M[:,i]*W[:,None],
                    eta*D[:,i]*W[:,None],reg*np.eye(len(i))]))
        rhs.append(np.vstack([-(M@E[:,k,:])*W[:,None],
                    eta*(exact[:,k,:]-D@E[:,k,:])*W[:,None],
                    np.zeros((len(i),nc))]))
    B=block_diag(*blocks); b=np.vstack(rhs)
    if div_target:
        # Coefficient eta is inherited from the existing dimensionless
        # radial derivative weight, not tuned against a CFD result.
        qz,qr,qw=exterior_rule()
        M0,Dz,Dr=matrices(z,y,qz,qr)
        Rop=Dr+M0/qr[:,None]
        B=np.vstack([B,eta*np.sqrt(qw)[:,None]*
                     np.hstack([Dz[:,ids[0]],Rop[:,ids[1]]])])
        b=np.vstack([b,-eta*np.sqrt(qw)[:,None]*
                     (Dz@E[:,0,:]+Rop@E[:,1,:])])
    sol=np.linalg.lstsq(B,b,rcond=None)[0]
    for k,i in enumerate(ids):
        G[i,k,:]=sol[sum(len(j) for j in ids[:k]):sum(len(j) for j in ids[:k+1])]
    req(np.max(abs(G[~support]))==0 and np.max(abs(G[rr<1e-12,1,:]))==0,
        "ghost support or axis condition")
    req(np.isfinite(G).all(),"nonfinite ghost map")
    return z,y,E,G

def model_metrics(model,c):
    z,y,E,G=model
    v=(E+G)@np.asarray(c).ravel()
    mu,w=sp.grid(512); r=np.sqrt(1-mu*mu)
    M,Dz,Dr=matrices(z,y,mu,r)
    uv=sp.rotate(M@v,mu)
    dw=(Dz@v[:,0]+(Dr+M/r[:,None])@v[:,1])/A
    zz,rr,ww=exterior_rule()
    M,Dz,Dr=matrices(z,y,zz,rr)
    de=(Dz@v[:,0]+(Dr+M/rr[:,None])@v[:,1])/A
    return {"Un_rms":sp.wrms(uv[:,0],w),"Ut_rms":sp.wrms(uv[:,1],w),
            "wall_strong_div_rms":sp.wrms(dw,w),
            "exterior_cut_strong_div_rms":sp.wrms(de,ww),
            "max_abs_ghost":float(np.max(abs(G@np.asarray(c).ravel()))),
            "scope":"fixed-coefficient analytical target polynomial, not coupled CFD"}

def shell_rule(q,order):
    # Split at intersections of the sphere q*a with the uniform element faces.
    req(1<q<np.sqrt(2),"shell rule range")
    a=np.sqrt(1-1/q**2)
    edges=sorted(set([-1.,-1/q,-a,0.,a,1/q,1.]))
    x,w=sp.leggauss(order)
    mu=np.concatenate([(u+l)/2+(u-l)/2*x for l,u in zip(edges[:-1],edges[1:])])
    ww=np.concatenate([(u-l)/2*w for l,u in zip(edges[:-1],edges[1:])])
    return mu,ww

def shell_data(field,q,order=64):
    mu,w=shell_rule(q,order)
    r=np.sqrt(1-mu*mu)
    d=field.affine_sample(np.c_[q*mu,q*r])
    return mu,w,d

def fit(mu,w,d,q,hn):
    cc=[]; ut=sp.rotate(d[:,:2],mu)[:,1]
    pp=d[:,2]-np.average(d[:,2],weights=w)
    for n in range(1,hn+1):
        L=sp.Legendre.basis(n);norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(mu);dY=-norm*np.sqrt(1-mu*mu)*L.deriv()(mu)
        mat=sp.extraction_matrix(n,q)
        rhs=2*np.pi*np.array([A*A/NU**2*np.dot(w*Y,pp),
                             A/NU*np.dot(w*dY,ut)])
        cc.extend(np.linalg.solve(mat,rhs))
    return np.array(cc)

def shell_errors(mu,w,d,q,c):
    z=q*mu;r=q*np.sqrt(1-mu*mu)
    v=sp.lamb(z,r,c,True)
    err=sp.rotate(v[:,:2]-d[:,:2],mu)
    pe=v[:,2]-d[:,2];pe-=np.average(pe,weights=w)
    # Independent vorticity observable, not used in the fit.
    h=1e-5
    dz=(sp.lamb(z+h,r,c)-sp.lamb(z-h,r,c))/(2*h*A)
    dr=(sp.lamb(z,r+h,c)-sp.lamb(z,r-h,c))/(2*h*A)
    om=d[:,5]-d[:,4]; oml=dz[:,1]-dr[:,0]
    return {"Un_rms":sp.wrms(err[:,0],w),"Ut_rms":sp.wrms(err[:,1],w),
            "vector_rms":sp.wrms(np.linalg.norm(err,axis=1),w),
            "gauge_free_pressure_rms":sp.wrms(pe,w),
            "vorticity_rms_error":sp.wrms(oml-om,w),
            "numerical_vorticity_rms":sp.wrms(om,w)}

def strong_momentum(field,q,order=32):
    """Element-interior strong spatial residual of steady NS/Stokes.
    NOT the actual assembled masked BDF2 discrete weak residual."""
    mu,w=shell_rule(q,order)
    xy=np.c_[q*mu,q*np.sqrt(1-mu*mu)]*A
    _,k=field.tree.query(xy)
    ref=np.clip(2*(xy-field.center[k])/A,-1,1)
    B=field.B; a,b=B(ref[:,0]),B(ref[:,1])
    dz,dr=B.derivative(ref[:,0])*2/A,B.derivative(ref[:,1])*2/A
    dzz=B.derivative(ref[:,0],der=2)*(2/A)**2
    drr=B.derivative(ref[:,1],der=2)*(2/A)**2
    V=field.V[k]; P=field.P[k]
    ev=lambda x,y:np.einsum("qi,qj,qcij->qc",x,y,V)
    ep=lambda x,y:np.einsum("qi,qj,qij->q",x,y,P)
    u=ev(a,b); gz=ev(dz,b); gr=ev(a,dr); r=xy[:,1]
    lap=ev(dzz,b)+ev(a,drr)+gr/r[:,None]
    lap[:,1]-=u[:,1]/r**2
    conv=u[:,0,None]*gz+u[:,1,None]*gr
    gradp=np.c_[ep(dz,b),ep(a,dr)]
    visc=NU*lap
    norms=lambda v:sp.wrms(np.linalg.norm(v,axis=1),w)
    return {"convective_acceleration_rms":norms(conv),
            "viscous_acceleration_rms":norms(visc),
            "pressure_gradient_rms":norms(gradp),
            "steady_Stokes_residual_rms":norms(gradp-visc),
            "steady_NS_spatial_residual_rms":norms(conv+gradp-visc),
            "scope":"one-sided element-interior derivatives, no temporal or assembled weak terms"}

def change_sub(usr,name,edits):
    start=usr.index("      subroutine "+name)
    import re
    m=re.search(r"(?im)^      (?:subroutine|(?:real|integer|logical) function|function) \w+",usr[start+10:])
    end=start+10+m.start() if m else len(usr)
    text=usr[start:end]
    for old,new,count in edits:
        req(text.count(old)==count,f"{name}: unexpected anchor {old!r}")
        text=text.replace(old,new)
    return usr[:start]+text+usr[end:]

def patch_source(usr,hn,model):
    z,y,E,G=model
    nc=2*hn
    if hn!=3:
        req(hn==5,"only one new harmonic candidate")
        usr=change_sub(usr,"s35ad_axisym8_update",[
            ("do s35n=1,3","do s35n=1,5",2),
            ("do ne_k=1,3","do ne_k=1,5",1),
            ("harmonic degree N=3 is fixed.","active harmonic degree N=5.",1)])
        for name in ("s35ad_axisym8_vel","s35ad_axisym8_press"):
            usr=change_sub(usr,name,[("do s35n=1,3","do s35n=1,5",1)])
        usr=change_sub(usr,"sn9n_core_pressure",[("do n=1,3","do n=1,5",1)])
        usr=change_sub(usr,"sf_safety_check",[("(1:3)","(1:5)",8)])
        usr=change_sub(usr,"sn_dump_nodes",[
            ("'targetr inside cage P1 F1 P2 F2 P3 F3'",
             "'targetr inside cage P1 F1 P2 F2 P3 F3 P4 F4 P5 F5'",1),
            ("2I4,1x,1p6e24.15","2I4,1x,1p10e24.15",1),
            ("sn_k=1,3)","sn_k=1,5)",1)])
        # Legacy lmax remains 3 because separate legacy geometry guards
        # require it. Active s35ad_lamb8 mode count is explicit and independent.
    start,end,g=sp.get_sub(usr,"sn_apply_ghost")
    if hn!=3:
        g=sp.once(g,"sn_map(17,9,2,6)","sn_map(17,9,2,10)")
        g=sp.once(g,"sn_c(6)","sn_c(10)")
        g=sp.once(g,"do sn_k=1,3","do sn_k=1,5")
        g=sp.once(g,"do sn_k=1,6","do sn_k=1,10")
    a=g.index("      data sn_z /"); b=g.index("      sn_tol=1.0d-8",a)
    new=sp.fdata("sn_z",z)+sp.fdata("sn_r",y)
    M=G.reshape(17,9,2,nc)
    for k in range(nc):
        for comp in range(2):
            for j in range(9):
                new+=sp.fdata(f"(sn_map(i,{j+1},{comp+1},{k+1}),i=1,17)",M[:,j,comp,k])
    req(all(len(l)<=72 for l in new.splitlines()),"fixed-form DATA line length")
    g=g[:a]+new+"\n"+g[b:]
    usr=usr[:start]+g+usr[end:]
    req(r"\n" not in usr,"literal newline in Fortran")
    req("subroutine so_prepare_graddiv" not in usr,"wrong base")
    return usr

def prepare(args):
    src,rows,hist,raw,com=verify_base(args.previous)
    root=args.out
    req(not root.exists(),"output exists; never overwrite")
    req(len(set(args.variants))==len(args.variants),"duplicate variants")
    u=(src/"set.usr").read_text()
    # Audit actual final binary before patching. Mode fits are not a restart.
    field=sp.Field(src/"set0.f00004")
    mu,w,d=shell_data(field,1.14); c5=fit(mu,w,d,1.14,5)
    models={n:target_map(VARIANTS[n],n.endswith("DIV_TARGET")) for n in args.variants}
    base=target_map(3,False)
    req(np.max(abs(base[3].reshape(17,9,2,6)-sp.stored_map(u)))<1e-10,
        "original GRAD_MOD map not reproduced")
    patches={n:patch_source(u,VARIANTS[n],model) for n,model in models.items()}
    root.mkdir(parents=True)
    cfg={}
    for name in args.variants:
        hn=VARIANTS[name]; d=root/name;d.mkdir()
        for _,rel in rows:
            dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/rel,dst)
        (d/"set.usr").write_text(patches[name])
        sl=(d/"set.slurm").read_text()
        sl=sp.once(sl,"#SBATCH --job-name=SN9N32_HARMONIC",
                   "#SBATCH --job-name=SN9Q_"+("HN5" if hn==5 else "DIV"))
        sl=sp.once(sl,'echo "SN9N P8_CORE_HARMONIC cold-start, ranks=32"',
                   f'echo "SN9Q {name} cold-start, ranks=32"')
        (d/"set.slurm").write_text(sl)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        conf=json.loads((d/"sf_config.json").read_text())
        conf.update(order=8,pressure_order=8,ranks=32,ccmt=False,steps=STEPS,
                    dt=DT,beta=BETA,active_hn=hn,stage9q_variant=name,
                    pressure_rhs="unmodified 9N PLAN4",
                    status="experimental_MPI_unvalidated")
        sp.dump(d/"sf_config.json",conf)
        (d/"QH_READY").write_text("Stage9Q 9N original-coupling independent candidate\n")
        c=np.r_[com[-1],c5[6:]] if hn==5 else com[-1]
        model=models[name]
        sp.dump(d/"sq_target_preflight.json",{
            "baseline":model_metrics(base,com[-1]),"candidate":model_metrics(model,c),
            "condition_numbers":[float(np.linalg.cond(sp.extraction_matrix(n,1.14)))
                                 for n in range(1,hn+1)]})
        np.savez(d/"sp_ghost_map.npz",z=model[0],r=model[1],E=model[2],G=model[3],
                 sn_map=model[3].reshape(17,9,2,2*hn),order=8,active_hn=hn,
                 regularization=np.array(sp.LAM),
                 exterior_divergence_weight=(sp.LAM[1] if name.endswith("DIV_TARGET") else 0.))
        sp.write_manifest(d,[r for _,r in rows]+["sq_target_preflight.json"])
        cfg[name]=conf
    # Freeze references for direct raw-field comparisons at matched physical times.
    refs=[]; grid=sp.common_grid(); mu,w=sp.gauss_wall()
    for k in (20000,40000):
        f=sp.Field(src/f"set0.f{k//10000:05d}")
        p=root/f"sq_baseline_t{k:06d}.npz"
        np.savez(p,grid=grid,data=f.affine_sample(grid[:,:2]),wall=f.wall(mu),
                 mu=mu,w=w,time=f.time,coeff=com[k])
        refs.append(sp.sha(p)+"  "+p.name+"\n")
    (root/"SQ_REFERENCE_SHA256.txt").write_text("".join(refs))
    sp.dump(root/"QH_PAIR.json",cfg)
    (root/"QH_PAIR_READY").write_text(sp.sha(root/"QH_PAIR.json")+"\n")
    check(root)

def check(root):
    req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(bool(cfg),"empty candidate set")
    for h,p in sp.readmanifest(root/"SQ_REFERENCE_SHA256.txt"):
        req(sp.sha(root/p)==h,"baseline reference checksum")
    for name,c in cfg.items():
        req(name in VARIANTS and c["active_hn"]==VARIANTS[name] and c["ranks"]==32
            and c["steps"]==STEPS and c["dt"]==DT,"configuration mismatch")
        sp.verify(root/name)
        subprocess.run(["bash","-n",str(root/name/"set.slurm")],check=True)
        print(name,"CHECKSUM PASS")
    return cfg

def analyze(args):
    root=args.out;cfg=check(root)
    report=root/"stage9q_analysis"
    req(not report.exists(),"analysis output exists; preserve previous output")
    report.mkdir()
    result={"cases":{},"BF_comparison":{"available":False}}
    if args.bf_field:
        try: result["BF_comparison"]={"available":True,"metadata":sp.reference_bf(args.bf_field,report)}
        except Exception as e: result["BF_comparison"]={"available":False,"error":str(e),"traceback":traceback.format_exc()}
    for name,c in cfg.items():
        try:
            sp.ACTIVE_HN=c["active_hn"]
            r=sp.case_audit(root/name,8,DT,STEPS,report/name,expected_beta=BETA,ranks=32)
            for k in (20000,40000):
                p=report/name/f"native_t{k:06d}.npz"
                if not p.exists():continue
                with np.load(p,allow_pickle=False) as x,np.load(root/f"sq_baseline_t{k:06d}.npz",allow_pickle=False) as y:
                    req(np.array_equal(x["grid"],y["grid"]),"sample grid mismatch")
                    r["checkpoints"][str(k)]["difference_vs_9N"]=sp.region_errors(x["grid"],x["data"],y["data"])
                if k==20000 and result["BF_comparison"]["available"]:
                    r["BF_comparison"]=sp.compare_bf(p,report/"bf_reference_t0p4.npz")
            result["cases"][name]=r
            sp.dump(report/name/"case_audit.json",r)
        except Exception as e:
            result["cases"][name]={"error":str(e),"traceback":traceback.format_exc()}
            print(name,"AUDIT ERROR",str(e))
        finally: sp.ACTIVE_HN=3
    sp.dump(report/"stage9q_audit.json",result)

def audit_baseline(args):
    src,rows,hist,raw,com=verify_base(args.previous)
    root=args.out;req(not root.exists(),"audit output exists")
    root.mkdir(parents=True)
    grid=sp.common_grid()
    result={"scope":"read-only existing 9N field, no new CFD",
            "checkpoints":{},"lag_residual":{}}
    for k in (0,1,10,100,1000,10000,20000,30000,40000):
        prev=com[max(0,k-1)]
        # This is an observed staggered extraction discrepancy, NOT a true
        # same-time fixed-point residual from a frozen-history re-solve.
        result["lag_residual"][str(k)]={
            "time":float(k*DT),
            "raw_minus_previous_committed_relative":float(np.linalg.norm(raw[k]-prev)/max(1,np.linalg.norm(raw[k]))),
            "committed_change_relative":float(np.linalg.norm(com[k]-prev)/max(1,np.linalg.norm(com[k])))}
    for k in (20000,40000):
        f=sp.Field(src/f"set0.f{k//10000:05d}")
        tag=f"t{k:06d}"
        m,_,_=sp.field_audit(f,com[k],grid,root,tag)
        mu,w,d=shell_data(f,1.14,64);cc=fit(mu,w,d,1.14,6)
        result["checkpoints"][str(k)]={"wall":m,"shell_fit_coefficients_HN6":cc.reshape(-1,2).tolist(),
              "shell_errors":{},"strong_spatial_momentum":{},"quadrature":{}}
        r=result["checkpoints"][str(k)]
        for n in (8,16,32,64):
            mm,ww,dd=shell_data(f,1.14,n)
            cn=fit(mm,ww,dd,1.14,6)
            r["quadrature"][str(n)]={"relative_HN6_vs_QE64":float(np.linalg.norm(cn-cc)/max(1,np.linalg.norm(cc)))}
        for q in (1.08,1.14,1.2):
            mm,ww,dd=shell_data(f,q,64)
            r["shell_errors"][str(q)]={str(hn):shell_errors(mm,ww,dd,q,cc[:2*hn]) for hn in (3,4,5,6)}
            r["strong_spatial_momentum"][str(q)]=strong_momentum(f,q)
    if args.bf_field:
        try:
            result["BF_comparison"]={"available":True,"metadata":sp.reference_bf(args.bf_field,root),
               "9N_t0p4":sp.compare_bf(root/"native_t020000.npz",root/"bf_reference_t0p4.npz")}
        except Exception as e:result["BF_comparison"]={"available":False,"error":str(e),"traceback":traceback.format_exc()}
    else: result["BF_comparison"]={"available":False,"reason":"BF field not supplied"}
    sp.dump(root/"stage9q_baseline_audit.json",result)
    print(root/"stage9q_baseline_audit.json")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("prepare");a.add_argument("--previous",type=Path,required=True);a.add_argument("--out",type=Path,required=True)
    a.add_argument("--variants",nargs="+",choices=list(VARIANTS),default=list(VARIANTS))
    a=sub.add_parser("check");a.add_argument("--out",type=Path,required=True)
    a=sub.add_parser("analyze");a.add_argument("--out",type=Path,required=True);a.add_argument("--bf-field",type=Path)
    a=sub.add_parser("audit-baseline");a.add_argument("--previous",type=Path,required=True);a.add_argument("--out",type=Path,required=True);a.add_argument("--bf-field",type=Path)
    a=sub.add_parser("collect");a.add_argument("--out",type=Path,required=True);a.add_argument("--archive",type=Path,required=True)
    args=p.parse_args()
    if args.mode=="prepare":prepare(args)
    elif args.mode=="check":check(args.out)
    elif args.mode=="analyze":analyze(args)
    elif args.mode=="audit-baseline":audit_baseline(args)
    elif args.mode=="collect":
        args.extra_scripts=[Path(__file__).resolve()]
        sp.collect(args)
if __name__=="__main__":main()
