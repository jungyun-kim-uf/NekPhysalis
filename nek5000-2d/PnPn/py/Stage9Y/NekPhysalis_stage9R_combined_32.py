#!/usr/bin/env python3
"""Stage9R: HN5 + DIV_TARGET factorial completion, 32-rank full run.
Also recover BF comparisons without dense angular endpoint inversion, and
audit alternative spherical harmonic moments OFFLINE (no solver changes).
Requires the unchanged Stage9P_all_orders and Stage9Q improvement modules.
All source cases are read-only. No exact trace, direct forcing or new .par keys.
"""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(k,"1")
import argparse, json, re, shutil, subprocess, traceback
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9Q_parallel_improvements as sq

NAME="P8_HARMONIC_HN5_DIV_TARGET"
HN5="P8_HARMONIC_HN5"
DIV="P8_HARMONIC_DIV_TARGET"
DT=2e-5
STEPS=40000
BETA=.01
RANKS=32
BASE_MANIFEST="0cebfe7eee952b0ef2faeab66306f52a396087ff1e8a1f0ed1fc2fef603e9974"
BASE_FINAL="0517259c4acc91fb3ce2c2ba4153473dd6e1b6d04f4d7bc5282055406715cc72"
DIV_FINAL="ba2e6e6a49379f5143dc724110eb81634524ab9e87a21188eb8dbd3497973326"
BF_SAVED_HASHES={
    "f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350",
    "42902ac0309c6be6f071faa9bb8af6bf2d1a6b28cdcf3e9126d92200242e5a5c",
}
req=sp.req

def parse_map(usr,hn):
    _,_,g=sp.get_sub(usr,"sn_apply_ghost")
    M=np.zeros((17,9,2,2*hn)); seen=set()
    for m in re.finditer(r"data \(sn_map\(i,(\d+),(\d+),(\d+)\),i=1,17\) /\n(.*?) /",g,re.S):
        j,k,l=map(int,m.groups()[:3])
        vals=[float(v.lower().replace("d","e")) for v in re.findall(r"[+-]?\d+\.\d+d[+-]\d+",m.group(4),re.I)]
        req(1<=j<=9 and 1<=k<=2 and 1<=l<=2*hn and len(vals)==17 and
            (j,k,l) not in seen,"invalid ghost DATA")
        M[:,j-1,k-1,l-1]=vals;seen.add((j,k,l))
    req(len(seen)==9*2*2*hn,"incomplete ghost DATA")
    return M

def patch_map(usr,model):
    z,y,E,G=model
    a,b,g=sp.get_sub(usr,"sn_apply_ghost")
    i=g.index("      data sn_z /");j=g.index("      sn_tol=1.0d-8",i)
    req("sn_map(17,9,2,10)" in g and "sn_c(10)" in g,"not HN5 source")
    M=G.reshape(17,9,2,10)
    block=sp.fdata("sn_z",z)+sp.fdata("sn_r",y)
    for k in range(10):
        for comp in range(2):
            for jj in range(9):
                block+=sp.fdata(f"(sn_map(i,{jj+1},{comp+1},{k+1}),i=1,17)",M[:,jj,comp,k])
    req(all(len(line)<=72 for line in block.splitlines()),"fixed-form DATA width")
    out=usr[:a]+g[:i]+block+"\n"+g[j:]+usr[b:]
    req(np.max(abs(parse_map(out,5)-M))<1e-15,"roundtrip ghost map")
    req(r"\n" not in out,"literal newline in generated Fortran")
    req("subroutine so_prepare_graddiv" not in out,"9O correction is prohibited")
    return out

def make_patch(src):
    usr=(src/"set.usr").read_text()
    old=sq.target_map(5,False)
    new=sq.target_map(5,True)
    req(np.max(abs(parse_map(usr,5)-old[3].reshape(17,9,2,10)))<1e-10,
        "could not reproduce HN5 input map")
    sp.ACTIVE_HN=5
    _,raw,com,last,rec=sp.coefficient_history(src)
    req(last==STEPS and rec<1e-10,"source coefficient history")
    def metrics(model):
        z,y,E,G=model; result=sq.model_metrics(model,com[-1])
        mu=np.cos(np.linspace(0,np.pi,14401))
        v=sp.rotate(sp.trace_matrix(z,y,mu)@((E+G)@com[-1]),mu)
        result["Un_sample_max"],result["Ut_sample_max"]=map(float,np.max(abs(v),axis=0))
        return result
    m0,m1=metrics(old),metrics(new)
    req(m1["exterior_cut_strong_div_rms"]<m0["exterior_cut_strong_div_rms"],
        "combined model does not improve exterior target divergence")
    return patch_map(usr,new),new,{"source_HN5":m0,"combined":m1,
            "source_final_coefficients":com[-1].tolist(),
            "scope":"frozen coefficients; not evidence of coupled CFD improvement"}

def validate_bf(path):
    path=Path(path)
    with np.load(path,allow_pickle=False) as f:
        required={"grid","data","valid","mu","w","wall","time"}
        req(required.issubset(f.files),"BF reference NPZ schema")
        grid,mu,w=sp.common_grid(),*sp.gauss_wall()
        req(np.allclose(grid,f["grid"],rtol=1e-10,atol=2e-13) and
            np.allclose(mu,f["mu"],rtol=1e-10,atol=2e-13) and
            np.allclose(w,f["w"],rtol=1e-10,atol=2e-13),"BF coordinates/weights mismatch")
        mu,w=f["mu"],f["w"]
        req(abs(float(f["time"])-.4)<1e-8,"BF time must be 0.4")
        req(f["data"].shape==(len(grid),7) and f["wall"].shape==(len(mu),7)
            and f["valid"].shape==(len(grid),),"BF dimensions")
        req(np.all(f["valid"]) and np.isfinite(f["data"]).all()
            and np.isfinite(f["wall"]).all(),"BF incomplete/nonfinite")
        v,_=sp.wall_values(f["wall"],mu,w)
        cp=float(8*w@(-v[:,2]*mu))
        cv=float(8*w@(v[:,6]*mu-v[:,3]*np.sqrt(1-mu*mu)))
        req(max(sp.wrms(v[:,0],w),sp.wrms(v[:,1],w))<=1e-7,"BF wall velocity not zero")
        req(abs(cp-sp.BF_CD["Cd_pressure"])<2e-4 and
            abs(cv-sp.BF_CD["Cd_viscous"])<2e-4,"BF force cross-check failed")
        return {"path":str(path),"sha256":sp.sha(path),
                "known_9Q_archive_hash":sp.sha(path) in BF_SAVED_HASHES,
                "time":.4,"valid_points":int(f["valid"].sum()),
                "wall_quadrature_points":len(mu),
                "Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv,
                "scope":"stored BF interpolation; no original-geometry verification unless built from raw BF field"}

def make_bf(field_path,out):
    # Intentionally omit the old dense-theta inversion: the independent
    # Gauss-node wall comparison is sufficient for norms and distributions.
    field=sp.Field(field_path)
    req(field.n==25 and not field.affine and abs(field.time-.4)<1e-8,"not P24 BF t=.4")
    grid=sp.common_grid();mu,w=sp.gauss_wall()
    samples,valid=field.curved_sample(grid[:,:2]);wall,geom=field.bf_wall(mu)
    np.savez(out,grid=grid,data=samples,valid=valid,mu=mu,w=w,wall=wall,time=field.time)
    meta=validate_bf(out)
    meta.update(raw_field=str(field_path),raw_field_sha256=sp.sha(field_path),geometry=geom)
    return meta

def compare(candidate,bf,out,label):
    with np.load(candidate,allow_pickle=False) as c,np.load(bf,allow_pickle=False) as b:
        req(all(c[k].shape==b[k].shape and np.allclose(c[k],b[k],rtol=1e-10,atol=2e-13)
                for k in ("grid","mu","w")),"candidate/BF sample coordinates mismatch")
        req(abs(float(c["time"])-float(b["time"]))<1e-8,"candidate/BF time mismatch")
        req(c["data"].shape==b["data"].shape and c["wall"].shape==b["wall"].shape
                and np.isfinite(c["data"]).all() and np.isfinite(c["wall"]).all(),"candidate invalid")
        mu,w=b["mu"],b["w"]
        cv,_=sp.wall_values(c["wall"],mu,w);bv,_=sp.wall_values(b["wall"],mu,w)
        e=cv-bv
        result={"volume_velocity":sp.region_errors(b["grid"],c["data"],b["data"],b["valid"]),
                "BF_wall_Un_RMS":sp.wrms(bv[:,0],w),"BF_wall_Ut_RMS":sp.wrms(bv[:,1],w)}
        for name,col in (("pressure",2),("shear",3),("normal_traction",4)):
            result["wall_"+name+"_RMS"]=sp.wrms(e[:,col],w)
            result[name+"_relative_RMS"]=sp.wrms(e[:,col],w)/max(sp.wrms(bv[:,col],w),1e-30)
        result["wall_traction_vector_RMS"]=sp.wrms(np.hypot(e[:,3],e[:,4]),w)
        result["traction_vector_relative_RMS"]=result["wall_traction_vector_RMS"]/max(sp.wrms(np.hypot(bv[:,3],bv[:,4]),w),1e-30)
        # CSV in physical polar-angle order, on the actual common Gauss points.
        theta=np.degrees(np.arccos(mu));i=np.argsort(theta)
        names=("Un","Ut","p","shear","Tn","div","viscous_Tn")
        header=["theta_deg","mu","surface_RMS_weight"]
        for prefix in ("candidate_","BF_","error_"):
            header.extend(prefix+n for n in names)
        np.savetxt(out/f"{label}_BF_surface_gauss.csv",
            np.c_[theta,mu,w,cv,bv,cv-bv][i],delimiter=",",comments="",header=",".join(header))
        cp=float(8*w@(-cv[:,2]*mu));cvd=float(8*w@(cv[:,6]*mu-cv[:,3]*np.sqrt(1-mu*mu)))
        result["raw_Cd"]={"Cd_pressure":cp,"Cd_viscous":cvd,"Cd":cp+cvd}
        result["raw_Cd_relative_error_vs_stored_BF"]={
            k:(result["raw_Cd"][k]-ref)/ref for k,ref in sp.BF_CD.items()}
    return result

def prepare(args):
    prev=args.previous;src=prev/HN5;root=args.out
    req(not root.exists(),"output already exists; preserve earlier directories")
    req(sp.sha(src/"QH_INPUT_SHA256.txt")==BASE_MANIFEST,"not exact archived 9Q HN5 source")
    rows=sp.verify(src)
    req(len(rows)==166,"unexpected 9Q manifest length")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 32","HN5 source incomplete")
    req(sp.sha(src/"set0.f00004")==BASE_FINAL,"HN5 field mismatch")
    usr,model,pf=make_patch(src)
    if args.bf_npz is not None: validate_bf(args.bf_npz)
    root.mkdir(parents=True);d=root/NAME;d.mkdir()
    for _,rel in rows:
        dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/rel,dst)
    (d/"set.usr").write_text(usr)
    sl=(d/"set.slurm").read_text()
    sl=sp.once(sl,"#SBATCH --job-name=SN9Q_HN5","#SBATCH --job-name=SN9R_COMBINED")
    sl=sp.once(sl,'echo "SN9Q P8_HARMONIC_HN5 cold-start, ranks=32"',
        f'echo "SN9R {NAME} cold-start, ranks=32"')
    (d/"set.slurm").write_text(sl);subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
    cfg=json.loads((d/"sf_config.json").read_text())
    cfg.update(stage9r_variant=NAME,source_case="9Q HN5",active_hn=5,
        exterior_divergence_weight=sp.LAM[1],status="experimental_MPI_unvalidated")
    sp.dump(d/"sf_config.json",cfg)
    (d/"QH_READY").write_text("Stage9R factorial combination; original Physalis coupling\n")
    sp.dump(d/"sq_target_preflight.json",pf)
    z,y,E,G=model
    np.savez(d/"sp_ghost_map.npz",z=z,r=y,E=E,G=G,sn_map=G.reshape(17,9,2,10),
        order=8,active_hn=5,regularization=np.array(sp.LAM),exterior_divergence_weight=sp.LAM[1])
    sp.write_manifest(d,[rel for _,rel in rows])
    # Freeze existing Q cases as read-only sampled references; not restart data.
    refs=[]
    for name in (HN5,DIV):
        case=prev/name; hn=5 if name==HN5 else 3
        req((case/"QH_COMPLETE").read_text().strip()=="40000 32","9Q reference incomplete")
        req(sp.sha(case/"set0.f00004")== (BASE_FINAL if hn==5 else DIV_FINAL),"9Q final binary mismatch")
        sp.ACTIVE_HN=hn
        _,_,com,last,rec=sp.coefficient_history(case)
        req(last==STEPS and rec<1e-10,"9Q reference coefficient history")
        for k in (20000,40000):
            f=sp.Field(case/f"set0.f{k//10000:05d}")
            req(f.step==k and abs(f.time-k*DT)<1e-8 and f.affine and f.n==9,"9Q reference field")
            grid=sp.common_grid();mu,w=sp.gauss_wall()
            p=root/f"reference_{name}_t{k:06d}.npz"
            np.savez(p,grid=grid,data=f.affine_sample(grid[:,:2]),wall=f.wall(mu),
                     mu=mu,w=w,time=f.time,coeff=com[k])
            refs.append(p)
    if args.bf_npz:
        p=root/"bf_reference_t0p4.npz";shutil.copy2(args.bf_npz,p);refs.append(p)
    (root/"SR_REFERENCE_SHA256.txt").write_text("".join(sp.sha(p)+"  "+p.name+"\n" for p in refs))
    sp.dump(root/"QH_PAIR.json",{NAME:cfg});(root/"QH_PAIR_READY").write_text(sp.sha(root/"QH_PAIR.json")+"\n")
    check(root)

def check(root):
    req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(set(cfg)=={NAME},"Stage9R configuration")
    c=cfg[NAME]
    req(c["ranks"]==32 and c["steps"]==40000 and c["dt"]==DT and c["active_hn"]==5
        and c["order"]==8 and c["pressure_order"]==8 and not c["ccmt"],"unexpected case configuration")
    for h,p in sp.readmanifest(root/"SR_REFERENCE_SHA256.txt"):req(sp.sha(root/p)==h,"reference changed")
    sp.verify(root/NAME);subprocess.run(["bash","-n",str(root/NAME/"set.slurm")],check=True)
    print(NAME,"CHECKSUM PASS");return c

def analyze(args):
    root=args.out;check(root)
    report=root/"stage9r_analysis";req(not report.exists(),"analysis exists; retain previous result")
    report.mkdir()
    sp.ACTIVE_HN=5
    r=sp.case_audit(root/NAME,8,DT,STEPS,report/NAME,expected_beta=BETA,ranks=32)
    for k in (20000,40000):
        p=report/NAME/f"native_t{k:06d}.npz"
        if not p.exists():continue
        with np.load(p,allow_pickle=False) as x:
            for n in (HN5,DIV):
                with np.load(root/f"reference_{n}_t{k:06d}.npz",allow_pickle=False) as y:
                    req(np.array_equal(x["grid"],y["grid"]),"sample grid mismatch")
                    r["checkpoints"][str(k)]["difference_vs_"+n]=sp.region_errors(x["grid"],x["data"],y["data"])
    bf=args.bf_npz or root/"bf_reference_t0p4.npz"
    if bf.exists():
        r["BF_reference"]=validate_bf(bf)
        p=report/NAME/"native_t020000.npz"
        if p.exists():r["BF_comparison"]=compare(p,bf,report,NAME)
    sp.dump(report/"stage9r_audit.json",r)
    print(report/"stage9r_audit.json")

def recover(args):
    root=args.out;req(not root.exists(),"audit output exists")
    root.mkdir(parents=True)
    if args.bf_field:
        bf=root/"bf_reference_t0p4.npz";meta=make_bf(args.bf_field,bf)
    else:
        bf=args.bf_npz;meta=validate_bf(bf)
    result={"reference":meta,"cases":{}}
    for spec in args.candidate:
        label,sep,path=spec.partition("=")
        req(sep and re.fullmatch(r"[A-Za-z0-9_.-]+",label) and label not in result["cases"],"candidate LABEL=NPZ")
        result["cases"][label]=compare(Path(path),bf,root,label)
    sp.dump(root/"recovered_BF_audit.json",result)
    print(root/"recovered_BF_audit.json")

# Alternative extraction audit only. Scalar products are normalized by
# basis L2 and observed field L2; no new coefficient is used by the CFD.
def observables(mu,d):
    v=sp.rotate(d[:,:2],mu)
    return np.c_[d[:,2],v[:,1],v[:,0],d[:,5]-d[:,4]]
def model_obs(mu,q,c):
    z=q*mu;r=q*np.sqrt(1-mu*mu)
    d=sp.lamb(z,r,c,True);v=sp.rotate(d[:,:2],mu);h=1e-5
    dz=(sp.lamb(z+h,r,c)-sp.lamb(z-h,r,c))/(2*h*sp.A)
    dr=(sp.lamb(z,r+h,c)-sp.lamb(z,r-h,c))/(2*h*sp.A)
    return np.c_[d[:,2],v[:,1],v[:,0],dz[:,1]-dr[:,0]]
def fit_obs(mu,w,d,q,hn,cols):
    O=observables(mu,d);O[:,0]-=np.average(O[:,0],weights=w)
    scale=np.sqrt(np.average(O**2,axis=0,weights=w))
    req(np.all(scale>1e-20),"zero observable scale")
    cc=[];conds=[];cols=list(cols)
    for n in range(1,hn+1):
        L=sp.Legendre.basis(n);norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(mu);dY=-norm*np.sqrt(1-mu*mu)*L.deriv()(mu)
        basis=np.stack([Y,dY,Y,dY],axis=1)
        weight=w[:,None]*basis/(scale*np.sqrt(np.sum(w[:,None]*basis**2,axis=0)))
        mat=np.column_stack([np.sum(weight*model_obs(mu,q,c),axis=0)[cols]
                    for c in np.eye(2*hn)[2*(n-1):2*n]])
        rhs=np.sum(weight*O,axis=0)[cols]
        sol,_,rank,_=np.linalg.lstsq(mat,rhs,rcond=None)
        req(rank==2,"rank-deficient scalar products")
        cc.extend(sol);conds.append(float(np.linalg.cond(mat)))
    return np.array(cc),conds

def extraction(args):
    root=args.out;req(not root.exists(),"audit output exists");root.mkdir(parents=True)
    result={"scope":"offline scalar-product identification, not a live coupling change","cases":{}}
    for spec in args.field:
        label,sep,path=spec.partition("=")
        req(sep and re.fullmatch(r"[A-Za-z0-9_.-]+",label) and label not in result["cases"],"field LABEL=path")
        f=sp.Field(path)
        req(abs(f.time-args.time)<1e-8,"field time mismatch")
        data={}
        for radius in (1.08,1.14,1.20):
            mu,w=sq.shell_rule(radius,64);xy=np.c_[radius*mu,radius*np.sqrt(1-mu*mu)]
            if f.affine:d=f.affine_sample(xy)
            else:
                d,ok=f.curved_sample(xy);req(np.all(ok),"BF shell not fully covered")
            data[radius]=(mu,w,d)
        mu,w,d=data[1.14]
        entry={"time":f.time,"sha256":sp.sha(path),"fits":{}}
        for hn in (3,5):
            for tag,cols in {"P_UT":(0,1),"P_OMEGA":(0,3),"P_UT_OMEGA":(0,1,3),
                            "P_UT_UN_OMEGA":(0,1,2,3)}.items():
                c,cond=fit_obs(mu,w,d,1.14,hn,cols)
                if tag=="P_UT":
                    ref=sq.fit(mu,w,d,1.14,hn)
                    req(np.linalg.norm(c-ref)/max(1,np.linalg.norm(ref))<1e-9,
                        "original P/Ut scalar products failed independent check")
                entry["fits"][f"HN{hn}_{tag}"]={"coefficients":c.reshape(-1,2).tolist(),
                    "condition_numbers":cond,
                    "shell_errors":{str(q):sq.shell_errors(*data[q],q,c) for q in data}}
        result["cases"][label]=entry
    sp.dump(root/"stage9r_extraction_audit.json",result)
    print(root/"stage9r_extraction_audit.json")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    a=sub.add_parser("prepare");a.add_argument("--previous",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True);a.add_argument("--bf-npz",type=Path)
    a=sub.add_parser("check");a.add_argument("--out",type=Path,required=True)
    a=sub.add_parser("analyze");a.add_argument("--out",type=Path,required=True);a.add_argument("--bf-npz",type=Path)
    a=sub.add_parser("collect");a.add_argument("--out",type=Path,required=True);a.add_argument("--archive",type=Path,required=True)
    a=sub.add_parser("recover-bf");a.add_argument("--out",type=Path,required=True)
    b=a.add_mutually_exclusive_group(required=True);b.add_argument("--bf-npz",type=Path);b.add_argument("--bf-field",type=Path)
    a.add_argument("--candidate",action="append",default=[],help="LABEL=matched-time native NPZ")
    a=sub.add_parser("audit-extraction");a.add_argument("--out",type=Path,required=True)
    a.add_argument("--field",action="append",required=True,help="LABEL=XUP binary")
    a.add_argument("--time",type=float,default=.8)
    args=p.parse_args()
    if args.mode=="prepare":prepare(args)
    elif args.mode=="check":check(args.out)
    elif args.mode=="analyze":analyze(args)
    elif args.mode=="recover-bf":recover(args)
    elif args.mode=="audit-extraction":extraction(args)
    else:
        args.extra_scripts=[Path(__file__).resolve(),Path(sq.__file__).resolve()]
        sp.collect(args)
if __name__=="__main__":main()
