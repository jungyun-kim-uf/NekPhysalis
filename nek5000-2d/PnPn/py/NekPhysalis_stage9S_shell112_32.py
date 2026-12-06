#!/usr/bin/env python3
"""Stage9S: one matched 32-rank q/a=1.12 extraction-radius experiment.
Source is the completed Stage9R HN5+DIV_TARGET case, not a restart.
The same Original Physalis scalar products, native SEM interpolation,
ghost map, PNPN solver, pressure continuation, mesh and time step remain.
Also provides an offline audit of the archived BF shell samples and
the existing Stage9R binary field. BF data are never used by the CFD.
Requires the archived Stage9P, Stage9Q and Stage9R Python modules.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ.setdefault(key,"1")
import argparse
import json
import re
import shutil
import subprocess
from pathlib import Path
import numpy as np
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9Q_parallel_improvements as sq
import NekPhysalis_stage9R_combined_32 as sr

SOURCE="P8_HARMONIC_HN5_DIV_TARGET"
NAME="P8_HN5_DIV_Q112"
BASE_MANIFEST="e71a9b6017ee63c7661e4d9bc1aff822b48af03c757aebe168f6adcddc10a86d"
BASE_FINAL="7ee46adeaa3055c0e9fa103416cd04604f0794b1cd3976039b817ffadc99bd2a"
BASE_MATCHED="a97a07c3d1d4edfec206658e455f558d9b3c77244b044b4b200353b21c50d387"
Q0=1.14
Q=1.12
HN=5
RANKS=32
DT=2e-5
STEPS=40000
BETA=.01
req=sp.req

def rule(q,n):
    mu,w=sq.shell_rule(q,n)
    req(len(mu)==6*n and len(w)==6*n and np.all(w>0)
        and np.all(np.diff(mu)>0) and abs(w.sum()-2)<1e-13,
        "invalid split quadrature")
    return mu,w

def audit_rule(mu,w,q):
    n=len(mu)//6
    req(n in (8,16,32,64) and len(mu)==6*n,"unexpected quadrature size")
    m0,w0=rule(q,n)
    req(np.max(abs(mu-m0))<1e-12 and np.max(abs(w-w0))<1e-12,
        "quadrature coordinates/weights do not match configured radius")
    return n

def raw_replay(mu,w,uz,ur,p,q):
    audit_rule(mu,w,q)
    return sq.fit(mu,w,np.c_[uz,ur,p],q,HN)

def patch_usr(usr):
    # Two assignments: primary initialization and legacy direct diagnostic.
    # Keep the historical fixed 1.14 shell in the multi-radius profile output.
    old="      r_sample_over_a = 1.14000000"
    req(usr.count(old)==2,"unexpected radius assignments")
    out=usr.replace(old,"      r_sample_over_a = 1.12000000")
    out=sp.once(out,"c     Harmonic and CV radii both use q/a=1.140.",
                    "c     Harmonic and CV radii both use q/a=1.120.")
    i,j,s=sp.get_sub(out,"qg_rule8")
    s=sp.once(s,"abs(qg_q-1.14d0)","abs(qg_q-1.12d0)")
    a=s.index("      qg_g(1)=")
    b=s.index("      return",a)
    old_mu,old_w=rule(Q0,16)
    for var,old_values in (("qg_g",old_mu),("qg_w",old_w)):
        parsed=re.findall(r"(?m)^      "+var+r"\((\d+)\)=([^\n]+)$",s[a:b])
        req([int(k) for k,v in parsed]==list(range(1,97)),"old live rule indexing")
        req(np.max(abs(np.array([float(v.replace("d","e")) for k,v in parsed])-old_values))<1e-12,
            "old live rule values")
    mu,w=rule(Q,16)
    block="".join(f"      qg_g({k})={sp.fnum(x)}\n      qg_w({k})={sp.fnum(y)}\n"
                  for k,(x,y) in enumerate(zip(mu,w),1))
    req(all(len(l)<=72 for l in block.splitlines()),"live rule fixed form width")
    out=out[:i]+s[:a]+block+s[b:]+out[j:]
    # All independent diagnostic quadratures must use the same new radius.
    # Preserve the six-segment topology and <=64 DATA continuation chunks.
    for n in (8,16,32,64):
        i,j,s=sp.get_sub(out,f"sp_qcheck{n}")
        a=s.index("      data (sp_mu(")
        b=s.index("      sp_rs=0.005d0*1.14d0",a)
        old_values=[]
        for var in ("sp_mu","sp_w"):
            data=re.findall(r"data \("+var+r"\(i\),i=(\d+),(\d+)\) /\n(.*?) /",s[a:b],re.S)
            vals=[]
            for lo,hi,body in data:
                req(int(lo)==len(vals)+1,"old diagnostic indexing")
                x=[float(v.replace("d","e")) for v in re.findall(
                    r"[+-]?\d+\.\d+d[+-]\d+",body,re.I)]
                req(len(x)==int(hi)-int(lo)+1,"old diagnostic data length")
                vals.extend(x)
            old_values.append(np.array(vals))
        old_mu,old_w=rule(Q0,n)
        req(np.max(abs(old_values[0]-old_mu))<1e-12 and
            np.max(abs(old_values[1]-old_w))<1e-12,"old diagnostic rule values")
        mu,w=rule(Q,n)
        block=""
        for var,values in (("sp_mu",mu),("sp_w",w)):
            for lo in range(0,len(values),64):
                hi=min(lo+64,len(values))
                block+=sp.fdata(f"({var}(i),i={lo+1},{hi})",values[lo:hi])
        req(all(len(l)<=72 for l in block.splitlines()),"diagnostic DATA width")
        s=s[:a]+block+s[b:]
        s=sp.once(s,"      sp_rs=0.005d0*1.14d0","      sp_rs=0.005d0*1.12d0")
        out=out[:i]+s+out[j:]
    req(out.count("r_sample_over_a = 1.12000000")==2 and
        out.count("sp_rs=0.005d0*1.12d0")==4 and
        "abs(qg_q-1.12d0)" in out and r"\n" not in out,
        "incomplete radius patch")
    for name in ("sn_apply_ghost","s35ad_axisym8_vel","s35ad_axisym8_press",
                 "sm_lift_begin","es_native_extract","sm_lift_end","sm_post_pressure"):
        req(sp.get_sub(out,name)[2]==sp.get_sub(usr,name)[2],
            "unintended modification to "+name)
    req(np.array_equal(sr.parse_map(out,HN),sr.parse_map(usr,HN)),"ghost map changed")
    return out

def source_check(prev):
    src=prev/SOURCE
    req(sp.sha(src/"QH_INPUT_SHA256.txt")==BASE_MANIFEST,"not exact archived Stage9R manifest")
    rows=sp.verify(src)
    req(len(rows)==166,"source manifest length")
    req((src/"QH_COMPLETE").read_text().strip()=="40000 32","source not completed")
    req(sp.sha(src/"set0.f00004")==BASE_FINAL,"source final binary mismatch")
    req(sp.sha(src/"set0.f00002")==BASE_MATCHED,"source matched-time binary mismatch")
    return src,rows

def analytical_wall(c,mu,w):
    st=np.sqrt(1-mu*mu)
    vel_p=sp.lamb(mu,st,c,True)
    # At exact analytical no-slip, tangential derivative of velocity is zero.
    # Radial derivatives give the entire Cartesian velocity gradient.
    der=sp.lamb_radial(mu,c)/sp.A
    d=np.c_[vel_p,der[:,0]*mu,der[:,0]*st,der[:,1]*mu,der[:,1]*st]
    return sp.wall_values(d,mu,w)[0]

def wall_errors(v,b,w):
    e=v-b
    return {"pressure_RMS_Pa":sp.wrms(e[:,2],w),
            "shear_RMS_Pa":sp.wrms(e[:,3],w),
            "traction_RMS_Pa":sp.wrms(np.hypot(e[:,3],e[:,4]),w),
            "pressure_relative_RMS":sp.wrms(e[:,2],w)/sp.wrms(b[:,2],w),
            "shear_relative_RMS":sp.wrms(e[:,3],w)/sp.wrms(b[:,3],w),
            "traction_relative_RMS":sp.wrms(np.hypot(e[:,3],e[:,4]),w)/
                                    sp.wrms(np.hypot(b[:,3],b[:,4]),w)}

def field_shell(f,q,n=64):
    mu,w=rule(q,n)
    xy=np.c_[q*mu,q*np.sqrt(1-mu*mu)]
    d=f.affine_sample(xy)
    _,k=f.tree.query(xy*sp.A)
    req(set(f.ids[k])=={71,72,73,74,232,233},"shell no longer crosses same six elements")
    return mu,w,d

def audit_baseline(src,bf_path):
    meta=sr.validate_bf(bf_path)
    f=sp.Field(src/"set0.f00002")
    req(f.affine and f.n==9 and f.step==20000 and abs(f.time-.4)<1e-8,
        "not archived P8 t=.4 field")
    sp.ACTIVE_HN=HN
    _,raw,com,last,rec=sp.coefficient_history(src)
    req(last==STEPS and rec<1e-10,"source history failed")
    g=sp.cage_geometry(*sp.nodes(8))
    maxu=g["velocity_radius_min_max_a"][1]
    req(Q>maxu and Q<np.sqrt(2),"new shell/cage overlap")
    cage=(src/"stage37_cage_audit.dat").read_text().splitlines()[-1].split()
    req(len(cage)==14 and abs(float(cage[1])-Q0)<1e-10 and
        abs(float(cage[5])-maxu)<1e-10 and cage[-1]=="PASS",
        "archived runtime cage geometry mismatch")
    hmean=float(cage[10])
    gap_over_h=(Q-maxu)*sp.A/hmean
    req(hmean>0 and gap_over_h>=.15,
        "new radius below existing cage-gap warning threshold")
    result={"scope":"offline frozen-field fits only; not coupled CFD predictions",
            "BF_reference":meta,"source_field_sha256":sp.sha(f.path),
            "cage_max_radius_a":maxu,"old_gap_a":Q0-maxu,
            "new_gap_a":Q-maxu,"new_gap_m":(Q-maxu)*sp.A,
            "new_gap_over_h_gll_mean":gap_over_h,
            "source_cage_counts":[int(float(cage[2])),int(float(cage[3]))],
            "source_pressure_cage_radius_min_max_a":[float(cage[6]),float(cage[7])],
            "source_coefficient_recurrence_rel":rec,"frozen_NekPhysalis":{},
            "stored_BF_shell_fit":{}}
    with np.load(bf_path,allow_pickle=False) as b:
        mu,w=b["mu"],b["w"]
        bw,_=sp.wall_values(b["wall"],mu,w)
        cw,_=sp.wall_values(f.wall(mu),mu,w)
        lw=analytical_wall(com[20000],mu,w)
        result["actual_SEM_vs_BF"]=wall_errors(cw,bw,w)
        result["committed_Lamb_vs_BF"]=wall_errors(lw,bw,w)
        ep=cw[:,2]-lw[:,2];el=lw[:,2]-bw[:,2]
        e=ep+el
        result["pressure_error_decomposition"]={
            "SEM_minus_Lamb_RMS":sp.wrms(ep,w),"Lamb_minus_BF_RMS":sp.wrms(el,w),
            "SEM_minus_BF_RMS":sp.wrms(e,w),"weighted_cross_term_Pa2":float(2*w@(ep*el)),
            "orthonormal_Legendre_coefficients_Pa":[
              {"n":n,"SEM_minus_BF":float(w@(np.sqrt(2*n+1)*sp.Legendre.basis(n)(mu)*e)),
               "SEM_minus_Lamb":float(w@(np.sqrt(2*n+1)*sp.Legendre.basis(n)(mu)*ep)),
               "Lamb_minus_BF":float(w@(np.sqrt(2*n+1)*sp.Legendre.basis(n)(mu)*el))}
               for n in range(1,17)]}
        held={q:field_shell(f,q) for q in (1.08,1.20)}
        for q in (Q,Q0):
            m,ww,d=field_shell(f,q)
            c=sq.fit(m,ww,d,q,HN)
            m16,w16,d16=field_shell(f,q,16)
            c16=sq.fit(m16,w16,d16,q,HN)
            result["frozen_NekPhysalis"][str(q)]={
                "coefficients":c.tolist(),"QE16_to_QE64":float(np.linalg.norm(c16-c)/max(1,np.linalg.norm(c))),
                "extraction_matrix_condition_numbers":[float(np.linalg.cond(sp.extraction_matrix(n,q)))
                                                       for n in range(1,HN+1)],
                "wall_Lamb_vs_BF":wall_errors(analytical_wall(c,mu,w),bw,w),
                "Lamb_Cd":sp.drag(c),
                "held_out_NekPhysalis_shells":{str(r):sq.shell_errors(*v,r,c) for r,v in held.items()}}
        # Existing BF NPZ has 48 radial layers with 128 angular samples.
        # Use nearest actual stored layer, never pretend it is exact q.
        mask=np.isin(b["grid"][:,3],[1,2])
        gg=b["grid"][mask].reshape(48,128,4)
        dd=b["data"][mask].reshape(48,128,7)
        xx,ww=sp.leggauss(128)
        rr=np.hypot(gg[:,:,0],gg[:,:,1])
        req(np.max(abs(rr-rr[:,:1]))<1e-12 and
            np.max(abs(gg[:,:,0]/rr-xx[None,:]))<1e-12,"BF radial-layer ordering")
        for q in (Q,Q0):
            j=int(np.argmin(abs(rr[:,0]-q)))
            qr=float(rr[j,0])
            c=sq.fit(xx,ww,dd[j],qr,HN)
            result["stored_BF_shell_fit"][str(q)]={"actual_stored_radius_a":qr,
                "wall_Lamb_vs_BF":wall_errors(analytical_wall(c,mu,w),bw,w),
                "coefficients":c.tolist(),"Lamb_Cd":sp.drag(c)}
    # Positive preflight is limited to the wall analytical prediction.
    # Outer-shell fit deterioration is recorded, not concealed.
    old=result["frozen_NekPhysalis"][str(Q0)]["wall_Lamb_vs_BF"]
    new=result["frozen_NekPhysalis"][str(Q)]["wall_Lamb_vs_BF"]
    req(new["pressure_RMS_Pa"]<old["pressure_RMS_Pa"] and
        new["traction_RMS_Pa"]<old["traction_RMS_Pa"],"wall preflight not favorable")
    return result

def prepare(args):
    root=args.out
    req(not root.exists(),"output exists; preserve previous directories")
    src,rows=source_check(args.previous)
    bf=args.bf_npz if args.bf_npz is not None else args.previous/"bf_reference_t0p4.npz"
    req(bf.is_file(),"BF NPZ must be an existing file; check shell variable")
    pf=audit_baseline(src,bf)
    usr=patch_usr((src/"set.usr").read_text())
    # Verify source reference arrays and timestamps before creating output.
    refs=[]
    for k in (20000,40000):
        p=args.previous/"stage9r_analysis"/SOURCE/f"native_t{k:06d}.npz"
        req(p.is_file(),"missing 9R analysis NPZ: "+str(p))
        with np.load(p,allow_pickle=False) as x:
            req(abs(float(x["time"])-k*DT)<1e-8 and
                np.allclose(x["grid"],sp.common_grid(),rtol=1e-10,atol=2e-13) and
                np.isfinite(x["data"]).all() and np.isfinite(x["wall"]).all(),
                "9R reference NPZ invalid")
        refs.append((k,p))
    # All original inputs remain untouched.
    root.mkdir(parents=True)
    d=root/NAME;d.mkdir()
    for _,rel in rows:
        dst=d/rel;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/rel,dst)
    (d/"set.usr").write_text(usr)
    sl=(d/"set.slurm").read_text()
    sl=sp.once(sl,"#SBATCH --job-name=SN9R_COMBINED","#SBATCH --job-name=SN9S_Q112")
    sl=sp.once(sl,'echo "SN9R P8_HARMONIC_HN5_DIV_TARGET cold-start, ranks=32"',
        f'echo "SN9S {NAME} cold-start, ranks=32"')
    (d/"set.slurm").write_text(sl)
    subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
    cfg=json.loads((d/"sf_config.json").read_text())
    cfg.update(stage9s_variant=NAME,source_case="9R HN5+DIV_TARGET",
        extraction_radius_over_a=Q,baseline_extraction_radius_over_a=Q0,
        status="experimental_MPI_unvalidated")
    sp.dump(d/"sf_config.json",cfg)
    (d/"QH_READY").write_text("Stage9S q/a=1.12; immutable 9R source; Original Physalis\n")
    # The earlier target-map preflight stays untouched: target map is unchanged.
    sp.write_manifest(d,[rel for _,rel in rows])
    files=[]
    for k,p in refs:
        dst=root/f"reference_9R_t{k:06d}.npz"
        shutil.copy2(p,dst);files.append(dst)
    dst=root/"bf_reference_t0p4.npz";shutil.copy2(bf,dst);files.append(dst)
    dst=root/"stage9s_preflight.json";sp.dump(dst,pf);files.append(dst)
    (root/"SS_REFERENCE_SHA256.txt").write_text("".join(sp.sha(p)+"  "+p.name+"\n" for p in files))
    sp.dump(root/"QH_PAIR.json",{NAME:cfg})
    (root/"QH_PAIR_READY").write_text(sp.sha(root/"QH_PAIR.json")+"\n")
    check(root)

def check(root):
    req(sp.sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    cfg=json.loads((root/"QH_PAIR.json").read_text())
    req(set(cfg)=={NAME},"case set mismatch")
    c=cfg[NAME]
    req(c["ranks"]==RANKS and c["steps"]==STEPS and c["dt"]==DT and
        c["active_hn"]==HN and c["order"]==8 and c["pressure_order"]==8 and
        c["extraction_radius_over_a"]==Q and not c["ccmt"],"case configuration mismatch")
    for h,p in sp.readmanifest(root/"SS_REFERENCE_SHA256.txt"):
        req(sp.sha(root/p)==h,"reference changed: "+p)
    d=root/NAME
    sp.verify(d)
    usr=(d/"set.usr").read_text()
    req(usr.count("r_sample_over_a = 1.12000000")==2 and
        usr.count("sp_rs=0.005d0*1.12d0")==4 and "abs(qg_q-1.12d0)" in usr,
        "radius patch missing")
    subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
    print(NAME,"CHECKSUM PASS")
    return c

def analyze(args):
    root=args.out;check(root)
    report=root/"stage9s_analysis"
    req(not report.exists(),"analysis output exists; preserve earlier results")
    report.mkdir()
    sp.ACTIVE_HN=HN
    # The archived 9P analyzer hardcodes q=1.14 for extraction replay.
    # Replace only its offline raw-replay helper within this process.
    # This is required for the new radius, not a tolerance bypass.
    orig=sp.raw_from_rule
    sp.raw_from_rule=lambda mu,w,z,r,p:raw_replay(mu,w,z,r,p,Q)
    try:
        r=sp.case_audit(root/NAME,8,DT,STEPS,report/NAME,expected_beta=BETA,ranks=RANKS)
    finally:
        sp.raw_from_rule=orig
    geo=r.get("cage_geometry",{})
    if r.get("completion_marker"):
        req(abs(geo.get("q_over_a",0)-Q)<1e-6 and geo.get("gap_over_a",0)>0,
            "runtime shell/cage separation failed")
        pf=json.loads((root/"stage9s_preflight.json").read_text())
        cage=(root/NAME/"stage37_cage_audit.dat").read_text().splitlines()[-1].split()
        req(len(cage)==14 and abs(float(cage[5])-pf["cage_max_radius_a"])<1e-10 and
            [int(float(cage[2])),int(float(cage[3]))]==pf["source_cage_counts"] and
            np.allclose([float(cage[6]),float(cage[7])],pf["source_pressure_cage_radius_min_max_a"],rtol=0,atol=1e-10)
            and float(cage[8])*sp.A/float(cage[10])>=.15 and cage[-1]=="PASS",
            "runtime cage topology/radius mismatch")
    r["extraction_radius_over_a"]=Q
    for k in (20000,40000):
        p=report/NAME/f"native_t{k:06d}.npz"
        if not p.exists():continue
        with np.load(p,allow_pickle=False) as x,np.load(root/f"reference_9R_t{k:06d}.npz",allow_pickle=False) as y:
            req(np.allclose(x["grid"],y["grid"],rtol=1e-10,atol=2e-13) and abs(float(x["time"])-float(y["time"]))<1e-8,
                "reference coordinate/time mismatch")
            r["checkpoints"][str(k)]["difference_vs_9R"]=sp.region_errors(x["grid"],x["data"],y["data"])
    bf=root/"bf_reference_t0p4.npz"
    r["BF_reference"]=sr.validate_bf(bf)
    p=report/NAME/"native_t020000.npz"
    if p.exists():
        r["BF_comparison"]=sr.compare(p,bf,report,NAME)
    sp.dump(report/"stage9s_audit.json",r)
    print(report/"stage9s_audit.json")

def offline(args):
    src,_=source_check(args.previous)
    bf=args.bf_npz if args.bf_npz is not None else args.previous/"bf_reference_t0p4.npz"
    req(bf.is_file(),"BF NPZ must be an existing file")
    req(not args.out.exists(),"audit output exists")
    result=audit_baseline(src,bf)
    args.out.mkdir(parents=True)
    sp.dump(args.out/"stage9s_preflight.json",result)
    print(args.out/"stage9s_preflight.json")

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest="mode",required=True)
    for mode in ("prepare","audit"):
        a=sub.add_parser(mode)
        a.add_argument("--previous",type=Path,required=True)
        a.add_argument("--out",type=Path,required=True)
        a.add_argument("--bf-npz",type=Path)
    for mode in ("check","analyze","collect"):
        a=sub.add_parser(mode)
        a.add_argument("--out",type=Path,required=True)
        if mode=="collect":a.add_argument("--archive",type=Path,required=True)
    args=p.parse_args()
    if args.mode=="prepare":prepare(args)
    elif args.mode=="audit":offline(args)
    elif args.mode=="check":check(args.out)
    elif args.mode=="analyze":analyze(args)
    else:
        args.extra_scripts=[Path(__file__).resolve(),Path(sq.__file__).resolve(),Path(sr.__file__).resolve()]
        sp.collect(args)

if __name__=="__main__":main()
