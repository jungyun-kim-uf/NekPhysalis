#!/usr/bin/env python3
"""Joint approximation-order/matching-window experiment, from immutable verified 9R.
No changes to private core, independent wall constraints, body forcing or BF fitting.
"""
import argparse,json,re,shutil,subprocess
from pathlib import Path
import numpy as np
from scipy.special import roots_jacobi
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
import NekPhysalis_stage9Q_parallel_improvements as sq
from model_O import rule,extract
sp.ACTIVE_HN=5
CASES={"P10_NEAR":(10,1.06), "P16_NEAR":(16,1.06),
       "P20_NEAR":(20,1.05), "P20_FAR_CONTROL":(20,1.14)}
DT=5.e-6
QE=32
MIN_GAP=.15
def local_hmean(p):
    # Exact replica of the *geometric* midpoint selection for the verified
    # 6400-element uniform square mesh, in radius units. Runtime authoritative.
    a=np.r_[0.,(roots_jacobi(p-1,1,1)[0]+1)/2,1.]
    _,b=sp.nodes(p)
    vals=[]
    for j in range(3):
        for i in range(-3,3):
            Z,R=np.meshgrid(i+a,j+(b if j==0 else a),indexing="ij")
            mask=np.hypot((Z[1:]+Z[:-1])/2,R[:-1])<=2
            vals.extend(np.diff(Z,axis=0)[mask])
            mask=np.hypot(Z[:,:-1],(R[:,1:]+R[:,:-1])/2)<=2
            vals.extend(np.diff(R,axis=1)[mask])
    return float(np.mean(vals))

def geom(p,q):
    z,r=sp.nodes(p);g=sp.cage_geometry(z,r)
    h=local_hmean(p)
    gap=q-g["velocity_radius_min_max_a"][1]
    return dict(g,order=p,extraction_radius=q,hmean_over_a=h,
                gap_over_a=gap,gap_over_hmean=gap/h,
                extraction_outside_cage=bool(gap>0),
                gap_pass=bool(gap/h>=MIN_GAP))

def replace_sub(s,name,fn):
    a,b,g=sp.get_sub(s,name)
    return s[:a]+fn(g)+s[b:]

def fdouble(q):return f"{q:.8f}d0"

def patch_radius(usr,q):
    # All active harmonic extraction and quadrature checks use the same q.
    # Fixed physical evaluation rings remain unchanged.
    usr=replace_sub(usr,"physalis_init",lambda g:sp.once(g,
           "      r_sample_over_a = 1.14000000",
           "      r_sample_over_a = "+fdouble(q)))
    def patch_qg(g):
        g=sp.once(g,"      real qg_g(96),qg_w(96),qg_a,qg_q,qg_zp",
                    "      real qg_g(192),qg_w(192),qg_a,qg_q,qg_zp")
        g=sp.once(g,"     $ abs(qg_q-1.14d0).gt.1.d-12.or.abs(qg_zp).gt.1.d-13)",
                    "     $ abs(qg_q-"+fdouble(q)+").gt.1.d-12.or.\n"
                    "     $ abs(qg_zp).gt.1.d-13)")
        g=sp.once(g,"'QG RULE QE16',96","'QG RULE QE32',192")
        i=g.index("      qg_g(1)="); j=g.index("      return",i)
        x,w=rule(q,QE);sp.req(len(x)==192,"angular panel count")
        block="".join(f"      qg_g({k})={sp.fnum(a)}\n"
                      f"      qg_w({k})={sp.fnum(b)}\n"
                      for k,(a,b) in enumerate(zip(x,w),1))
        return g[:i]+block+g[j:]
    usr=replace_sub(usr,"qg_rule8",patch_qg)
    def patch_native(g):
        sp.req(len(re.findall(r"\b96\b",g))==7,"native extraction array anchors")
        return re.sub(r"\b96\b","192",g)
    usr=replace_sub(usr,"es_native_extract",patch_native)
    def patch_update(g):
        g=sp.once(g,"parameter(s35ng=96)","parameter(s35ng=192)")
        g=sp.once(g,"'ne_samples_qe16.dat'","'ne_samples_qe32.dat'")
        g=sp.once(g,"c     Harmonic and CV radii both use q/a=1.140.",
                    "c     Active harmonic radius from P matching-window policy.")
        return g
    usr=replace_sub(usr,"s35ad_axisym8_update",patch_update)
    for order in (8,16,32,64):
        def patch_check(g,order=order):
            x,w=rule(q,order)
            n=6*order;sp.req(len(x)==n,"quadrature panel count")
            i=g.index("      data (sp_mu(i),");j=g.index("      sp_rs=",i)
            block=""
            for name,val in (("sp_mu",x),("sp_w",w)):
                for k in range(0,n,64):
                    end=min(k+64,n)
                    block+=sp.fdata(f"({name}(i),i={k+1},{end})",val[k:end])
            g=g[:i]+block+g[j:]
            return sp.once(g,"      sp_rs=0.005d0*1.14d0",
                           "      sp_rs=0.005d0*"+fdouble(q))
        usr=replace_sub(usr,f"sp_qcheck{order}",patch_check)
    # Preserve the control-volume diagnostic at the 9R reference radius.
    # The Original Lamb force expression and all force coefficients are unchanged.
    for name in ("s35ad_write_cv_force","s35al_write_cv_force_ref128"):
        def fixed_cv(g):
            g=sp.once(g,"c     CV radius follows the harmonic sampling radius q/a.",
                        "c     P: fixed CV comparison radius, independent of q.")
            return sp.once(g,"      s35q=r_sample_over_a","      s35q=1.14d0")
        usr=replace_sub(usr,name,fixed_cv)
    # Actual native geometry must clear the existing >=0.15 hmean gap.
    def gate(g):
        anchor="     $ max(h_gll_mean,1.0e-30)\n"
        return sp.once(g,anchor,anchor+
            "      if (ugap.lt.0.15d0.or.\n"
            "     $    max_ru_over_a.ge.r_sample_over_a) then\n"
            "         if (nid.eq.0) write(6,*) 'P FATAL cage gap',ugap\n"
            "         call exitt\n"
            "      endif\n")
    usr=replace_sub(usr,"stage23_mapping_audit",gate)
    return usr

def config(name,steps):
    p,q=CASES[name];beta=float(-np.expm1(DT/v.DT0*np.log1p(-v.BETA0)))
    ms=sorted(set([k for k in (1,2,3,10,25,100) if k<=steps]+
                  [k for k in (2000,4000,10000,20000,40000,80000,120000,160000) if k<=steps]+
                  [steps*j//4 for j in (1,2,3,4)]))
    return dict(order=p,pressure_order=p,dt=DT,steps=steps,active_hn=5,
                ranks=32,ccmt=False,beta=beta,write_interval=steps//4,
                milestones=ms,extraction_radius=q,quadrature=QE,
                stage9v_variant=name,stage10p_variant=name,final_time=DT*steps,
                source_case="verified 9R; 9V same DIV_TARGET map objective",
                pressure_rhs="unchanged private 9R PLAN4",
                corrector="none",CV_radius=1.14,
                relaxation_time_s=float(-DT/np.log1p(-beta)),
                status="experimental_MPI_unvalidated")

def test_rule(q):
    # Original scalar-product formula; gauge shift independent check.
    c=np.array([-290.,510.,530.,-139.,-230.,25.,9.,-.1,16.5,-1.])
    x,w=rule(q,QE)
    d=sp.lamb(q*x,q*np.sqrt(1-x*x),c,True);d[:,2]+=11.0
    rel=float(np.linalg.norm(extract(q,x,w,d)-c)/np.linalg.norm(c))
    sp.req(rel<1e-10 and abs(sum(w)-2)<1e-12 and len(x)==192,
           "quadrature/analytical recovery test")
    return rel

def prepare(base,out,steps,cases):
    sp.req(steps>=100 and steps%4==0,"steps >=100, divisible by 4")
    sp.req(not out.exists(),"new root required; no overwrite")
    sp.req(bool(cases) and len(cases)==len(set(cases)) and
           set(cases)<=set(CASES),"invalid/duplicate case list")
    src,manifest,bf,com=v.verify_base(base)
    sp.req(abs(local_hmean(8)-.127677823954834)<1e-10,"9R geometry regression")
    configs={n:config(n,steps) for n in cases}
    models={p:v.target_map(p) for p in {c["order"] for c in configs.values()}}
    patches={};pf={}
    for name,c in configs.items():
        p,q=c["order"],c["extraction_radius"]
        geometry=geom(p,q)
        sp.req(geometry["gap_pass"],name+" fails matching window")
        model=models[p]
        pf[name]={"geometry":geometry,"quadrature_recovery":test_rule(q),
                  "fixed_coefficient_target":sq.model_metrics(model,com[-1]),
                  "scope":"geometry plus frozen analytical map; no CFD prediction"}
        c["geometry_preflight"]=geometry
        d=v.patch_inputs(src,c,model)
        d["set.usr"]=patch_radius(d["set.usr"],q)
        d["set.slurm"]=sp.once(d["set.slurm"],'cd "${SLURM_SUBMIT_DIR:?}"\n','')
        marker='fail() { echo "FATAL QH: $*" >&2; exit 2; }'
        d["set.slurm"]=sp.once(d["set.slurm"],marker,marker+
            f'\n[[ "$(basename "$(pwd -P)")" == "{name}" ]] || fail "wrong case directory"')
        d["set.slurm"]=sp.once(d["set.slurm"],f"#SBATCH --job-name=SN9V_{name}",
                                      f"#SBATCH --job-name={name}")
        mark=f"printf '%s\\n' '{steps} 32' > QH_COMPLETE"
        d["set.slurm"]=sp.once(d["set.slurm"],mark,
            "grep -q 'QG RULE QE32' qh_runtime.log || fail 'wrong active quadrature'\n"+
            "test -s ne_samples_qe32.dat || fail 'missing extraction samples'\n"+mark)
        patches[name]=d
    # Nothing written until all selected candidates pass their local gates.
    out.mkdir(parents=True)
    for name,c in configs.items():
        d=out/name;d.mkdir()
        paths=[rel for _,rel in manifest]
        for rel in paths:
            dest=d/rel;dest.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/rel,dest)
        for rel,txt in patches[name].items():(d/rel).write_text(txt)
        p=c["order"];q=c["extraction_radius"]
        z,r,E,G=models[p]
        np.savez(d/"sp_ghost_map.npz",z=z,r=r,E=E,G=G,
                 sn_map=G.reshape(2*p+1,p+1,2,10),order=p,active_hn=5,
                 regularization=np.array(sp.LAM),exterior_divergence_weight=sp.LAM[1])
        x,w=rule(q,QE);np.savetxt(d/"QH_RULE.dat",np.c_[x,w],fmt="%.17e")
        (d/"sq_target_preflight.json").write_text(json.dumps(pf[name],indent=2,allow_nan=False))
        conf=json.loads((d/"sf_config.json").read_text());conf.update(c)
        (d/"sf_config.json").write_text(json.dumps(conf,indent=2,allow_nan=False))
        (d/"QH_READY").write_text("Stage10P: geometry-gated Original Physalis; 32 ranks\n")
        sp.write_manifest(d,paths);sp.verify(d)
        changed={rel for sha,rel in manifest if sp.sha(d/rel)!=sha}
        sp.req(changed<={"set.usr","SIZE","set.par","set.slurm","sp_ghost_map.npz",
                        "QH_RULE.dat","sq_target_preflight.json","sf_config.json","QH_READY"},
               "unexpected baseline change")
        sp.req(sp.sha(d/"ACTIVE_CORE_BK/core/plan4.f")==
               sp.sha(src/"ACTIVE_CORE_BK/core/plan4.f"),"private PLAN4 changed")
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        print(name,"PREP PASS",len(paths),"gap/hmean",pf[name]["geometry"]["gap_over_hmean"],flush=True)
    shutil.copy2(bf,out/"bf_reference_t0p4.npz")
    (out/"QH_PAIR.json").write_text(json.dumps(configs,indent=2,allow_nan=False))
    (out/"QH_PAIR_READY").write_text(sp.sha(out/"QH_PAIR.json")+"\n")
    (out/"P_PREFLIGHT.json").write_text(json.dumps(pf,indent=2,allow_nan=False))
if __name__=="__main__":
    a=argparse.ArgumentParser()
    a.add_argument("--baseline",type=Path,required=True)
    a.add_argument("--out",type=Path,required=True)
    a.add_argument("--steps",type=int,default=80000)
    a.add_argument("--cases",nargs="+",choices=list(CASES),default=list(CASES))
    x=a.parse_args()
    with threadpool_limits(limits=1):
        prepare(x.baseline.resolve(),x.out.resolve(),x.steps,x.cases)
