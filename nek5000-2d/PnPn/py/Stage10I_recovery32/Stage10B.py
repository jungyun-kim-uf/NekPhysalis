#!/usr/bin/env python3
'''Stage10B: actual signed PLAN4 RHS capture and local inverse response.
Original 9R trajectory, no production equation/field/mask changes.
40000-step default 32 ranks; optional 10-step ccmt 8-rank smoke.
'''
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import argparse,json,shutil,subprocess,tarfile
from pathlib import Path
import numpy as np
from scipy.linalg import cho_factor,cho_solve
import Stage10A as ta
import Stage9Z as sz
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9V_verify_32 as v
HERE=Path(__file__).resolve().parent
NAME='P8_B_RHS_AUDIT'
SAMPLES=(1,2,3,10,100,1000,2500,5000,10000,20000,30000,40000)
EIDS=(71,72,73,74,231,232,233,234)
COLS=('minus_L_lift','user_current','preconv_other','convection_current',
      'postconv_other','AB_history','BDF_history','post_BDF',
      'negative_visc_curlcurl','visc_remainder','actual_volume',
      'QTL_mass','external_face','ORTHO','actual_increment_rhs')
HIST_COLS=('step','time','BD1','AB1','AB2','AB3','volume_closure_max','volume_scale',
           'RHS_closure_max','RHS_scale','QTL_max','density_error','viscosity_error',
           *('global_free_mass_dual_norm_'+x for x in COLS),'live_array_guard')
A=ta.A
req=ta.req
once=sz.once

def patch_navier(text):
    lo=text.index('      subroutine makef\n')
    hi=text.index('      subroutine makeuf\n',lo)
    a=text[lo:hi]
    a=once(a,'                                                call makeuf',
           '                                                call makeuf\n      call tb_fstage(1)')
    a=once(a,'      if (ifnav .and..not.ifchar)               call advab',
           '      call tb_fstage(2)\n      if (ifnav .and..not.ifchar)               call advab\n      call tb_fstage(3)')
    a=once(a,'      if (iftran)                               call makeabf',
           '      call tb_fstage(4)\n      if (iftran)                               call makeabf\n      call tb_fstage(5)')
    a=once(a,'     $    (iftran.and..not.ifnav.and.ifchar))   call makebdf',
           '     $    (iftran.and..not.ifnav.and.ifchar))   call makebdf\n      call tb_fstage(6)')
    return text[:lo]+a+text[hi:]

def patch_plan4(text):
    lo=text.index('      subroutine crespsp (respr)')
    hi=text.index('      subroutine cresvsp (',lo)
    a=text[lo:hi]
    a=once(a,'      call opcolv   (wa1,wa2,wa3,bm1)',
           '      call opcolv   (wa1,wa2,wa3,bm1)\n      call tb_vstage(1,wa1,wa2)')
    a=once(a,'      call opcolv   (wa1,wa2,wa3,w1)',
           '      call opcolv   (wa1,wa2,wa3,w1)\n      call tb_vstage(2,wa1,wa2)')
    a=once(a,'      call chsign  (respr,ntot1)',
           '      call chsign  (respr,ntot1)\n      call tb_pstage(1,respr)')
    a=once(a,'C     add thermal divergence',
           '      call tb_pstage(2,respr)\nC     add thermal divergence')
    a=once(a,'      call admcol3(respr,QTL,bm1,dtbd,ntot1)',
           '      call admcol3(respr,QTL,bm1,dtbd,ntot1)\n      call tb_pstage(3,respr)')
    a=once(a,'      CALL ORTHO (RESPR)',
           '      call tb_pstage(4,respr)\n      CALL ORTHO (RESPR)\n      call tb_pstage(5,respr)\n      call tb_split(respr)')
    text=text[:lo]+a+text[hi:]
    return once(text,'         call opadd2       (vx,vy,vz,dv1,dv2,dv3)',
                '         call opadd2       (vx,vy,vz,dv1,dv2,dv3)\n         call tb_emit')

def prepare(args):
    src,manifest,bf,com=v.verify_base(args.previous)
    out=args.out
    req(not out.exists(),'output exists; choose a fresh directory')
    steps=10 if args.smoke else 40000
    ranks=8 if args.smoke else 32
    req(ta.sha(src/'ACTIVE_CORE_BK/core/plan4.f')==
        '49e3ac0f115571f95c3ba9fcb3eb2fcf2924747ce28ddf5c672d96e56918efd6','9R PLAN4 hash')
    out.mkdir(parents=True)
    d=out/NAME;d.mkdir()
    paths=[rel for _,rel in manifest]
    for rel in paths:
        f=d/rel;f.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/rel,f)
    f=d/'set.usr';f.write_text(f.read_text()+'\n'+(HERE/'tb_rhs.f').read_text())
    core=d/'ACTIVE_CORE_BK/core'
    f=core/'plan4.f';f.write_text(patch_plan4(f.read_text()))
    f=core/'navier1.f';f.write_text(patch_navier(f.read_text()))
    if args.smoke:
        f=d/'SIZE';f.write_text(once(f.read_text(),'lpmin=32','lpmin=8'))
        f=d/'set.par';a=once(f.read_text(),'numSteps = 40000','numSteps = 10')
        f.write_text(once(a,'writeInterval = 10000','writeInterval = 10'))
    f=d/'set.slurm';a=sz.patch_slurm(f.read_text(),NAME,steps,ranks)
    a+=f'''
test -s tb_rhs_history.dat || fail "missing TB RHS history"
test "$(find . -maxdepth 1 -name 'tb_rows_rank*.dat' | wc -l)" = {ranks} || fail "missing TB rank files"
test "$(wc -l < tb_rhs_history.dat)" = {sum(k<=steps for k in SAMPLES)} || fail "incomplete TB sample coverage"
printf '%s\\n' 'Stage10B diagnostics complete' > TB_COMPLETE
'''
    f.write_text(a)
    conf=json.loads((d/'sf_config.json').read_text())
    conf.update(steps=steps,ranks=ranks,ccmt=args.smoke,
                write_interval=10 if args.smoke else 10000,final_time=steps*2e-5,
                walltime='01:00:00' if args.smoke else '1-12:00:00',
                stage10b='read-only actual signed RHS audit')
    if args.smoke:conf['milestones']=[1,2,3,10]
    ta.dump(d/'sf_config.json',conf)
    (d/'QH_READY').write_text('Stage10B read-only instrumentation of immutable 9R\n')
    sp.write_manifest(d,paths)
    modified=[rel for old,rel in manifest if ta.sha(d/rel)!=old]
    allowed={'set.usr','ACTIVE_CORE_BK/core/plan4.f','ACTIVE_CORE_BK/core/navier1.f',
             'set.slurm','sf_config.json','QH_READY'}
    if args.smoke:allowed|={'SIZE','set.par'}
    req(set(modified)==allowed,'unexpected changed inputs '+str(modified))
    shutil.copy2(bf,out/'bf_reference_t0p4.npz')
    P=ta.Patch()
    refcheck={}
    for k in (20000,40000):
        path=HERE/f'reference_10A_mature_{k}.npz'
        with np.load(path) as f:vals=f['field'];coeff=f['coeff']
        F=sp.Field(src/f'set0.f{k//10000:05d}')
        vv=np.zeros_like(vals);count=np.zeros(P.n)
        for e in P.els:
            mid=np.array([(e['x'][0]+e['x'][-1])/2,(e['r'][0]+e['r'][-1])/2])*A
            dist,ix=F.tree.query(mid);req(dist<1e-10,'patch mesh')
            xy=P.xy[e['ids']]*A
            vv[e['ids']]+=F._affine_eval(np.full(81,ix),xy[:,0],xy[:,1])[:,:3]
            count[e['ids']]+=1
        vv/=count[:,None]
        error=float(np.max(abs(vv-vals)))
        req(error<1e-8 and np.max(abs(coeff-com[k-1]))<1e-9,'10A local reference mismatch')
        refcheck[str(k)]=error
        shutil.copy2(path,out/path.name)
    refs=['bf_reference_t0p4.npz','reference_10A_mature_20000.npz','reference_10A_mature_40000.npz']
    (out/'TB_REFERENCE_SHA256.txt').write_text(''.join(ta.sha(out/n)+'  '+n+'\n' for n in refs))
    meta={NAME:{'steps':steps,'ranks':ranks,'samples':[k for k in SAMPLES if k<=steps],
                'modified_inputs':modified,'source_manifest':ta.sha(src/'QH_INPUT_SHA256.txt'),
                'reference_patch_max_error':refcheck,'diagnostic_columns':list(COLS)}}
    ta.dump(out/'QH_PAIR.json',meta)
    (out/'QH_PAIR_READY').write_text(ta.sha(out/'QH_PAIR.json')+'\n')
    check(out)

def check(out):
    req(ta.sha(out/'QH_PAIR.json')== (out/'QH_PAIR_READY').read_text().strip(),'pair manifest')
    cfg=json.loads((out/'QH_PAIR.json').read_text())[NAME]
    req((cfg['steps'],cfg['ranks']) in ((10,8),(40000,32)),'resource policy')
    d=out/NAME
    req(len(sp.verify(d))==166,'input manifest count')
    for h,f in sp.readmanifest(out/'TB_REFERENCE_SHA256.txt'):
        req(ta.sha(out/f)==h,'reference changed')
    sl=(d/'set.slurm').read_text();rank=cfg['ranks']
    req(f'#SBATCH --ntasks={rank}\n' in sl and f'#SBATCH --ntasks-per-node={rank}\n' in sl,'ranks')
    req('#SBATCH --partition' not in sl,'partition forbidden')
    if rank==8:
        req('#SBATCH --account=ccmt\n' in sl and '#SBATCH --qos=ccmt\n' in sl,'ccmt policy')
    else:
        req('#SBATCH --account' not in sl and '#SBATCH --qos' not in sl,'default policy')
    subprocess.run(['bash','-n',str(d/'set.slurm')],check=True)
    print(NAME,'CHECKSUM PASS',cfg['steps'],rank)
    return cfg

def maxabs(x):return float(np.max(abs(x)))
def rel(x,y):return float(np.linalg.norm(x-y)/max(np.linalg.norm(y),1e-30))
def local_rows(P,a):
    req(a.shape==(648,52) and np.isfinite(a).all(),'expected 648 x 52 rows')
    req(set(a[:,1].astype(int))==set(EIDS),'patch element ids')
    req(len(np.unique(a[:,1:4],axis=0))==648,'duplicate local rows')
    for eid in EIDS:
        ee=a[a[:,1]==eid]
        req(set(map(tuple,ee[:,2:4].astype(int)))=={(i,j) for i in range(1,10) for j in range(1,10)},'element node IDs')
    dist,ix=P.tree.query(a[:,5:7]/A)
    req(maxabs(dist)<1e-9,'patch coordinates')
    c=np.zeros(P.n);np.add.at(c,ix,1);req(np.all(c>0),'patch coverage')
    u=np.zeros((P.n,29))
    values=np.c_[a[:,8:22],a[:,37:52]]
    np.add.at(u,ix,values);u/=c[:,None]
    err=maxabs(values-u[ix])
    colerr=np.max(abs(values-u[ix]),axis=0)
    colscale=np.max(abs(values),axis=0)
    req(np.all(colerr<=np.maximum(1e-12,2e-9*colscale)),
        'shared nodal values inconsistent '+str(colerr.tolist()))
    return u,err

def continuum_source(P,vals,kind,n=64):
    # Dimensionless coordinates, physical pressure units. Native weak source
    # is A times this vector. Native radial-axis limit is handled by Patch.parts.
    b=np.zeros(P.n);div2=0.;volume=0.
    for e,z,r,w,B,DZ,DR,rat in P.parts(kind,n):
        v=vals[e["ids"]]
        dz=DZ@v;dr=DR@v;ur_r=rat@v[:,1]
        s=dz[:,0]**2+dr[:,1]**2+2*dz[:,1]*dr[:,0]+ur_r**2
        b[e["ids"]]+=B.T@(w*s)
        div2+=np.sum(w*(dz[:,0]+dr[:,1]+ur_r)**2)/A**2
        volume+=w.sum()
    return b,float(np.sqrt(div2/max(volume,1e-30)))

def sample_analysis(P,N,a,hist,c,q,w,bf=None,reference=None,do_inverse=False):
    u,shared=local_rows(P,a)
    inv=u[:,0];mask=u[:,2]>.5
    req(np.all(inv>0),'inverse mass')
    req(np.max(abs(u[:,2]-np.round(u[:,2])))<1e-8,'pressure mask')
    p0=u[:,5];pred=np.c_[u[:,6:8],p0]
    final=np.c_[u[:,12:14],u[:,11]]
    Z=u[:,14:29]
    free=mask & ~P.outer
    req(free.any(),'no local pressure-free rows')
    mass=1/inv
    rms=lambda x,m:float(np.sqrt(np.sum(x[m]**2/mass[m])/np.sum(mass[m]))) if m.any() else None
    groups={'patch_free':free,'strict_exterior_cut_free':free & ~P.inside & np.isin(np.arange(P.n),P.cutids)}
    rr={'time':float(a[0,4]),'shared_max_error':shared,'regions':{},
        'local_volume_closure_max':maxabs(a[:,23:32].sum(1)-a[:,32]),
        'assembled_volume_closure_max':maxabs(Z[:,1:10].sum(1)-Z[:,10]),
        'assembled_rhs_closure_max':maxabs(Z[:,0]+Z[:,10:14].sum(1)-Z[:,14]),
        'global_history':dict(zip(HIST_COLS,hist.tolist()))}
    for label,m in groups.items():
        rr['regions'][label]={'free_count':int(m.sum()),'RMS_mass_normalized':{k:rms(Z[:,j],m) for j,k in enumerate(COLS)}}
    local_scale=max(1e-30,maxabs(a[:,23:33]))
    req(rr['local_volume_closure_max']<=max(1e-13,5e-11*local_scale),
        'local volume split closure')
    K=N['K']
    rr['native_lift_matrix_replay_relative']=rel((-A*K@p0)[free],Z[free,0])
    # Independent transpose of native gradient: C^T u = integral grad(q).u.
    # On interior patch rows there is no artificial outer-face contribution.
    # This is a diagnostic, NOT a term to remove from production pressure RHS.
    current=(hist[2]/2e-5)*A**2*(N["Gz"].T@final[:,0]+N["Gr"].T@final[:,1])
    bdf_net=Z[:,6]-current
    rr['BDF_history_vs_implicit_current']={}
    for name,m in groups.items():
        rr['BDF_history_vs_implicit_current'][name]={
            'history_RMS':rms(Z[:,6],m),'implicit_current_RMS':rms(current,m),
            'history_minus_current_RMS':rms(bdf_net,m),
            'history_minus_current_relative_to_history':float(np.linalg.norm(bdf_net[m])/max(np.linalg.norm(Z[m,6]),1e-30))}

    actual_source=(Z[:,14]-Z[:,0])/A
    rr['native_final_equation_relative']=rel((K@final[:,2])[free],actual_source[free])
    rr['native_increment_equation_relative']=rel((A*K@(final[:,2]-p0))[free],Z[free,14])
    rr['native_final_equation_max_weak']=maxabs((A*(K@final[:,2]-actual_source))[free])
    req(rr['native_lift_matrix_replay_relative']<2e-7 or maxabs((-A*K@p0-Z[:,0])[free])<1e-12,
        'native lift matrix replay failed')
    if reference is not None:
        rr['baseline_patch_replay']={'velocity_max':maxabs(final[:,:2]-reference[:,:2]),
             'pressure_gauge_free_max':maxabs((final[:,2]-reference[:,2])-np.mean(final[:,2]-reference[:,2]))}
    if not do_inverse:return rr
    fixed=~free
    factor=cho_factor(K[np.ix_(free,free)])
    def response(b,bc):
        x=np.zeros(P.n);x[fixed]=bc[fixed]
        x[free]=cho_solve(factor,b[free]-K[free]@x)
        return x
    zero=np.zeros(P.n)
    pbc=response(zero,final[:,2])
    psolve=response(actual_source,final[:,2])
    rr['actual_pressure_reconstruction']={'relative_free_residual':rel((K@psolve)[free],actual_source[free]),
        'max_difference_from_actual_Pa':maxabs(psolve-final[:,2])}
    # A numerical acceptance gate proposed for this diagnostic, not a Nek tolerance.
    rr["source_attribution_replay_gate"]={
        "threshold_Pa":1e-4,
        "passed":rr["actual_pressure_reconstruction"]["max_difference_from_actual_Pa"]<=1e-4}
    rr['actual_wall']=ta.wall_metrics(P,final,c,q,w,bf)
    rr['reconstructed_wall']=ta.wall_metrics(P,np.c_[final[:,:2],psolve],c,q,w,bf)
    source_groups={'user_current':Z[:,1]/A,
                   'other_current':(Z[:,2]+Z[:,4])/A,
                   'convection_current':Z[:,3]/A,
                   'AB_history':Z[:,5]/A,
                   'BDF_history':Z[:,6]/A,
                   'post_BDF':Z[:,7]/A,
                   'viscous':Z[:,8:10].sum(1)/A,
                   'QTL_mass':Z[:,11]/A,
                   'external_face':Z[:,12]/A,
                   'ORTHO':Z[:,13]/A}
    parts={name:response(b,zero) for name,b in source_groups.items()}
    rr['signed_pressure_superposition_max_Pa']=maxabs(pbc+sum(parts.values())-psolve)
    mu,r,wq=P.wall(160)
    def pressure_modes(p):
        val,dz,dr=P.sample(p,mu,r)
        return {'p_modes_Pa':ta.modes(val,mu,wq).tolist(),
                'normal_gradient_modes_Pa_m':ta.modes((mu*dz+r*dr)/A,mu,wq).tolist()}
    rr['signed_pressure_modes']={'fixed_boundary':pressure_modes(pbc),
                                **{k:pressure_modes(p) for k,p in parts.items()},
                                'reconstructed':pressure_modes(psolve)}
    rr['signed_BDF_current_response_modes']=pressure_modes(response(current/A,zero))
    rr['signed_BDF_net_response_modes']=pressure_modes(response(bdf_net/A,zero))
    rr['continuum_PPE_comparisons']={}
    for name,vals in (('EXTRAPOLATED',pred),('FINAL',final)):
        b,div=continuum_source(P,vals,"fluid")
        pp=response(b,final[:,2])
        diff=b-actual_source
        r0={'scope':'physical fluid-volume tr(grad u)^2; no explicit particle flux, same fixed rows, not transient PLAN4 replacement',
              'exterior_patch_divergence_RMS':div,
              'source_relative_difference':rel(b[free],actual_source[free]),
              'source_difference_mass_normalized_RMS':rms(A*diff,free),
              'max_pressure_difference_Pa':maxabs(pp-psolve),
              'pressure_only_wall':ta.wall_metrics(P,np.c_[final[:,:2],pp],c,q,w,bf)}
        # Hold the operator/Dirichlet values fixed. This distinguishes
        # full-domain source from physical-fluid restriction and quadrature.
        bfull,_=continuum_source(P,vals,"full")
        bsolid,_=continuum_source(P,vals,"solid")
        bn,_=continuum_source(P,vals,"native",9)
        r0["continuum_source_partition_relative"]=rel(b+bsolid,bfull)
        r0["source_variants"]={}
        for key,bb in (("FULL_EXACT",bfull),("FULL_NATIVE_QUADRATURE",bn)):
            pp0=response(bb,final[:,2])
            r0["source_variants"][key]={
              "source_difference_mass_normalized_RMS":rms(A*(bb-actual_source),free),
              "pressure_only_wall":ta.wall_metrics(P,np.c_[final[:,:2],pp0],c,q,w,bf)}
        rr['continuum_PPE_comparisons'][name]=r0
    return rr

def analyze(args):
    out=args.out;cfg=check(out);d=out/NAME
    req((d/'QH_COMPLETE').read_text().strip()==f'{cfg["steps"]} {cfg["ranks"]}','incomplete CFD')
    req((d/'TB_COMPLETE').read_text().strip()=='Stage10B diagnostics complete','incomplete diagnostics')
    files=sorted(d.glob('tb_rows_rank*.dat'));req(len(files)==cfg['ranks'],'rank files')
    rows=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size])
    hist=np.loadtxt(d/'tb_rhs_history.dat',ndmin=2)
    req(hist.shape==(len(cfg['samples']),29) and np.isfinite(hist).all(),'history schema')
    req(np.array_equal(hist[:,0],cfg['samples']),'history coverage')
    req(np.max(abs(hist[:,-1]))==0,'live array mutation')
    req(rows.shape==(len(cfg['samples'])*648,52) and np.isfinite(rows).all(),'row schema')
    req(np.all(hist[:,6]<=np.maximum(1e-13,5e-11*hist[:,7])) and
        np.all(hist[:,8]<=np.maximum(1e-13,5e-11*hist[:,9])),'global closure failure')
    sp.ACTIVE_HN=5
    _,_,com,last,rec=sp.coefficient_history(d)
    req(last==cfg['steps'] and rec<1e-10,'coefficient history')
    q,w=np.loadtxt(d/'QH_RULE.dat').T
    P=ta.Patch();N=P.assemble('native',9)
    with np.load(out/'bf_reference_t0p4.npz') as f:bf=tuple(f[k] for k in ('mu','w','wall'))
    result={'scope':__doc__,'configuration':cfg,'coefficient_recurrence':rec,
            'actual_rows':len(rows),'columns':list(COLS),'samples':{}}
    for j,k in enumerate(cfg['samples']):
        a=rows[rows[:,0]==k]
        req(maxabs(a[:,4]-2e-5*k)<1e-9,'physical time mismatch')
        reference=None
        if k in (20000,40000):
            with np.load(out/f'reference_10A_mature_{k}.npz') as f:reference=f['field']
        result['samples'][str(k)]=sample_analysis(P,N,a,hist[j],com[k-1],q,w,
                      bf if k==20000 else None,reference,k in (10,1000,10000,20000,40000))
        print('Step',k,'audit complete',flush=True)
    ta.dump(out/'Stage10B_audit.json',result)
    print(out/'Stage10B_audit.json')

def collect(args):
    root=args.out.resolve();req(root.is_dir() and not args.archive.exists(),'missing root or archive exists')
    with tarfile.open(args.archive,'w:gz',compresslevel=4) as t:
        for p in sorted(root.rglob('*')):
            rel=p.relative_to(root)
            if any(x in ('.nek_qh','obj','__pycache__') for x in rel.parts):continue
            if not p.is_file() or p.is_symlink() or p.name=='nek5000':continue
            if not args.with_fields and p.name.startswith('set0.f'):continue
            t.add(p,arcname=str(Path(root.name)/rel),recursive=False)
        for p in HERE.iterdir():
            if p.is_file():t.add(p,arcname='Stage10B/'+p.name,recursive=False)
    print(args.archive,args.archive.stat().st_size)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='cmd',required=True)
    a=sub.add_parser('prepare');a.add_argument('--previous',type=Path,required=True);a.add_argument('--out',type=Path,required=True)
    a.add_argument('--smoke',action='store_true');a.set_defaults(fn=prepare)
    a=sub.add_parser('check');a.add_argument('--out',type=Path,required=True);a.set_defaults(fn=lambda x:check(x.out))
    a=sub.add_parser('analyze');a.add_argument('--out',type=Path,required=True);a.set_defaults(fn=analyze)
    a=sub.add_parser('collect');a.add_argument('--out',type=Path,required=True);a.add_argument('--archive',type=Path,required=True)
    a.add_argument('--with-fields',action='store_true');a.set_defaults(fn=collect)
    args=p.parse_args();args.fn(args)
if __name__=='__main__':main()
