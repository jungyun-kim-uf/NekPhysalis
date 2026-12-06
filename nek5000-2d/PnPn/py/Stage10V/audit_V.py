#!/usr/bin/env python3
"""Read-only physical audit and replay of the actual paired particular feedback."""
import argparse,json,traceback,re
from pathlib import Path
import numpy as np
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
from audit_Q import cage,field_data,native_common,dump
from model_O import rule,extract
from transport_U import particular
sp.ACTIVE_HN=5

def rel(a,b):
    return float(np.linalg.norm(a-b)/max(1.,np.linalg.norm(b)))

def feedback(d,cfg,base,table):
    start,end,mode=cfg['activation_step'],cfg['steps'],cfg['mode']
    h,raw,com,last,rec=sp.coefficient_history(d)
    sp.req(last==end and rec<1e-9 and np.max(abs(h[:,3]-.01))<1e-12,'coefficient recurrence')
    pre=max(rel(raw[k],base['raw'][k]) for k in range(start))
    prec=max(rel(com[k],base['committed'][k]) for k in range(start))
    sp.req(max(pre,prec)<1e-8,'preactivation trajectory mismatch')
    vv=np.loadtxt(d/'vv_history.dat',ndmin=2)
    no,nf=table['mapping'].shape
    sp.req(vv.shape==(end-start+1,4+2*no) and np.isfinite(vv).all() and
        np.array_equal(vv[:,0],np.arange(start,end+1)) and
        np.max(abs(vv[:,1]-vv[:,0]*2e-5))<1e-8,'particular history coverage/phase')
    a=vv[:,4:4+no];b=vv[:,4+no:]
    prev=np.vstack([np.zeros((1,no)),b[:-1]])
    err=max(rel(x,y) for x,y in zip(b,.99*prev+.01*a))
    sp.req(err<1e-10,'particular relaxation recurrence')
    # Independent modal force replay at each recorded milestone.
    ff=np.loadtxt(d/'vv_force.dat',ndmin=2);nr=nf//10
    sp.req(ff.shape[1]==22 and len(ff)%nr==0 and np.isfinite(ff).all(),'projected force shape')
    force_error=[];steps=[]
    for block in ff.reshape(-1,nr,22):
        k=int(block[0,0])
        sp.req(start<=k<=end and np.all(block[:,0]==k) and np.array_equal(block[:,1],np.arange(1,nr+1)),'force indices')
        conv=block[:,2:12].ravel();temp=block[:,12:22].ravel()
        force=table['frozen_force'].ravel() if mode==1 else conv if mode==2 else conv+temp
        force_error.append(rel(table['mapping']@force,a[k-start]))
        steps.append(k)
    sp.req(len(set(steps))==len(steps) and start in steps and end in steps and max(force_error)<1e-9,'force map replay')
    if mode==1:
        expected=table['mapping']@table['frozen_force'].ravel()
        sp.req(max(rel(x,expected) for x in a)<1e-10,'frozen source changed')
    # Actual native shell samples are written before subtraction.
    s=np.loadtxt(d/'ne_samples_qe16.dat',ndmin=2)
    sp.req(s.shape[1]==11 and len(s)%96==0 and np.isfinite(s).all(),'original shell samples')
    mu,w=rule(1.14,16);er=[];ids=[]
    for block in s.reshape(-1,96,11):
        k=int(block[0,0])
        sp.req(0<=k<=end and np.all(block[:,0]==k) and
             np.array_equal(block[:,1],np.arange(1,97)) and
             np.max(abs(block[:,3]-mu))<1e-12 and np.max(abs(block[:,4]-w))<1e-12,'native shell metadata')
        dat=block[:,8:11].copy()
        if k>=start:dat-=particular(mu,a[k-start,:20].reshape(5,4))
        er.append(rel(extract(1.14,mu,w,dat),raw[k]));ids.append(k)
    sp.req(len(set(ids))==len(ids) and end in ids and max(er)<1e-8,'corrected coefficient replay')
    return {'preactivation_raw_max_relative':pre,'preactivation_committed_max_relative':prec,
        'coefficient_recurrence_relative':rec,'particular_recurrence_relative':err,
        'force_map_replay_max_relative':max(force_error),'corrected_shell_replay_max_relative':max(er),
        'force_milestones':steps,'shell_sample_blocks':len(ids),
        'max_raw_particular_cage_component_m_s':float(abs(a[:,20:]).max()),
        'max_committed_particular_cage_component_m_s':float(abs(b[:,20:]).max()),
        'max_temporal_over_convective_modal_norm':float(np.max(vv[:,3]/np.maximum(vv[:,2],1e-30))),
        'final_temporal_over_convective_modal_norm':float(vv[-1,3]/max(vv[-1,2],1e-30)),
        'final_raw_committed_coefficient_relative':rel(raw[-1],com[-1]),
        'final_coefficient_vs_9R_relative':rel(com[-1],base['committed'][-1]),
        'final_particular_raw':a[-1].tolist(),'final_particular_committed':b[-1].tolist()},com

def comparisons(r,ref):
    key=('Un_rms','Ut_rms','Un_max_dense','Ut_max_dense','div_rms',
       'physical_near_wall_divergence_RMS_s_inv','physical_exterior_divergence_RMS_s_inv',
       'wall_compatibility_modes_0_12_Pa_m')
    ratio={k:float(r[k]/max(ref[k],1e-30)) for k in key}
    x,y=r['BF_matched_t0p4'],ref['BF_matched_t0p4']
    for k in ('pressure_relative_RMS','traction_vector_relative_RMS','shear_relative_RMS'):
        ratio[k]=float(x[k]/max(y[k],1e-30))
    for k in ('legacy_exterior','near_wall_1p001_1p14'):
        ratio[k]=float(x['volume_velocity'][k]['relative_vector_rms']/max(y['volume_velocity'][k]['relative_vector_rms'],1e-30))
    for k in ('D_all_original_free_RMS_s_inv','G_all_original_free_RMS_s_inv'):
        ratio[k]=float(r['native_patch_common_rows_reconstructed'][k]/max(ref['native_patch_common_rows_reconstructed'][k],1e-30))
    return ratio

def main(root,out):
    sp.req(not out.exists(),'analysis output exists')
    for f,h in [('QH_PAIR.json','QH_PAIR_READY'),('V_BASELINE_COEFF.npz','V_BASELINE_COEFF.sha256'),('vv_tables.npz','vv_tables.sha256')]:
        sp.req(sp.sha(root/f)==(root/h).read_text().strip(),'root provenance: '+f)
    cfg=json.loads((root/'QH_PAIR.json').read_text())
    bf=root/'bf_reference_t0p4.npz'
    sp.req(sp.sha(bf)=='f3933c8b72049911f363d11503294f50b21b5ea7ef419cfc9f1e7be976fd1350','BF reference hash')
    with np.load(bf,allow_pickle=False) as b:mu=b['mu'].copy();w=b['w'].copy();grid=b['grid'].copy()
    ref=json.loads((Path(__file__).resolve().parent/'validation/9R_raw_t0p4.json').read_text())
    out.mkdir(parents=True)
    report={'scope':__doc__,'cases':{},'warning':'No candidate auto-promoted. V1 frozen uses archived 9R source only, not predictive production. V2 convective only, V3 BDF2 sample derivative, not native dealiased AB.'}
    with np.load(root/'V_BASELINE_COEFF.npz',allow_pickle=False) as base,np.load(root/'vv_tables.npz',allow_pickle=False) as table:
        for name,c in cfg.items():
            d=root/name;end=c['steps'];od=out/name;od.mkdir()
            try:
                sp.verify(d)
                sp.req((d/'QH_COMPLETE').read_text().strip()==f'{end} 32','incomplete CFD')
                log=(d/'qh_runtime.log').read_text(errors='replace')
                sp.req(re.search(r'run successful: dying',log,re.I) and re.search(r'Number of MPI ranks\s*:\s*32(?:\s|$)',log) and 'VV verified sample ownership' in log and 'VV preactivation check' in log,'completion/rank/preactivation log')
                row={'valid_completed_run':True,'config':c,'runtime_geometry':cage(d,1.14)}
                row['feedback'],com=feedback(d,c,base,table)
                row['fields']={}
                for fp in sorted(d.glob('set0.f[0-9]*')):
                    f=sp.Field(fp)
                    sp.req(f.affine and f.n==9 and f.word==8 and 0<=f.step<=end and abs(f.time-f.step*2e-5)<1e-8,'field metadata')
                    rr=field_data(f,com[f.step],mu,w,grid,bf,od)
                    rr['native_patch_common_rows_reconstructed']=native_common(f)
                    if abs(f.time-.4)<1e-8:
                        rr['relative_to_archived_9R']=comparisons(rr,ref)
                        # Strict research screen, no tolerance/weight tuning. Both BF
                        # pressure and traction must improve, no other reported
                        # physical metric may worsen for a candidate to advance.
                        rat=rr['relative_to_archived_9R']
                        rr['directional_screen_pass']=bool(rat['pressure_relative_RMS']<1 and rat['traction_vector_relative_RMS']<1 and all(v<=1 for v in rat.values()))
                        rr['all_absolute_targets_pass']=all(rr['target_gates'].values())
                    row['fields'][str(f.step)]=rr
                sp.req(str(end) in row['fields'],'final checkpoint absent')
                row['max_CFL']=float(np.loadtxt(d/'stage37_convergence_history.dat',ndmin=2)[:,10].max())
                final=row['fields'][str(end)]
                row['advance_for_review']=bool(c['mode']!=1 and final.get('directional_screen_pass',False) and row['max_CFL']<=.5)
                row['production_ready']=False
                dump(od/'report.json',row)
            except Exception as e:
                row={'valid_completed_run':False,'case':name,'error':str(e),'traceback':traceback.format_exc()}
                dump(od/'report.json',row);print(row['traceback'],flush=True)
            report['cases'][name]=row;dump(out/'report.json',report)
            print(name,'AUDIT',row['valid_completed_run'],flush=True)
    report['all_completed_and_audited']=all(r['valid_completed_run'] for r in report['cases'].values())
    dump(out/'report.json',report)
if __name__=='__main__':
    p=argparse.ArgumentParser();p.add_argument('--root',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    with threadpool_limits(limits=32):main(a.root.resolve(),a.out.resolve())
