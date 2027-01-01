#!/usr/bin/env python3
"""UPCAGE comparison: actual sphere, fixed physical annuli and matched BF.
No cage-dependent G1/G2/G3 redefinition. Optional strong residuals only.
"""
import argparse, json, math
from pathlib import Path
import numpy as np
from field_tools import Field, surface, surface_traction, volume_grid, basis, fields, numeric_rows, writecsv, reference_errors, surface_bf_errors, roots_legendre, rms, A, U, RHO, MU, BF24_CD
import matplotlib.pyplot as plt

REGIONS={'near_1_1p3':(1.,1.3),'shell_1p3_2':(1.3,2.),'shell_2_5':(2.,5.)}

from corrected_momentum import common_momentum

def main():
    root=Path(__file__).resolve().parent;p=argparse.ArgumentParser(description=__doc__);p.add_argument('--root',type=Path,default=root);p.add_argument('--out',type=Path,default=root/'00Post_hP');p.add_argument('--bf-field',type=Path,action='append',default=[],help='BF native snapshots, first may contain X; only exact time matches used');p.add_argument('--surface-n',type=int,default=1024);p.add_argument('--annulus-n',type=int,default=96);p.add_argument('--theta-n',type=int,default=128);p.add_argument('--case',action='append');p.add_argument('--strong-residual',action='store_true',help='optional strong spatial/full BDF2 residual; not native discrete');a=p.parse_args();root=a.root.resolve();out=a.out.resolve();out.mkdir(parents=True,exist_ok=True)
    inv=json.loads((root/'PREPARED.json').read_text())['cases'];stat=[];summary=[];hist=[];regional=[];bfrows=[];surfprof=[]
    bfmap={};bg=None
    from field_tools import header
    for fp in sorted(a.bf_field,key=lambda x:header(x)['t']):
        b=Field(fp,geometry=bg,bf=True,velocity_scale=1.);bg=b
        if b.n!=25:raise ValueError('expected BF P24')
        t=round(b.h['t'],8)
        if t in bfmap:raise ValueError('duplicate BF time')
        bfmap[t]=b
    for row in inv:
        name=row['case'];c=root/name
        if a.case and name not in a.case:continue
        label={k:row[k] for k in ('case','P','dt','q_over_a','ranks','u_topology','p_topology','mode','interior_free','dual_velocity_cage','variation','domain','h_over_a','pressure_cage','Nx','Nr')};print(name,flush=True)
        st={**label,'status':'NOT_COMPLETED'}
        try:
            fs,bad=fields(c);st['available_times']=','.join(map(str,sorted(fs)));st['rejected']=';'.join(bad)
            # Partial jobs are recorded, never ranked as successful.
            if not (c/'RUN_COMPLETE.json').exists():
                st['status']='STARTED_OR_FAILED' if (c/'RUN_STARTED').exists() else 'NOT_STARTED';stat.append(st);continue
            verified=json.loads((c/'RUN_COMPLETE.json').read_text());assert verified['status']=='FULL_TIME_OUTPUT_COMPLETE_NOT_ACCURACY_VALIDATED'
            expected=[round(row['dt']*i,8) for i in range(row['writeInterval'],row['numSteps']+1,row['writeInterval'])];assert sorted(fs)==expected,'missing expected field'
            st['status']='OUTPUT_COMPLETE';geo=None;final=None;force=numeric_rows(c/'stage35AR_forces.dat',12)
            for t,path in sorted(fs.items()):
                f=Field(path,geometry=geo,velocity_scale=1.);geo=f;f.make_cart(row['Nx'],row['Nr']);assert np.allclose([f.zmin,f.zmax,f.rmin,f.rmax],[row['zmin'],row['zmax'],0,row['rmax']],atol=1e-9,rtol=0);assert f.n==int(row['P'])+1 and f.h['w']==8
                rr={**label,'time':t,'step':f.h['step'],**surface(f,a.surface_n)}
                if len(force):
                    fr=force[np.isclose(force[:,1],t,atol=1e-8,rtol=0)]
                    if len(fr):rr.update(Cd_CV=float(fr[-1,2]),Cd_Lamb=float(fr[-1,3]),Cd_Lamb_signed=float(fr[-1,4]))
                hist.append(rr)
                if t in bfmap and np.allclose([bfmap[t].lo[:,0].min(),bfmap[t].hi[:,0].max(),bfmap[t].lo[:,1].min(),bfmap[t].hi[:,1].max()],[f.zmin,f.zmax,f.rmin,f.rmax],rtol=0,atol=2e-4):
                    for v in reference_errors(f,bfmap[t],a.annulus_n,a.theta_n):bfrows.append({**label,'time':t,'kind':'volume',**v})
                    bfrows.append({**label,'time':t,'kind':'surface',**surface_bf_errors(f,bfmap[t],a.surface_n)})
                if t not in (.4,1.):continue
                older=None
                if t==1. and a.strong_residual:
                    adj=sorted(verified['adjacent_fields'],key=lambda x:x['step'])
                    assert [x['step'] for x in adj]==[row['numSteps']-2,row['numSteps']-1]
                    f2=Field(c/adj[0]['file'],geometry=geo,velocity_scale=1.);f2.make_cart(row['Nx'],row['Nr'])
                    f1=Field(c/adj[1]['file'],geometry=geo,velocity_scale=1.);f1.make_cart(row['Nx'],row['Nr'])
                    assert f1.n==f2.n==f.n and np.allclose(f1.xy,f.xy,rtol=0,atol=1e-12) and np.allclose(f2.xy,f.xy,rtol=0,atol=1e-12)
                    older=(f1,f2,row['dt'])
                if a.strong_residual:
                    for reg,(lo,hi) in REGIONS.items():
                        z,r,w=volume_grid(lo,hi,a.annulus_n,a.theta_n);regional.append({**label,'time':t,'region':reg,'residual_kind':'corrected_GL_GJ_strong_BDF2' if older else 'corrected_GL_GJ_strong_spatial_only',**common_momentum(f,z,r,w,older=older)})
                if t==1.:
                    x,w=roots_legendre(a.surface_n);p0,v,tau=surface_traction(f,x);pmean=np.average(p0,weights=w);rea=RHO*U*A/MU
                    cp=float(-4*np.dot(w,(p0-pmean)*x));cv=float(4/rea*np.dot(w,v*x-tau*np.sqrt(1-x*x)));rr.update(Cd_raw_surface_pressure=cp,Cd_raw_surface_viscous=cv,Cd_raw_surface_total=cp+cv)
                    angle=np.linspace(0,np.pi,721);zz=np.cos(angle);rad=np.sin(angle);vel=f.sample(zz,rad)
                    writecsv(out/'surface'/f'{name}.csv',[dict(theta_deg=float(th),un_over_U=float(vv[0]*z+vv[1]*r),ut_over_U=float(-vv[0]*r+vv[1]*z),uz_over_U=float(vv[0]),ur_over_U=float(vv[1]),p_gaugefree_over_rhoU2=float(vv[2]-pmean)) for th,vv,z,r in zip(np.degrees(angle),vel,zz,rad)])
                    # Actual signed-distance SEM profile at fixed angles, no imposed surface data.
                    tt=np.linspace(np.deg2rad(5.),np.deg2rad(175.),171)
                    dd=np.linspace(-.20,.20,81)
                    z=(1+dd[:,None])*np.cos(tt)[None,:];r=(1+dd[:,None])*np.sin(tt)[None,:]
                    vf=f.sample(z,r); un=vf[:,:,0]*np.cos(tt)+vf[:,:,1]*np.sin(tt)
                    ut=-vf[:,:,0]*np.sin(tt)+vf[:,:,1]*np.cos(tt)
                    writecsv(out/'signed_distance'/f'{name}.csv',[dict(theta_deg=float(th),d_over_a=float(d),un_over_U=float(un[j,i]),ut_over_U=float(ut[j,i]),p_over_rhoU2=float(vf[j,i,2])) for j,d in enumerate(dd) for i,th in enumerate(np.degrees(tt))])
                    # Finite-band secants, not exact one-sided derivatives; useful as smoothness diagnostics.
                    for delta in (.025,.05,.1):
                        jj=int(round(delta/.005)); mid=len(dd)//2
                        outside=(ut[mid+jj]-ut[mid])/delta;inside=(ut[mid]-ut[mid-jj])/delta
                        rr[f'tangent_secant_mismatch_delta_{delta:g}']=rms(outside-inside,np.sin(tt))
                    rr.update(pressure_cage=row['pressure_cage'],geometry_warning=verified['geometry']['sampling_overlap_warning'],Ucage_min=verified['geometry']['u_min'],Ucage_max=verified['geometry']['u_max'],Pcage_min=verified['geometry']['p_min'],Pcage_max=verified['geometry']['p_max'],post_Uin_mismatch=verified['max_post_Uin_mismatch'],post_Uout_mismatch=verified['max_post_Uout_mismatch'],post_P_gaugefree_RMS=verified['max_post_P_gaugefree_RMS'],Uin_copies=int(verified['helm_mask_audit'][2]),Uout_copies=int(verified['helm_mask_audit'][3]),Pcage_copies=int(verified['geometry']['p_copies']),Uinside_free_copies=int(verified['helm_mask_audit'][0]),Pinside_free_copies=int(verified['projector_audit'][0]))
                    if 'final_full_pressure_schur' in verified:
                        sr=verified['final_full_pressure_schur']
                        rr.update(full_pressure_schur_RHS_norm=sr[3],full_pressure_schur_residual_norm=sr[4],full_pressure_schur_relative_residual=sr[5])
                    for v in regional:
                        if v['case']==name and v['time']==1.:rr.update({v['region']+'_'+k:val for k,val in v.items() if k.endswith(('_RMS','_Linf_sampled'))})
                    import csv
                    with (c/'native_divergence.csv').open() as fp:
                        for nd in csv.DictReader(fp):
                            for metric in ('Rc_discrete_RMS','Rc_discrete_Linf','weak_Du_L2'):
                                if nd[metric].strip(): rr[nd['region']+'_'+metric]=float(nd[metric])
                    with (c/'native_momentum.csv').open() as fp:
                        for nm in csv.DictReader(fp):
                            for metric in ('Rm_native_unmasked_RMS','Rm_native_unmasked_Linf','Rm_native_free_RMS','Rm_native_free_Linf'):
                                val=float(nm[metric])
                                if val>=0 and np.isfinite(val):
                                    rr[nm['region']+'_'+metric]=val
                    final=rr
            assert final is not None;summary.append(final)
        except Exception as e:st.update(status='POSTPROCESS_ERROR',error=repr(e));print('ERROR',name,e,flush=True)
        stat.append(st)
    for name,data in [('case_status',stat),('upcage_summary',summary),('surface_history',hist),('regional_residuals',regional),('matched_BF_errors',bfrows)]:writecsv(out/(name+'.csv'),data)
    print(f'Completed with valid postprocessing: {len(summary)}/{len(stat)}')
    if any(x['status']=='POSTPROCESS_ERROR' for x in stat):raise SystemExit(2)
if __name__=='__main__':main()
