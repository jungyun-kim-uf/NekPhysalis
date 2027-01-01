#!/usr/bin/env python3
"""Completion/diagnostic integrity gate, not a physical accuracy acceptance."""
import json, math, re, struct, sys
from pathlib import Path

def rows(path):
    return [[float(x.replace('D','E')) for x in l.split()] for l in path.read_text().splitlines() if l.strip() and not l.lstrip().startswith('#')]

def verify(c):
    c=Path(c).resolve(); m=json.loads((c/'CASE_META.json').read_text()); ne=m['Nel']; n=m['P']+1; dt=m['dt']; steps=m['numSteps']; wi=m['writeInterval']
    fields=[]
    for p in sorted(c.glob('set0.f*')):
        if not re.fullmatch(r'set0\.f\d+',p.name):continue
        with p.open('rb') as f:h=f.read(132).decode('ascii').split();marker=f.read(4)
        assert h[0]=='#std',p
        w,nx,ny,nz,nel,ng=map(int,h[1:7]);t=float(h[7].replace('D','E')); step,fid,nf=map(int,h[8:11]);code=h[11]
        assert w==8 and nx==ny==n and nz==1 and nel==ng==ne and fid==0 and nf==1 and 'U' in code and 'P' in code,p
        assert any(abs(struct.unpack(e+'f',marker)[0]-6.54321)<1e-4 for e in ('<','>')),p
        assert p.stat().st_size>=136+4*ne+w*ne*n*n*(2*('X'in code)+3) and abs(t-step*dt)<1e-8,p
        fields.append(dict(file=p.name,step=step,time=t,bytes=p.stat().st_size,code=code))
    assert [x['step'] for x in fields]==list(range(wi,steps+1,wi)) and 'X' in fields[0]['code'],'field output incomplete'
    extra=[]
    for p in sorted(c.glob('dta*set*.f*')):
        with p.open('rb') as f:h=f.read(132).decode('ascii').split();marker=f.read(4)
        assert h[0]=='#std' and tuple(map(int,h[1:7]))==(8,n,n,1,ne,ne),p
        t=float(h[7].replace('D','E'));step,fid,nf=map(int,h[8:11]);code=h[11]
        assert fid==0 and nf==1 and all(k in code for k in 'UP') and abs(t-step*dt)<1e-8,p
        assert any(abs(struct.unpack(e+'f',marker)[0]-6.54321)<1e-4 for e in ('<','>')),p
        assert p.stat().st_size>=136+4*ne+8*ne*n*n*(2*('X' in code)+3),p
        extra.append(dict(file=p.name,step=step,time=t,bytes=p.stat().st_size,code=code))
    assert sorted(x['step'] for x in extra)==[steps-2,steps-1], 'adjacent diagnostic output incomplete'
    g=rows(c/'a04_upcage_geometry.dat')[-1];assert len(g)==16 and all(map(math.isfinite,g)),g
    mode,us,ps,ul,pl,uc,pc,nu,np=map(int,g[:9]); assert mode==m['stage9_cage_mode'] and nu>0 and np==0 and g[-1]==0,g
    assert us==(0 if m['dual_velocity_cage'] else (1 if m['u_topology'].startswith('Uout') else -1)) and ps==0,g
    helm=rows(c/'core_d_helm_audit.dat')[-1];proj=rows(c/'core_d_projector_audit.dat')[-1]
    assert len(helm)==5 and len(proj)==4 and helm[-1]==0 and proj[-2:]==[0,0],(helm,proj)
    ufree,ufix,uin,uout=map(int,helm[:4]); pfree,pfix=map(int,proj[:2])
    assert uin+uout==nu
    if m['interior_free']:
        assert ufree>0 and ufix==0,(helm,proj)
    else:
        assert ufree==0 and ufix>0,(helm,proj)
    if m['pressure_interior_free']:
        assert pfree>0 and pfix==0
    else:
        assert pfree==0 and pfix>0
    assert uin>0 if us in (0,-1) else uin==0
    assert uout>0 if us in (0,1) else uout==0
    assert ul==int(m['u_topology'][-1]) and pl==0 and uc==int('_C' in m['u_topology']) and pc==0,g
    assert 1e-10<g[9]<=g[10] and g[11]==g[12]==0 and abs(g[13]-m['q_over_a'])<1e-10,g
    assert g[13]>g[10]+1e-10 and g[14]==0, 'Sampling/cage overlap'
    import csv
    with (c/'native_divergence.csv').open() as fp: native=list(csv.DictReader(fp))
    assert len(native)==10 and int(native[0]['npoints'])==ne*(n-2)**2
    op=rows(c/'stage23_operator_audit.dat')[-1]
    assert len(op)==9 and op[2]==0,op
    if m['pressure_interior_free']:
        assert int(op[1])==ne*(n-2)**2 and op[3]==0,op
    else:
        null=rows(c/'a3_extra_null_rows.dat')
        assert null and int(null[0][0])==1
        assert int(op[1])+int(op[3])==ne*(n-2)**2 and op[0]==pfix>0 and op[3]==pfix+int(null[0][1]),op
    schur=rows(c/'td05_full_pressure_schur.dat')
    assert schur and all(len(x)==8 and all(map(math.isfinite,x)) for x in schur),schur[-3:]
    assert any(int(x[0])==1 for x in schur) and any(int(x[0])==steps for x in schur)
    a=rows(c/'a04_cage_audit.dat'); assert a and all(len(x)==15 and all(map(math.isfinite,x)) for x in a),'invalid audit'
    assert all(int(x[3])==uin and int(x[4])==uout and int(x[5])==np for x in a),'selected mask count mismatch'
    for step in (1,steps):
        for phase in (0,1):assert any(int(x[0])==step and int(x[1])==phase for x in a),(step,phase)
    pre=[x for x in a if x[1]==0];post=[x for x in a if x[1]==1]
    result=dict(status='FULL_TIME_OUTPUT_COMPLETE_NOT_ACCURACY_VALIDATED',case=c.name,interior_free=m['interior_free'],helm_mask_audit=helm,projector_audit=proj,fields=fields,adjacent_fields=extra,geometry=dict(mode=mode,u_copies=nu,p_copies=np,u_min=g[9],u_max=g[10],p_min=g[11],p_max=g[12],q=g[13],sampling_overlap_warning=bool(g[14])),max_pre_Uin_target_error=max(x[6] for x in pre),max_pre_Uout_target_error=max(x[7] for x in pre),max_pre_P_target_error=None,max_post_Uin_mismatch=max(x[9] for x in post),max_post_Uout_mismatch=max(x[10] for x in post),max_post_P_gaugefree_RMS=None,pressure_cage=False,final_full_pressure_schur=schur[-1],final_post_audit=next(x for x in reversed(post) if int(x[0])==steps))
    tmp=c/'RUN_COMPLETE.json.tmp';tmp.write_text(json.dumps(result,indent=2)+'\n');tmp.replace(c/'RUN_COMPLETE.json');print(result['status'],c)
if __name__=='__main__':verify(sys.argv[1])
