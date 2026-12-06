#!/usr/bin/env python3
"""Stage10C: local masked Schur solvability and extension controllability.
0-step offline diagnostic; no production core edits, field overwrite, or new forcing.
Actual 10B recorded mature-state rows; 8-element patch; fixed artificial outer boundary.
"""
import os
for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS','MKL_NUM_THREADS','NUMEXPR_NUM_THREADS'):
    os.environ[k]='1'
import argparse, hashlib, json, shutil, tarfile, tempfile
from pathlib import Path
import numpy as np
from scipy.linalg import block_diag, cho_factor, cho_solve, svd
import Stage10A as ta
import Stage10B as tb
A,NU,DT=ta.A,ta.NU,ta.DT
HERE=Path(__file__).resolve().parent
STEPS=(20000,40000)
MODES=('NATIVE_WEAK','NATIVE_STRONG','PHYSICAL_DIVERGENCE','EXTENSION_REACHABILITY')
LABELS=[f'T{step}_{mode}' for step in STEPS for mode in MODES]
def req(c,msg):
    if not c: raise RuntimeError(msg)
def norm(x): return float(np.linalg.norm(x))
def maximum(x): return float(np.max(np.abs(x))) if np.size(x) else 0.
def sha(p):
    h=hashlib.sha256()
    with open(p,'rb') as f:
        for block in iter(lambda:f.read(1024*1024),b''):h.update(block)
    return h.hexdigest()
def dump(p,x): p.write_text(json.dumps(x,indent=2,allow_nan=False)+'\n')
def read_manifest(p):
    return [(l.split(maxsplit=1)[0],l.split(maxsplit=1)[1].strip().lstrip('*')) for l in p.read_text().splitlines() if l.strip()]
def check(out):
    for h,name in read_manifest(out/'INPUT_SHA256.txt'):
        req(sha(out/name)==h,'input SHA mismatch: '+name)
def load_inputs(prev):
    d=prev/'P8_B_RHS_AUDIT'
    req((d/'QH_COMPLETE').read_text().split()==['40000','32'],'10B full completion marker')
    req('Stage10B diagnostics complete' in (d/'TB_COMPLETE').read_text(),'10B diagnostic completion')
    for h,name in read_manifest(prev/'TB_REFERENCE_SHA256.txt'):
        req(sha(prev/name)==h,'10B reference checksum '+name)
    paths=sorted(d.glob('tb_rows_rank*.dat'))
    req(len(paths)==32,'expected 32 rank files')
    raw=np.concatenate([np.loadtxt(f,ndmin=2) for f in paths if f.stat().st_size])
    req(raw.shape==(7776,52) and np.isfinite(raw).all(),'10B raw rows')
    hist=np.loadtxt(d/'tb_rhs_history.dat',ndmin=2)
    req(hist.shape==(12,29) and np.isfinite(hist).all(),'10B history')
    req(set(raw[:,0].astype(int))==set(tb.SAMPLES),'10B samples')
    req(maximum(hist[:,-1])==0,'10B live guard')
    req(np.all(hist[:,6]<=np.maximum(1e-13,5e-11*hist[:,7])) and
        np.all(hist[:,8]<=np.maximum(1e-13,5e-11*hist[:,9])),'10B global closure')
    rule=d/'QH_RULE.dat'
    # QH_RULE is in immutable input manifest, unlike result rows.
    qh=dict((name,h) for h,name in read_manifest(d/'QH_INPUT_SHA256.txt'))
    req('QH_RULE.dat' in qh and sha(rule)==qh['QH_RULE.dat'],'quadrature hash')
    qw=np.loadtxt(rule)
    req(qw.shape==(96,2) and maximum(qw-ta.sp.split_rule(16))<1e-12,'QE16 rule')
    return raw,hist,qw
def prepare(args):
    prev=args.previous.resolve();out=args.out.resolve()
    req(not out.exists(),'output exists; use fresh path')
    P=ta.Patch();raw,hist,qw=load_inputs(prev)
    N=P.assemble('native',9)
    data={}
    pre={'scope':__doc__,'steps':0,'workers':8,'patch_dofs':P.n,
         'source_10B_history_sha256':sha(prev/'P8_B_RHS_AUDIT/tb_rhs_history.dat'),
         'mature':{}}
    for step in STEPS:
        rr=raw[raw[:,0]==step]
        uu,shared=tb.local_rows(P,rr)
        base=np.c_[uu[:,12:14],uu[:,11]]
        mask=(uu[:,2:5]>.5)
        free_p=mask[:,0]&~P.outer
        fixed=np.column_stack([~mask[:,1]|P.outer,~mask[:,2]|P.outer|P.axis,~mask[:,0]|P.outer])
        with np.load(prev/f'reference_10A_mature_{step}.npz') as f:
            ref=f['field'];coeff=f['coeff']
        diff=base-ref
        req(maximum(diff[:,:2])<1e-8 and maximum(diff[:,2]-np.mean(diff[:,2]))<1e-8,'10B baseline replay')
        Z=uu[:,14:29]
        volume=maximum(Z[:,1:10].sum(1)-Z[:,10])
        rhs=maximum(Z[:,0]+Z[:,10:14].sum(1)-Z[:,14])
        req(volume<=max(1e-13,5e-11*maximum(Z)) and rhs<=max(1e-13,5e-11*maximum(Z)),'local signed closure')
        hh=hist[hist[:,0]==step][0]
        req(abs(hh[2]-1.5)<1e-12,'mature BDF2')
        # direct gradient transpose current BDF check using physical scaling.
        current=(hh[2]/DT)*A*A*(N['Gz'].T@base[:,0]+N['Gr'].T@base[:,1])
        bdf=Z[:,6];net=bdf-current
        bdrel=norm(net[free_p])/max(norm(bdf[free_p]),1e-30)
        req(bdrel<1e-3,'unexpected mature BDF replay mismatch')
        eq=(N['K']@base[:,2]-(Z[:,14]-Z[:,0])/A)[free_p]
        req(norm(eq)/max(norm((Z[:,14]-Z[:,0])[free_p]/A),1e-30)<1e-3,'native final equation')
        mass_err=maximum(1/uu[:,0]-A**3*np.diag(N['M'])) # patch boundary incomplete assembled mass; compare only inner
        mass_inner=maximum((1/uu[:,0]-A**3*np.diag(N['M']))[~P.outer])
        req(mass_inner<1e-12,'native assembled inner mass')
        data[step]=dict(field=base,coeff=coeff,fixed=fixed,raw_rows=rr,bdf=bdf,current=current,xy=P.xy,q=qw[:,0],w=qw[:,1])
        pre['mature'][str(step)]={'time':float(hh[1]),'shared_max':shared,
           'velocity_replay_max':maximum(diff[:,:2]),'pressure_gaugefree_replay_max':maximum(diff[:,2]-np.mean(diff[:,2])),
           'local_volume_closure':volume,'local_rhs_closure':rhs,'BDF_net_relative':bdrel,
           'inner_mass_max_error':mass_inner,'all_patch_mass_max_error':mass_err,
           'free_pressure':int(free_p.sum()),'free_axial':int((~fixed[:,0]).sum()),'free_radial':int((~fixed[:,1]).sum())}
    out.mkdir(parents=True)
    for step in STEPS:np.savez(out/f'mature_{step}.npz',**data[step])
    shutil.copy2(prev/'bf_reference_t0p4.npz',out/'bf_reference_t0p4.npz')
    dump(out/'preflight.json',pre)
    (out/'INPUT_SHA256.txt').write_text(''.join(f'{sha(out/n)}  {n}\n' for n in ['mature_20000.npz','mature_40000.npz','bf_reference_t0p4.npz','preflight.json']))
    check(out);print('Stage10C prepared, 8 workers, 0 steps',flush=True)
def div_matrix(P,kind,n):
    D=np.zeros((P.n,2*P.n))
    for e,z,r,w,B,DZ,DR,rat in P.parts(kind,n):
        ii=e['ids']
        D[np.ix_(ii,ii)]+=B.T@(w[:,None]*DZ)
        D[np.ix_(ii,ii+P.n)]+=B.T@(w[:,None]*(DR+rat))
    return D
def strong_div_rms(P,vals,kind,n=40):
    ss=vol=0.
    for e,z,r,w,B,DZ,DR,rat in P.parts(kind,n):
        dz=DZ@vals[e['ids'],0];dr=(DR+rat)@vals[e['ids'],1]
        ss+=np.sum(w*(dz+dr)**2);vol+=w.sum()
    return float(np.sqrt(ss/vol)/A)
def strong_cut_div_rms(P,vals,n=40):
    ss=vol=0.
    for e,z,r,w,B,DZ,DR,rat in P.parts('fluid',n):
        if not e['cut']:continue
        dv=DZ@vals[e['ids'],0]+(DR+rat)@vals[e['ids'],1]
        ss+=np.sum(w*dv**2);vol+=w.sum()
    return float(np.sqrt(ss/vol)/A)
def weighted_rms(v,M):
    return float(np.sqrt(np.sum(v*v/M)/np.sum(M))/A)
def matrices(P,Q,fixed):
    p=np.flatnonzero(~fixed[:,2])
    v=np.r_[np.flatnonzero(~fixed[:,0]),P.n+np.flatnonzero(~fixed[:,1])]
    H=block_diag(1.5*A/DT*Q['M']+NU/A*Q['K'],1.5*A/DT*Q['M']+NU/A*(Q['K']+Q['R']))
    G=np.vstack([Q['Gz'],Q['Gr']])
    Hf=H[np.ix_(v,v)];Gf=G[np.ix_(v,p)]
    factor=cho_factor(Hf)
    R=cho_solve(factor,-Gf)
    return p,v,H,G,Hf,Gf,factor,R
def trial_fields(P,base,p,v,dp,du,ghost=None,dg=None):
    f=base.copy();vel=np.zeros(2*P.n);vel[v]=du
    if ghost is not None:vel[ghost]=dg
    f[:,:2]+=vel.reshape(2,P.n).T;f[p,2]+=dp
    return f
def pressure_from_ppe(P,N,base,p,kind='fluid'):
    rhs,_=tb.continuum_source(P,base,kind,64 if kind!='native' else 9)
    dp=cho_solve(cho_factor(N['K'][np.ix_(p,p)]),(rhs-N['K']@base[:,2])[p])
    return dp
def summarize(P,base,f,c,q,w,bf,p,v,H,G,Ds,mass,cutmass,fixed,ghost=None):
    du=(f[:,:2]-base[:,:2]).T.ravel();dp=f[:,2]-base[:,2]
    mom=(H@du+G@dp)[v]
    d0=H[v]@du;d1=G[v]@dp
    sc=norm(d0)+norm(d1)
    vel_fixed=np.r_[fixed[:,0],fixed[:,1]]
    if ghost is not None:vel_fixed[ghost]=False
    req(maximum(du[vel_fixed])<1e-12 and maximum(dp[fixed[:,2]])<1e-12,'constraint changed')
    rr={'wall':ta.wall_metrics(P,f,c,q,w,bf),
        'max_dp_Pa':maximum(dp),'max_du_m_s':maximum(du),
        'momentum_increment_relative_closure':norm(mom)/max(sc,1e-30),
        'momentum_increment_max_scaled_weak':maximum(mom),
        'constraint_increment_max':max(maximum(du[vel_fixed]),maximum(dp[fixed[:,2]])),
        'native_strong_full_RMS_s_inv':strong_div_rms(P,f,'full'),
        'physical_exterior_RMS_s_inv':strong_div_rms(P,f,'fluid'),
        'physical_cut_RMS_s_inv':strong_cut_div_rms(P,f),
        'divergence_rows':{}}
    for name,D in Ds.items():
        m=(cutmass if name=='physical_strong' else mass)[p]
        b=(D@f[:,:2].T.ravel())[p];b0=(D@base[:,:2].T.ravel())[p]
        rr['divergence_rows'][name]={'RMS_s_inv':weighted_rms(b,m),
              'relative_to_baseline':norm(b/np.sqrt(m))/max(norm(b0/np.sqrt(m)),1e-30)}
    return rr
def exact_schur(P,Q,D,name,base,c,q,w,bf,fixed,Ds,mass,cutmass):
    p,v,H,G,Hf,Gf,fac,R=matrices(P,Q,fixed)
    B=D[np.ix_(p,v)]
    S=B@R
    d=(D@base[:,:2].T.ravel())[p]
    m=(cutmass if name.startswith('physical') or name.startswith('cut') else mass)[p]
    s=1/np.sqrt(m)
    S0=s[:,None]*S*s[None,:]
    U,sv,V=svd(S0,full_matrices=False)
    out={'scope':'exact local frozen Schur; pressure and velocity increments solve the chosen local equations; not a global solve',
         'scaled_singular_values':sv.tolist(),'scaled_condition':float(sv[0]/sv[-1]) if sv[-1]>0 else None,
         'rank':int(np.sum(sv>sv[0]*1e-12)),'free_pressure':len(p),'free_velocity':len(v),
         'adjoint_mismatch_relative':norm(B+Gf.T)/max(norm(B),1e-30),'variants':{}}
    fields={}
    for cutoff in (1e-12,1e-4,1e-3):
        keep=sv>sv[0]*cutoff
        dp=s*(V[keep].T@((U[:,keep].T@(-s*d))/sv[keep]))
        du=R@dp
        f=trial_fields(P,base,p,v,dp,du)
        rr=summarize(P,base,f,c,q,w,bf,p,v,H,G,Ds,mass,cutmass,fixed)
        rr.update(rank=int(keep.sum()),target_residual_relative=norm(s*(d+S@dp))/max(norm(s*d),1e-30),
                  retained_condition=float(sv[0]/sv[keep][-1]))
        tag=f'SVD_{cutoff:.0e}'
        out['variants'][tag]=rr;fields[tag]=f
    # Pressure-only physical PPE change, applied to the same native or cut velocity Helmholtz.
    return out,fields
def trust_ls(A0,b,radius):
    U,sv,V=svd(A0,full_matrices=False)
    keep=sv>sv[0]*1e-12
    ss=sv[keep];bb=U[:,keep].T@b
    def x(lam):return V[keep].T@(-ss*bb/(ss*ss+lam))
    z=x(0.)
    if radius is None or norm(z)<=radius:return z,0.,sv
    if radius==0:return np.zeros(A0.shape[1]),None,sv
    lo=0.;hi=ss[0]**2
    while norm(x(hi))>radius:hi*=4
    for _ in range(90):
        mid=(hi+lo)/2
        if norm(x(mid))>radius:lo=mid
        else:hi=mid
    return x(hi),hi,sv
def extension(P,N,base,c,q,w,bf,fixed,Ds,mass,cutmass):
    # Not a production ghost map: at a fixed actual mature snapshot, determine
    # whether changing ONLY the existing supported fictitious velocity extension
    # can reduce physical divergence without spoiling physical PPE pressure.
    p,v,H,G,Hf,Gf,fac,R=matrices(P,N,fixed)
    supported=P.inside&(np.hypot(*P.xy.T)>=.5-1e-12)
    ghost=np.r_[np.flatnonzero(supported&fixed[:,0]&~P.outer),
              P.n+np.flatnonzero(supported&fixed[:,1]&~P.outer&~P.axis)]
    req(len(ghost)>0 and len(np.intersect1d(ghost,v))==0,'ghost support/mask')
    # Prescribe pressure from the physical continuum PPE with identical fixed p.
    dp=pressure_from_ppe(P,N,base,p)
    du=R@dp
    D=Ds['physical_strong'];m=cutmass[p];scale=1/np.sqrt(m)
    r=(D@base[:,:2].T.ravel())[p]+D[np.ix_(p,v)]@du
    E=cho_solve(fac,-H[np.ix_(v,ghost)])
    T=D[np.ix_(p,ghost)]+D[np.ix_(p,v)]@E
    gm=np.r_[mass,mass][ghost];gs=1/np.sqrt(gm)
    g0=base[:,:2].T.ravel()[ghost]
    radius0=norm(g0*np.sqrt(gm))
    out={'scope':'frozen extension reachability with fixed independently reconstructed pressure; existing exterior cage and pressure fixed rows unchanged; not a coefficient map or actual trace enforcement',
         'ghost_supported_components':len(ghost),'baseline_ghost_weighted_norm':radius0,
         'variants':{}}
    fields={}
    for frac in (0.,.25,1.,None):
        dg0,lam,sv=trust_ls(scale[:,None]*T*gs[None,:],scale*r,None if frac is None else frac*radius0)
        dg=gs*dg0;dun=du+E@dg
        f=trial_fields(P,base,p,v,dp,dun,ghost,dg)
        rr=summarize(P,base,f,c,q,w,bf,p,v,H,G,Ds,mass,cutmass,fixed,ghost)
        rr.update(ghost_increment_relative=norm(dg0)/max(radius0,1e-30),
                  ghost_max_increment_m_s=maximum(dg),trust_multiplier=lam,
                  physical_div_relative_to_PPE_only=norm(scale*(r+T@dg))/max(norm(scale*r),1e-30),
                  support_rank=int(np.sum(sv>sv[0]*1e-12)),support_singular_values=sv.tolist())
        tag='UNBOUNDED' if frac is None else f'RADIUS_{frac:g}'
        out['variants'][tag]=rr;fields[tag]=f
    # Distinguish weak-row reduction from actual L2(div u) reduction.
    # Build the pointwise derivative response before quadrature projection.
    allmap=np.zeros((2*P.n,len(ghost)))
    allmap[v]=E;allmap[ghost]=np.eye(len(ghost))
    ppe=trial_fields(P,base,p,v,dp,du)
    mats=[];vals=[]
    for el,z,r,ww,B,DZ,DR,rat in P.parts('fluid',40):
        ids=el['ids']
        dd=DZ@allmap[ids]+(DR+rat)@allmap[ids+P.n]
        dv=DZ@ppe[ids,0]+(DR+rat)@ppe[ids,1]
        mats.append(np.sqrt(ww)[:,None]*dd*gs[None,:])
        vals.append(np.sqrt(ww)*dv)
    strong_A=np.vstack(mats);strong_b=np.concatenate(vals)
    out['strong_volume_variants']={}
    for frac in (.01,.05,.25,1.,None):
        dg0,lam,sv=trust_ls(strong_A,strong_b,None if frac is None else frac*radius0)
        dg=gs*dg0;dun=du+E@dg
        f=trial_fields(P,base,p,v,dp,dun,ghost,dg)
        rr=summarize(P,base,f,c,q,w,bf,p,v,H,G,Ds,mass,cutmass,fixed,ghost)
        rr.update(ghost_increment_relative=norm(dg0)/max(radius0,1e-30),
                  ghost_max_increment_m_s=maximum(dg),trust_multiplier=lam,
                  physical_L2_div_relative_to_PPE_only=norm(strong_b+strong_A@dg0)/max(norm(strong_b),1e-30),
                  support_rank=int(np.sum(sv>sv[0]*1e-12)),support_singular_values=sv.tolist())
        tag='UNBOUNDED' if frac is None else f'RADIUS_{frac:g}'
        out['strong_volume_variants'][tag]=rr;fields['STRONG_'+tag]=f
    return out,fields
def joint_bounded(P,N,base,c,q,w,bf,fixed,Ds,mass,cutmass,strict=False):
    """One convex, pressure-and-ghost feasibility probe, not a production constraint.
    Keep pressure close to independently reconstructed PPE. Require wall errors
    no larger than the PPE-only response; no BF values enter objective or bounds.
    """
    from scipy.optimize import minimize
    p,v,H,G,Hf,Gf,fac,R=matrices(P,N,fixed)
    support=P.inside&(np.hypot(*P.xy.T)>=.5-1e-12)
    ghost=np.r_[np.flatnonzero(support&fixed[:,0]&~P.outer),
              P.n+np.flatnonzero(support&fixed[:,1]&~P.outer&~P.axis)]
    dp=pressure_from_ppe(P,N,base,p)
    du=R@dp
    ppe=trial_fields(P,base,p,v,dp,du)
    # Dimensionless variables, unit-ball pressure and ghost trust budgets.
    pnorm=norm(dp*np.sqrt(mass[p]))
    gm=np.r_[mass,mass][ghost]
    gnorm=norm(base[:,:2].T.ravel()[ghost]*np.sqrt(gm))
    ps=.25*pnorm/np.sqrt(mass[p])
    gs=.05*gnorm/np.sqrt(gm)
    ng=len(ghost);np0=len(p);n=np0+ng
    E=cho_solve(fac,-H[np.ix_(v,ghost)])
    umap=np.zeros((2*P.n,n));umap[np.ix_(v,np.arange(np0))]=R*ps[None,:]
    umap[np.ix_(v,np.arange(np0,n))]=E*gs[None,:]
    umap[np.ix_(ghost,np.arange(np0,n))]=np.diag(gs)
    pmap=np.zeros((P.n,n));pmap[np.ix_(p,np.arange(np0))]=np.diag(ps)
    # Gram matrices for convex quadratics ||A x + b||^2 / ||b||^2.
    def gram(M,b,cap=None):
        scale=max(norm(b) if cap is None else float(cap),1e-30)
        m=M/scale;b=b/scale
        return m.T@m,m.T@b,float(b@b)
    def val(Q,x):
        a,b,c=Q
        return float(x@(a@x)+2*b@x+c)
    def jac(Q,x):return 2*(Q[0]@x+Q[1])
    # Direct L2 divergence of the physical domain; not projected weak rows.
    Q=np.zeros((n,n));qb=np.zeros(n);qc=0.
    for el,z,r,ww,B,DZ,DR,rat in P.parts('fluid',40):
        ids=el['ids'];sw=np.sqrt(ww)
        mat=sw[:,None]*(DZ@umap[ids]+(DR+rat)@umap[ids+P.n])
        b=sw*(DZ@ppe[ids,0]+(DR+rat)@ppe[ids,1])
        Q+=mat.T@mat;qb+=mat.T@b;qc+=b@b
    obj=(Q/qc,qb/qc,1.)
    # RMS caps for feasibility only, at PPE-only values with 1e-6 relative slack.
    # Do not insert any of these constraints into Nek5000 time integration.
    mu,r,ww=P.wall(160);sw=np.sqrt(ww/ww.sum())
    uz,uz_z,uz_r=P.sample(umap[:P.n],mu,r);ur,ur_z,ur_r=P.sample(umap[P.n:],mu,r)
    pv,pz,pr=P.sample(pmap,mu,r)
    f,fz,fr=P.sample(ppe,mu,r)
    un=mu*f[:,0]+r*f[:,1];ut=-r*f[:,0]+mu*f[:,1]
    exact_p=ta.exact(mu,r,c)[0][:,2]
    pe=f[:,2]-exact_p
    pe-=np.average(pe,weights=ww)
    pv-=np.average(pv,axis=0,weights=ww)
    pn=(mu*fz[:,2]+r*fr[:,2])/A-ta.sy.exact_wall_pn(mu,c)/A
    pg=(mu[:,None]*pz+r[:,None]*pr)/A
    constraints={}
    for name,mat,vec in (
       ('Un_RMS',mu[:,None]*uz+r[:,None]*ur,un),
       ('Ut_RMS',-r[:,None]*uz+mu[:,None]*ur,ut),
       ('gauge_free_pressure_vs_Lamb',pv,pe),
       ('normal_pressure_gradient_vs_Lamb',pg,pn)):
        b=sw*vec;m=sw[:,None]*mat
        constraints[name]=gram(m,b,norm(b)*(1+1e-6))
    if strict:
        # Shear, total normal traction, wall strong divergence and scalar-product
        # extraction must also remain within the pressure-only control's errors.
        # No reference BF is used; the exact Lamb field is the target.
        szz=2*NU/A*uz_z;srr=2*NU/A*ur_r;szr=NU/A*(uz_r+ur_z)
        snz=mu[:,None]*szz+r[:,None]*szr
        snr=mu[:,None]*szr+r[:,None]*srr
        shear=-r[:,None]*snz+mu[:,None]*snr
        nt=mu[:,None]*snz+r[:,None]*snr-pv
        dv=(uz_z+ur_r+ur/r[:,None])/A
        tr,_=ta.sp.wall_values(np.c_[f,fz[:,0]/A,fr[:,0]/A,fz[:,1]/A,fr[:,1]/A],mu,ww/ww.sum())
        lw,_=ta.sp.lamb_wall(mu,c,ww/ww.sum())
        for name,mat,vec in (
          ('shear_vs_Lamb',shear,tr[:,3]-lw[:,1]),
          ('normal_traction_vs_Lamb',nt,tr[:,4]-lw[:,2]),
          ('wall_strong_divergence',dv,tr[:,5])):
            b=sw*vec;m=sw[:,None]*mat
            constraints[name]=gram(m,b,norm(b)*(1+1e-6))
        sh=1.14*np.c_[q,np.sqrt(1-q*q)]
        sample_ppe=P.sample(ppe,*sh.T)[0]
        zmat=P.sample(umap[:P.n],*sh.T)[0]
        rmat=P.sample(umap[P.n:],*sh.T)[0]
        pmat=P.sample(pmap,*sh.T)[0]
        craw=ta.sp.raw_from_rule(q,w,*sample_ppe.T)
        # extraction is linear (includes gauge removal). Apply to columns.
        ext=np.column_stack([ta.sp.raw_from_rule(q,w,zmat[:,i],rmat[:,i],pmat[:,i]) for i in range(n)])
        b=craw-c
        constraints['coefficient_extraction']=gram(ext,b,norm(b)*(1+1e-6))
    # two separate trust budgets rather than an arbitrary penalty sum.
    d0=np.zeros(n);d0[:np0]=1;d1=1-d0
    cons=[{'type':'ineq','fun':lambda x,Q=Q:1-val(Q,x),'jac':lambda x,Q=Q:-jac(Q,x)}
          for Q in constraints.values()]
    for diag in (d0,d1):
        cons.append({'type':'ineq','fun':lambda x,d=diag:1-float((d*x)@x),
                     'jac':lambda x,d=diag:-2*d*x})
    # x=0 is a known feasible starting point. A failed optimizer is not a
    # proof of infeasibility; retain its output separately and never promote.
    res=minimize(lambda x:val(obj,x),np.zeros(n),jac=lambda x:jac(obj,x),
        method='SLSQP',bounds=[(-1.,1.)]*n,constraints=cons,
        options={'ftol':1e-10,'maxiter':250,'disp':False})
    x=res.x
    violations={k:max(0.,val(Q,x)-1) for k,Q in constraints.items()}
    violations.update(pressure_budget=max(0.,norm(x[:np0])**2-1),
                      ghost_budget=max(0.,norm(x[np0:])**2-1))
    admissible=bool(np.isfinite(x).all() and max(violations.values())<=1e-6)
    if not admissible:
        # Known feasible control is retained if optimizer did not find feasible output.
        x=np.zeros(n)
    f=ppe.copy();f[:,:2]+=(umap@x).reshape(2,P.n).T;f[:,2]+=pmap@x
    metrics=summarize(P,base,f,c,q,w,bf,p,v,H,G,Ds,mass,cutmass,fixed,ghost)
    return {'scope':__doc__,'optimization_success':bool(res.success),
        'optimizer_message':str(res.message),'iterations':int(res.nit),
        'returned_trial_admissible':admissible,'raw_trial_violations':violations,
        'pressure_budget_relative_to_PPE_shift':.25,'ghost_budget_relative_to_baseline':.05,
        'wall_caps':list(constraints),'cap_relative_slack':1e-6,'strict':strict,'cap_scope':'PPE-only control; read-only feasibility, not production constraints',
        'physical_L2_div_relative_to_PPE_only':float(np.sqrt(max(0.,val(obj,x)))),
        'pressure_budget_used':norm(x[:np0]),'ghost_budget_used':norm(x[np0:]),
        'metrics':metrics},f
def worker(args):
    out=args.out.resolve();check(out)
    rank=args.rank if args.rank is not None else int(os.environ['SLURM_PROCID'])
    req(0<=rank<8,'worker rank')
    step=STEPS[rank//4];mode=MODES[rank%4];label=LABELS[rank]
    req(not (out/f'{label}.json').exists(),'worker result exists; use fresh output')
    P=ta.Patch()
    with np.load(out/f'mature_{step}.npz') as ff:
        base,c,fixed,q,w,xy=[ff[k] for k in ('field','coeff','fixed','q','w','xy')]
    req(maximum(xy-P.xy)<1e-13,'geometry')
    bf=None
    if step==20000:
        with np.load(out/'bf_reference_t0p4.npz') as ff:bf=tuple(ff[k] for k in ('mu','w','wall'))
    N=P.assemble('native',9);C=P.assemble('fluid',64)
    G=np.vstack([N['Gz'],N['Gr']])
    Dn=div_matrix(P,'native',9);Df=div_matrix(P,'fluid',64)
    Ds={'native_weak':-G.T,'native_strong':Dn,'physical_strong':Df}
    mass=np.diag(N['M']);cutmass=np.diag(C['M']) # positive squared-basis diagonal, not a physical lumped mass
    req(np.all(mass>0) and np.all(cutmass>0),'positive mass')
    p,v,H,G,Hf,Gf,fac,R=matrices(P,N,fixed)
    baseline=summarize(P,base,base,c,q,w,bf,p,v,H,G,Ds,mass,cutmass,fixed)
    if mode=='EXTENSION_REACHABILITY':
        report,fields=extension(P,N,base,c,q,w,bf,fixed,Ds,mass,cutmass)
        jj,jf=joint_bounded(P,N,base,c,q,w,bf,fixed,Ds,mass,cutmass)
        report['joint_bounded']=jj;fields['JOINT_BOUNDED']=jf
        js,jfs=joint_bounded(P,N,base,c,q,w,bf,fixed,Ds,mass,cutmass,strict=True)
        report['joint_strict']=js;fields['JOINT_STRICT']=jfs
    elif mode=='PHYSICAL_DIVERGENCE':
        report,fields=exact_schur(P,N,Df,'physical_native',base,c,q,w,bf,fixed,Ds,mass,cutmass)
        # Same physical continuity rows, replace both H and G by cut-domain versions.
        cc,ff=exact_schur(P,C,Df,'cut_physical',base,c,q,w,bf,fixed,Ds,mass,cutmass)
        report['cut_operator_control']=cc
        fields.update({'CUT_'+k:v for k,v in ff.items()})
    else:
        D=Ds['native_weak' if mode=='NATIVE_WEAK' else 'native_strong']
        report,fields=exact_schur(P,N,D,'native',base,c,q,w,bf,fixed,Ds,mass,cutmass)
    # All comparisons use the same local artificial outer boundary. On the cut operator
    # control the increment consistency is relative to CUT H,G, not production H,G.
    report.update(label=label,step=step,baseline=baseline)
    np.savez_compressed(out/f'{label}_fields.npz',xy=P.xy,baseline=base,**fields)
    dump(out/f'{label}.json',report)
    print(label,'COMPLETE',flush=True)
def analyze(args):
    out=args.out.resolve();check(out)
    res={'scope':__doc__,'preflight':json.loads((out/'preflight.json').read_text()),'workers':{}}
    for label in LABELS:
        req((out/f'{label}.json').is_file() and (out/f'{label}_fields.npz').is_file(),'missing '+label)
        res['workers'][label]=json.loads((out/f'{label}.json').read_text())
    dump(out/'Stage10C_summary.json',res)
    print('8 workers complete, 0 CFD steps',flush=True)
def collect(args):
    out=args.out.resolve();req(not args.archive.exists(),'archive exists')
    check(out)
    with tarfile.open(args.archive,'w:gz') as t:t.add(out,arcname=out.name)
    print(args.archive,args.archive.stat().st_size)
def main():
    p=argparse.ArgumentParser(description=__doc__);s=p.add_subparsers(dest='cmd',required=True)
    a=s.add_parser('prepare');a.add_argument('--previous',type=Path,required=True);a.add_argument('--out',type=Path,required=True);a.set_defaults(fn=prepare)
    for cmd,fn in [('worker',worker),('analyze',analyze),('collect',collect),('check',lambda a:check(a.out))]:
        a=s.add_parser(cmd);a.add_argument('--out',type=Path,required=True);a.set_defaults(fn=fn)
        if cmd=='worker':a.add_argument('--rank',type=int)
        if cmd=='collect':a.add_argument('--archive',type=Path,required=True)
    a=p.parse_args();a.fn(a)
if __name__=='__main__': main()
