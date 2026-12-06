#!/usr/bin/env python3
"""Read-only 9R root-cause diagnostic. No case generation or CFD execution.

Fixed sphere, 9R P8/HN5, rho=1. Verify baseline input hashes and binary
checkpoints before evaluating. All physical gradient calculations use native
polynomials represented by the archived XUP output. BF normal derivative is
a one-sided extrapolation of stored shell samples, not an exact BF derivative.
"""
import os
for key in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):
    os.environ[key]="1"
import argparse,json
from pathlib import Path
import numpy as np
from scipy.spatial import cKDTree
from scipy.linalg import block_diag
import NekPhysalis_stage9P_all_orders as sp
import NekPhysalis_stage9Q_parallel_improvements as sq
import NekPhysalis_stage9V_verify_32 as v

def wall_derivs(f,mu):
    st=np.sqrt(1-mu*mu); xyz=np.c_[mu,st]*sp.A
    k=np.where(mu<0,f.lookup[72],f.lookup[73])
    q=2*(xyz-f.center[k])/sp.A
    X,Y=f.B(q[:,0]),f.B(q[:,1])
    DX,DY=f.B.derivative(q[:,0])*2/sp.A,f.B.derivative(q[:,1])*2/sp.A
    DXX,DYY=f.B.derivative(q[:,0],der=2)*(2/sp.A)**2,f.B.derivative(q[:,1],der=2)*(2/sp.A)**2
    pp=f.P[k]; vv=f.V[k]
    pz=np.einsum('qi,qj,qij->q',DX,Y,pp); pr=np.einsum('qi,qj,qij->q',X,DY,pp)
    lap=np.einsum('qi,qj,qcij->qc',DXX,Y,vv)+np.einsum('qi,qj,qcij->qc',X,DYY,vv)
    vr=np.einsum('qi,qj,qcij->qc',X,DY,vv)
    uv=f.wall(mu); lap+=vr/(sp.A*st[:,None]);lap[:,1]-=uv[:,1]/(sp.A*st)**2
    adv=uv[:,0,None]*uv[:,[3,5]]+uv[:,1,None]*uv[:,[4,6]]
    pg=np.c_[pz,pr]
    return uv,pg,lap,adv


def modes(a,m,w,nn=12):
 return np.array([np.average(a*np.sqrt(2*n+1)*sp.Legendre.basis(n)(m),weights=w) for n in range(nn+1)])


def shear_div_modes(tau,m,w,nn=12):
 return np.array([-np.average(tau*(-np.sqrt(2*n+1)*np.sqrt(1-m*m)*sp.Legendre.basis(n).deriv()(m)),weights=w)/sp.A for n in range(nn+1)])


def compact_wall(fp):
 ff=sp.Field(fp)
 uv,pg,lap,adv=wall_derivs(ff,m)
 tau=sp.wall_values(uv,m,ww)[0][:,3]
 pn=(pg*np.c_[m,st]).sum(1)
 a=modes(pn,m,ww);b=shear_div_modes(tau,m,ww)
 res=adv+pg-sp.NU*lap
 return {'time':ff.time,'step':ff.step,'pn_modes':a.tolist(),'shear_div_modes':b.tolist(),'compat_0_12':float(np.linalg.norm(a+b)),'pn_rms':float(np.sqrt(np.average(pn**2,weights=ww))), 'spatial_NS_residual_vector_rms':float(np.sqrt(np.average((res**2).sum(1),weights=ww)))}


def wall_balance(f,c):
    uv,pg,lap,adv=wall_derivs(f,m)
    tau=sp.wall_values(uv,m,ww)[0][:,3]
    pn=(pg*np.c_[m,st]).sum(1)
    pnm=modes(pn,m,ww)
    tdm=shear_div_modes(tau,m,ww)
    Lp=sp.lamb(m,st,c,True)[:,2]
    Lt=sp.lamb_wall(m,c,ww)[0][:,1]
    # exact normal pressure derivative
    dpn=np.zeros_like(m)
    for n,(P,F) in enumerate(c.reshape(-1,2),1):
      coef=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
      dpn+=(n*P-(n+1)*coef)*np.sqrt((2*n+1)/(4*np.pi))*sp.Legendre.basis(n)(m)*sp.NU**2/sp.A**3
    lpn=modes(dpn,m,ww); ltd=shear_div_modes(Lt,m,ww)
    res=adv+pg-sp.NU*lap
    return pnm,tdm,lpn,ltd,np.sqrt(np.average(res**2,weights=ww,axis=0)), np.sqrt(np.average(pn**2,weights=ww))


def stream_terms(n,P,F):
 return [(n+3,P/(2*(2*n+3)*(n+1))),
         (-n,P*(2*n+1)/(4*(2*n+3)*(n+1))+F*(2*n-1)/(2*(n+1))),
         (2-n,-P/(4*(n+1))-F*(2*n+1)/(2*(n+1))),
         (n+1,F/(n+1))]


def falling(k,d):
 return np.prod([k-i for i in range(d)],dtype=float) if d else 1.


def fd(terms,s,d=0):
 return sum(c*falling(k,d)*s**(k-d) for k,c in terms)


def stream_extension(zz,rr,c,s0,degree=3,start_offset=3):
 ss=np.hypot(zz,rr); ans=np.zeros((len(ss),2))
 m0=ss>1e-12
 s=ss[m0];mu0=zz[m0]/s;st0=rr[m0]/s
 ur=np.zeros_like(s);ut=ur.copy()
 for n,(P,F) in enumerate(c.reshape(-1,2),1):
  terms=stream_terms(n,P,F)
  powers=np.arange(n+start_offset,n+start_offset+2*(degree+1),2)
  mat=np.array([[falling(k,dd) for k in powers] for dd in range(degree+1)])
  rhs=np.array([s0**dd*fd(terms,s0,dd) for dd in range(degree+1)])
  coeff=np.linalg.solve(mat,rhs)
  m=s<s0
  fval=np.empty_like(s); fp=np.empty_like(s)
  fval[~m]=fd(terms,s[~m]);fp[~m]=fd(terms,s[~m],1)
  fval[m]=sum(b0*(s[m]/s0)**k for k,b0 in zip(powers,coeff))
  fp[m]=sum(b0*k*(s[m]/s0)**(k-1)/s0 for k,b0 in zip(powers,coeff))
  pol=sp.Legendre.basis(n);norm=np.sqrt((2*n+1)/(4*np.pi))
  ur+=sp.NU/sp.A*n*(n+1)*fval/s**2*norm*pol(mu0)
  ut+=sp.NU/sp.A*fp/s*(-norm*st0*pol.deriv()(mu0))
 ans[m0]=np.c_[ur*mu0-ut*st0,ur*st0+ut*mu0]
 return ans


def shell_operator(q,order=16):
 xg,wg=np.polynomial.legendre.leggauss(order)
 t=np.sqrt(1-1/q**2); edges=(-1,-1/q,-t,0,t,1/q,1)
 rule=np.vstack([np.c_[.5*(aa+bb)+.5*(bb-aa)*xg,.5*(bb-aa)*wg] for aa,bb in zip(edges[:-1],edges[1:])])
 mm,ww0=rule.T; sh=q*np.c_[mm,np.sqrt(1-mm*mm)]
 _,ek0=f.tree.query(sh*sp.A)
 WW=np.zeros((len(mm),len(xy)))
 for k in np.unique(ek0):
    sel=ek0==k
    zz=f.center[k,0]/sp.A+z[:9]+.5
    rr=f.center[k,1]/sp.A+y-.5 if abs(f.center[k,1]/sp.A-.5)<1e-8 else f.center[k,1]/sp.A+f.x/2
    zz2,rr2=np.meshgrid(zz,rr,indexing='ij')
    dd,jj=cKDTree(xy).query(np.c_[zz2.ravel(),rr2.ravel()])
    ww1=np.einsum("qi,qj->qij",sp.weights(zz,sh[sel,0]),sp.weights(rr,sh[sel,1])).reshape(sel.sum(),-1)
    for j in np.where(dd<1e-8)[0]:
        WW[sel,jj[j]]+=ww1[:,j]
 return mm,ww0,sh,ek0,WW


def met(u0):
 v0=sp.rotate(M0@u0,m)
 def divr(M,DZ,DR,rr,w):
  dv=(DZ@u0[:,0]+DR@u0[:,1]+M@u0[:,1]/rr)/sp.A
  return float(np.sqrt(np.average(dv*dv,weights=w)))
 return [sp.wrms(v0[:,0],ww),sp.wrms(v0[:,1],ww),
         divr(M0,DZ0,DR0,st,ww),divr(ME,DEZ,DER,qr,qw),divr(MI,DIZ,DIR,rint,wint),float(np.max(np.linalg.norm(u0,axis=1)))]

def main():
    global m,ww,st,f,z,y,xy,M0,DZ0,DR0,ME,DEZ,DER,qr,qw,MI,DIZ,DIR,rint,wint
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--baseline",type=Path,required=True,help="9R root directory")
    parser.add_argument("--out",type=Path,required=True,help="new output directory")
    parser.add_argument("--field",action="append",default=[],help="optional label=absolute-or-relative-field-path")
    args=parser.parse_args()
    if args.out.exists():
        raise SystemExit("output directory exists; choose a new name")
    d,manifest,bfpath,com=v.verify_base(args.baseline)
    sp.ACTIVE_HN=5
    h,raw,com,steps,rec=sp.coefficient_history(d)
    m,ww=sp.gauss_wall();st=np.sqrt(1-m*m)
    f=sp.Field(d/"set0.f00004")
    f4=sp.Field(d/"set0.f00002")
    z,y=sp.nodes(8); Z,R=np.meshgrid(z,y,indexing="ij");xy=np.c_[Z.ravel(),R.ravel()]
    rows=np.vstack([np.loadtxt(ff,ndmin=2) for ff in sorted(d.glob("sn_nodes_FINAL_r*_t040000.dat")) if ff.stat().st_size>200])
    sp.req(rows.shape==(162,22),"missing or unexpected native node dumps")
    dist,ii=cKDTree(xy).query(rows[:,4:6]/sp.A)
    sp.req(dist.max()<1e-9,"native node coordinate mismatch")
    masks=np.zeros((len(xy),2),int)
    for k,rr in zip(ii,rows):
        masks[k]=np.maximum(masks[k],rr[10:12].astype(int))
    inside=masks[:,0]>0;cage=masks[:,1]>0
    ss=np.hypot(*xy.T)
    sp.req(inside.sum()==96 and cage.sum()==23,"unexpected 9R mask geometry")
    G=v.parse_map((d/"set.usr").read_text(),8).reshape(-1,2,10)
    E=np.zeros_like(G)
    ext=ss>1-1e-12
    for k,c in enumerate(np.eye(10)):E[ext,:,k]=sp.lamb(*xy[ext].T,c)
    cc=com[-1]
    s0=v.read_s0(d)
    audit={"scope":"read-only, no new CFD; wall identity is necessary for exact fixed no-slip/solenoidal flow; spatial residual omits temporal derivative; all modal norms are truncated n=0..12",
           "input_manifest_count":len(manifest),"binary_sha256":{str(k):v.BINARY[k] for k in v.BINARY},
           "source_sha256":{"set.usr":sp.sha(d/"set.usr"),"plan4.f":sp.sha(d/"ACTIVE_CORE_BK/core/plan4.f")},
           "unique_nodes":{"inside":int(inside.sum()),"velocity_cage":int(cage.sum()),"free":int((~(inside|cage)).sum())},
           "coefficient_recurrence":rec,"wall":{},"shell_sensitivity":{}}
    # Actual normal pressure gradient and wall-momentum compatibility.
    fields={"9R_t0p4":d/"set0.f00002","9R_t0p8":d/"set0.f00004"}
    for spec in args.field:
        label,path=spec.split("=",1)
        sp.req(label not in fields,"duplicate field label")
        fields[label]=Path(path)
    for label,path in fields.items():
        ff=sp.Field(path)
        sp.req(ff.affine,"not the expected affine uniform sphere mesh")
        row=compact_wall(path)
        uv,pg,lap,adv=wall_derivs(ff,m);nv=np.c_[m,st]
        row["mean_normal_terms"]={name:float(np.average((a*nv).sum(1),weights=ww)) for name,a in
            [("grad_p",pg),("nu_laplacian_u",sp.NU*lap),("convection",adv),("spatial_residual",pg-sp.NU*lap+adv)]}
        audit["wall"][label]=row
    # Same-time BF wall pressure derivative estimated from stored exterior radial shells.
    with np.load(bfpath) as bf:
        grid,data,mbf,wbf,wallbf=[bf[k] for k in ("grid","data","mu","w","wall")]
    g=grid[grid[:,3]==1];pbf=data[grid[:,3]==1,2].reshape(24,128)
    radii=np.hypot(g[:,0],g[:,1]).reshape(24,128)[:,0]
    mubf=(g[:,0]/np.hypot(g[:,0],g[:,1])).reshape(24,128)[0]
    _,w128=np.polynomial.legendre.leggauss(128)
    sd=shear_div_modes(sp.wall_values(wallbf,mbf,wbf)[0][:,3],mbf,wbf)
    audit["BF_one_sided_gradient_fits"]=[]
    for k,deg in [(4,2),(6,3),(8,3),(12,4)]:
        C=np.polynomial.polynomial.polyfit(radii[:k]-1,pbf[:k],deg)
        pm=modes(C[1]/sp.A,mubf,w128)
        audit["BF_one_sided_gradient_fits"].append({"shell_count":k,"degree":deg,"pn_modes":pm.tolist(),
            "compat_0_12":float(np.linalg.norm(pm+sd))})
    for q in (1.12,1.14,1.20):
        mu,w,sh,ek,W=shell_operator(q)
        row={"cut_element_fraction":float(w[np.isin(f.ids[ek],[72,73])].sum()/2),"element_ids":np.unique(f.ids[ek]).tolist()}
        for label,mask in (("interior",inside),("velocity_cage",cage)):
            L=np.sum(abs(W[:,mask]),axis=1)
            row[label]={"rms_absolute_basis_sum":float(np.sqrt(w@L**2/2)),"maximum_absolute_basis_sum":float(L.max()),
                        "angular_coverage":float(w[L>1e-10].sum()/2)}
        audit["shell_sensitivity"][str(q)]=row
        if q==1.14:
            vals=f.affine_sample(sh)
            err=float(np.linalg.norm(sp.raw_from_rule(mu,w,*vals[:,:3].T)-raw[-1])/np.linalg.norm(raw[-1]))
            sp.req(err<1e-9,"native extraction replay mismatch")
            audit["extraction_replay_relative"]=err
            # Direct velocity/pressure feed-through with frozen free nodes.
            # Pressure mean fixed at graph inner cage, using native axisymmetric quadrature.
            I=inside.reshape(17,9);cross=np.zeros_like(I)
            cross[:-1,:]|=I[:-1,:]!=I[1:,:];cross[1:,:]|=I[:-1,:]!=I[1:,:]
            cross[:,:-1]|=I[:,:-1]!=I[:,1:];cross[:,1:]|=I[:,:-1]!=I[:,1:]
            pc=(cross&I).ravel()
            sp.req(abs(ss[pc].min()-s0)<1e-10,"pressure cage geometry mismatch")
            gx,gw=np.polynomial.legendre.leggauss(32)
            wy=sp.weights(y,(gx+1)/2).T@(gw*(gx+1)/4)
            wz0=sp.weights(z[:9],(gx-1)/2).T@(gw/2)
            wz=np.r_[wz0[:-1],wz0[-1]+wz0[0],wz0[1:]]
            mass=(wz[:,None]*wy).ravel()
            Pmat=np.column_stack([v.core_pressure(*xy.T,c,s0) for c in np.eye(10)])
            Panch=Pmat-np.average(Pmat[pc],axis=0,weights=mass[pc])
            def Kpart(vel,pressure):
                return np.column_stack([sp.raw_from_rule(mu,w,vel[:,0,i],vel[:,1,i],pressure[:,i]) for i in range(10)])
            zero=np.zeros((len(mu),10));zv=np.zeros((len(mu),2,10))
            KI=Kpart(np.einsum('ij,jkl->ikl',W[:,inside],G[inside]),zero)
            KC=Kpart(np.einsum('ij,jkl->ikl',W[:,cage],E[cage]),zero)
            KP=Kpart(zv,W[:,inside]@Panch[inside])
            audit["direct_feedback"]={"scope":"frozen free nodes; fixed pressure-cage mean; not full coupled Jacobian"}
            for name,K in (("interior_velocity",KI),("cage_velocity",KC),("pressure",KP),("sum",KI+KC+KP)):
                audit["direct_feedback"][name]={"norm2":float(np.linalg.norm(K,2)),
                   "spectral_radius":float(max(abs(np.linalg.eigvals(K)))),"relative_response_on_committed_c":float(np.linalg.norm(K@cc)/np.linalg.norm(cc))}
    # Pressure gradient decomposition: use the same gauge for interior and exterior contributions.
    M0,DZ0,DR0=sq.matrices(z,y,m,st)
    Dn=(m[:,None]*DZ0+st[:,None]*DR0)/sp.A
    modelp=v.core_pressure(*xy.T,cc,s0)
    actualp=f.affine_sample(xy)[:,2]
    diff=actualp-modelp;diff-=np.average(diff[inside],weights=mass[inside])
    a,b,al,bl,_,_=wall_balance(f,cc)
    mp=modes(Dn@modelp,m,ww);ep=modes(Dn@(diff*~inside),m,ww);ip=modes(Dn@(diff*inside),m,ww)
    close=float(np.max(abs(a-mp-ep-ip)))
    sp.req(close<1e-7,"pressure gradient decomposition closure")
    jump=[]
    for n,(P,F) in enumerate(cc.reshape(-1,2),1):
        coef=-.5*n*(2*n-1)/(n+1)*P-n*(2*n-1)*(2*n+1)/(n+1)*F
        jump.append(-(2*n+1)*coef*s0**(-n-2)*sp.NU**2/sp.A**3/np.sqrt(4*np.pi))
    audit["pressure_gradient_decomposition"]={"actual_modes":a.tolist(),"exact_Lamb_modes":al.tolist(),
        "Lamb_compatibility_0_12":float(np.linalg.norm(al+bl)),"target_polynomial_modes":mp.tolist(),
        "interior_discrepancy_modes":ip.tolist(),"exterior_discrepancy_modes":ep.tolist(),"closure":close,
        "core_derivative_jump_modes":jump,"core_derivative_jump_RMS":float(np.linalg.norm(jump)),
        "scope":"pressure gauge matched by interior mean; exterior includes all pressure-free nodes; modes n=0..12"}
    # Physical solid-volume divergence in actual polynomial and frozen target.
    xr,wr=np.polynomial.legendre.leggauss(32);xm,wm=np.polynomial.legendre.leggauss(96)
    s,m0=np.meshgrid((xr+1)/2,xm,indexing='ij')
    zint=(s*m0).ravel();rint=(s*np.sqrt(1-m0*m0)).ravel()
    wint=(wr[:,None]*wm[None,:]*s**2).ravel()
    MI,DIZ,DIR=sq.matrices(z,y,zint,rint)
    qz,qr,qw=sq.exterior_rule()
    ME,DEZ,DER=sq.matrices(z,y,qz,qr)
    dact=sp.divergence(f.affine_sample(np.c_[zint,rint]),rint)
    audit["actual_solid_volume_divergence_RMS"]=float(np.sqrt(np.average(dact*dact,weights=wint)))
    # Same frozen exterior Lamb nodes. Diagnostic only, not new CFD.
    names=("Un_RMS","Ut_RMS","wall_div_RMS","exterior_cut_div_RMS","solid_div_RMS","max_nodal_speed")
    metrics=lambda u:dict(zip(names,met(u)))
    audit["frozen_model"]={"original":metrics((E+G)@cc),"smooth_streamfunction":{},"interior_div_LS":{}}
    for match in (1.,s0,.85):
        for deg in (2,3):
            ev=stream_extension(*xy.T,cc,match,deg)
            sp.req(np.max(abs(ev[ext]-sp.lamb(*xy[ext].T,cc)))<1e-10,"streamfunction exterior changed")
            audit["frozen_model"]["smooth_streamfunction"][f"s={match:.12g}_match_f0_to_f{deg}"]=metrics(ev)
    # Recreate current 9R LS exactly; add only dimensionless volume-weighted interior div.
    support=(ss>=sp.CUT)&(ss<1-1e-12)
    ids=[np.flatnonzero(support&((xy[:,1]>1e-12)|(k==0))) for k in range(2)]
    nc=10;reg,eta=sp.LAM
    q2,w2=sp.grid(256);W2=np.sqrt(w2/2)
    Mt=sp.trace_matrix(z,y,q2);Dt=sp.radial_trace_matrix(z,y,q2)
    exact=np.stack([sp.lamb_radial(q2,c) for c in np.eye(nc)],axis=-1)
    blocks=[];rhs=[]
    for k,i in enumerate(ids):
        blocks.append(np.vstack([Mt[:,i]*W2[:,None],eta*Dt[:,i]*W2[:,None],reg*np.eye(len(i))]))
        rhs.append(np.vstack([-(Mt@E[:,k,:])*W2[:,None],eta*(exact[:,k,:]-Dt@E[:,k,:])*W2[:,None],np.zeros((len(i),nc))]))
    B0=block_diag(*blocks);b0=np.vstack(rhs)
    Rop=DER+ME/qr[:,None]
    B0=np.vstack([B0,eta*np.sqrt(qw)[:,None]*np.hstack([DEZ[:,ids[0]],Rop[:,ids[1]]])])
    b0=np.vstack([b0,-eta*np.sqrt(qw)[:,None]*(DEZ@E[:,0,:]+Rop@E[:,1,:])])
    Ri=DIR+MI/rint[:,None];Wi=np.sqrt(wint/wint.sum())
    Di=Wi[:,None]*np.hstack([DIZ[:,ids[0]],Ri[:,ids[1]]])
    bi=-Wi[:,None]*(DIZ@E[:,0,:]+Ri@E[:,1,:])
    for etaI in (0.,.0003,.001,.003,.01,.03,.1):
        sol=np.linalg.lstsq(np.vstack([B0,etaI*Di]),np.vstack([b0,etaI*bi]),rcond=None)[0]
        Gi=np.zeros_like(G)
        for k,i in enumerate(ids):Gi[i,k,:]=sol[sum(len(j) for j in ids[:k]):sum(len(j) for j in ids[:k+1])]
        err=float(np.max(abs(Gi-G)))
        if etaI==0:sp.req(err<1e-9,"original archived ghost map not reproduced")
        audit["frozen_model"]["interior_div_LS"][str(etaI)]={**metrics((E+Gi)@cc),"map_max_difference":err}
    # Radial pressure mean for reference (difference from first shell avoids gauge ambiguity).
    ms,ws=np.polynomial.legendre.leggauss(256);sph=np.c_[ms,np.sqrt(1-ms*ms)]
    radii_all=np.r_[np.linspace(.85,1,16),1.00133449,1.01,1.02,1.04,1.08,1.14,1.2,1.3]
    means=np.array([np.average(f4.affine_sample(rad*sph)[:,2],weights=ws) for rad in radii_all])
    pmeans=np.average(pbf,axis=1,weights=w128)
    audit["pressure_radial_mean"]={"9R_radius_a":radii_all.tolist(),"9R_mean_minus_wall_Pa":(means-means[15]).tolist(),
       "BF_radius_a":radii.tolist(),"BF_mean_minus_first_shell_Pa":(pmeans-pmeans[0]).tolist()}
    args.out.mkdir(parents=True,exist_ok=False)
    dest=args.out/"rootcause_audit.json"
    dest.write_text(json.dumps(audit,indent=2,allow_nan=False)+"\n")
    print(dest)

if __name__=="__main__":
    main()
