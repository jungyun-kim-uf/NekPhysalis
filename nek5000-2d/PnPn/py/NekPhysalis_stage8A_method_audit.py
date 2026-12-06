#!/usr/bin/env python3
"""Read-only Stage 8A gate: D72 patch BDF2 sensitivity and original N13 ring audit.
No CFD advancement, no source or case modification. Requires NumPy.
"""
import argparse, json, tarfile, io, re, hashlib
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, Legendre
A=.005
def lamb(zr,c,a,nu,rho):
    z,r=np.moveaxis(np.asarray(zr),-1,0)
    s=np.hypot(z,r)/a
    if np.any(s<=1e-12): raise ValueError("singular Lamb continuation")
    x=z/(a*s); st=r/(a*s)
    un=np.zeros_like(s); ut=un.copy(); p=un.copy()
    for n,(P,F) in enumerate(c,1):
        L=Legendre.basis(n); norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(x); dY=-norm*st*L.deriv()(x)
        A=n*(n+3)/(2*(2*n+3))*s**(n+1)
        B=.25*n*(n-2)*s**(-n)
        C=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        H=n*(n+1)*s**(n-1)
        I=.5*n*(n-2)*(2*n+1)*s**(-n)
        K=-.5*n*n*(2*n-1)*s**(-n-2)
        pr=A/(n+3)-C/n; fr=H/(n+1)-K/n
        pt=(A+C)/(n*(n+1)); ft=(H+K)/(n*(n+1))
        if n==2:
            pr-=.25*n*s**(-n); fr-=.5*n*(2*n+1)*s**(-n)
        else:
            pr+=B/(2-n); fr+=I/(2-n)
            pt+=B/(n*(n+1)); ft+=I/(n*(n+1))
        un+=nu/a*(pr*P+fr*F)*Y
        ut+=nu/a*(pt*P+ft*F)*dY
        p+=rho*nu**2/a**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P-n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    return np.stack([un*x-ut*st,un*st+ut*x,p],axis=-1)

def patch_quadrature(nodes,order=24):
    lo=nodes.min(0);hi=nodes.max(0)
    zl,rl=lo;zh,rh=hi;q,w=leggauss(order);cuts=[zl,zh]
    for rad in (1.,1.05,1.8):
        for r in (rl,rh):
            if r<=rad:
                for z in (-np.sqrt(rad*rad-r*r),np.sqrt(rad*rad-r*r)):
                    if zl<z<zh:cuts.append(z)
    cuts=sorted(set(cuts));pts=[];ws=[]
    for l,h in zip(cuts[:-1],cuts[1:]):
        for z,wz in zip((l+h)/2+(h-l)/2*q,w*(h-l)/2):
            r0=max(rl,np.sqrt(max(0.,1-z*z)))
            if r0>=rh:continue
            rb=[r0,rh]
            for rad in (1.05,1.8):
                rr=np.sqrt(max(0.,rad*rad-z*z))
                if r0<rr<rh:rb.append(rr)
            rb.sort()
            for l2,h2 in zip(rb[:-1],rb[1:]):
                r=(l2+h2)/2+(h2-l2)/2*q
                pts.extend(np.column_stack([np.full(order,z),r]))
                ws.extend(wz*w*(h2-l2)/2*r)
    x=np.asarray(pts);w=np.asarray(ws)
    return x,w

def manufactured_nodes(nodes):
    z,r=nodes.T;s=np.exp(-(z*z+r*r)/36.)
    return np.column_stack([.03*s*(1+.15*np.sin(z))+.005*np.cos(z/20.),
                            .01*r*s+.003*np.sin(r/10.)*np.cos(z/20.)])

def basis_gradient(x,nodes,n,lo=None,hi=None):
    nodes=np.asarray(nodes);x=np.asarray(x)
    lo=nodes.min(0) if lo is None else np.asarray(lo)
    hi=nodes.max(0) if hi is None else np.asarray(hi)
    q=2*(x-lo)/(hi-lo)-1
    p=2*(nodes-lo)/(hi-lo)-1
    ix=np.linalg.inv(legvander(p[:n,0],n-1))
    iy=np.linalg.inv(legvander(p[::n,1],n-1))
    bx=legvander(q[:,0],n-1)@ix
    by=legvander(q[:,1],n-1)@iy
    dx=np.column_stack([Legendre.basis(k).deriv()(q[:,0]) for k in range(n)])@ix
    dy=np.column_stack([Legendre.basis(k).deriv()(q[:,1]) for k in range(n)])@iy
    def tens(a,b):return np.einsum('ni,nj->nij',a,b).reshape(len(x),n*n)
    return tens(by,bx),tens(by,dx)*2/(hi[0]-lo[0]),tens(dy,bx)*2/(hi[1]-lo[1])

def gamma_and_gradient(x):
    r=np.linalg.norm(x,axis=1);g=r*r-1
    t=np.clip((r-1.05)/.75,0,1)
    b=t**3*(10-15*t+6*t*t)
    db=30*t*t*(1-t)**2/.75
    grad=2*(1-b)[:,None]*x+(1-g)[:,None]*db[:,None]*x/np.maximum(r,1e-30)[:,None]
    return (1-b)*g+b,grad

def correction_and_gradient(x,nodes,c):
    B,Dz,Dr=basis_gradient(x,nodes,7)
    g,dg=gamma_and_gradient(x)
    v=B@c
    u=g[:,None]*v
    grad=np.stack((g[:,None]*(Dz@c)+dg[:,0,None]*v,
                   g[:,None]*(Dr@c)+dg[:,1,None]*v),axis=2)
    return u,grad

def dump(obj, path):
    p=Path(path)
    with p.open('x') as f:
        json.dump(obj,f,indent=2,allow_nan=False)
    print(p)

def qr(args):
    with tarfile.open(args.archive,'r:*') as outer:
        candidates=[m for m in outer.getmembers() if m.isfile() and m.name.endswith('D72_RESULTS.tar.gz')]
        if len(candidates)!=1: raise ValueError('expected exactly one D72 inner archive')
        with tarfile.open(fileobj=io.BytesIO(outer.extractfile(candidates[0]).read())) as t:
            def read(name):
                matches=[m for m in t.getmembers() if m.isfile() and m.name.rsplit('/',1)[-1]==name]
                if len(matches)!=1: raise ValueError('missing/duplicate '+name)
                return t.extractfile(matches[0]).read()
            audit=json.loads(read('gs_qr_audit.json'))
            if not audit['diagnostic_pass']: raise ValueError('D72 did not pass')
            meta=json.loads(read('global_expected.json'))['elements']
            raw=b'\n'.join(read(f'gs_field_1_r{i:05d}.dat') for i in range(8))
    d=np.loadtxt(io.BytesIO(raw))
    if d.shape!=(392,4) or not np.isfinite(d).all() or len(set(map(tuple,d[:,:2])))!=392:
        raise ValueError('invalid field dump')
    if set(map(int,d[:,0]))!=set(map(int,meta)): raise ValueError('invalid elements')
    reports={}
    for order in (24,32,48):
        sums=np.zeros(6)
        max_cancel=0.
        for k,e in meta.items():
            nodes=np.asarray(e['nodes'])
            rows=d[d[:,0]==int(k)]; rows=rows[np.argsort(rows[:,1])]
            if not np.array_equal(rows[:,1],np.arange(1,50)): raise ValueError('invalid DOF IDs')
            c=rows[:,2:]; ref=manufactured_nodes(nodes); err=c-ref
            x,w=patch_quadrature(nodes,order)
            u,g=correction_and_gradient(x,nodes,ref)
            du,dg=correction_and_gradient(x,nodes,err)
            us,gs=correction_and_gradient(x,nodes,c)
            # Advective difference for correction field only, not total Lamb+correction.
            adv=np.einsum('nij,nj->ni',g,u)/A
            da=(np.einsum('nij,nj->ni',g,du)+np.einsum('nij,nj->ni',dg,u)+np.einsum('nij,nj->ni',dg,du))/A
            sq=lambda v: np.sum(w*np.sum(v*v,axis=1))
            sums+= [w.sum(),sq(u),sq(du),sq(adv),sq(da),sq((us-u)-du)]
            max_cancel=max(max_cancel,float(np.max(abs((us-u)-du))))
        vol,uref,ue,ar,ae,ce=sums
        rms=float(np.sqrt(ue/vol))
        reports[str(order)]={'physical_patch_velocity_relative':float(np.sqrt(ue/uref)),
          'patch_velocity_error_rms_m_s':rms,
          'BDF2_coherent_error_derivative_rms_m_s2':0.,
          'BDF2_alternating_error_derivative_rms_m_s2':4*rms/args.dt,
          'BDF2_independent_worst_case_same_norm_bound_m_s2':4*rms/args.dt,
          'correction_only_advection_relative_error':float(np.sqrt(ae/ar)),
          'correction_only_advection_error_rms_m_s2':float(np.sqrt(ae/vol)),
          'subtraction_vs_direct_error_rms_m_s':float(np.sqrt(ce/vol)),
          'subtraction_vs_direct_error_max_m_s':max_cancel}
    dump({'scope':'synthetic BDF2 perturbation using measured D72 mixed error; no actual time history, no total-flow convection, no CFD gate',
          'dt':args.dt,'archive_sha256':hashlib.sha256(Path(args.archive).read_bytes()).hexdigest(),
          'quadrature':reports,'ready_for_time_stepping':False},args.out)

def original(args):
    case=Path(args.case)
    files=sorted(case.rglob('stage38_rings_r*_t*.dat'))
    if not files: raise ValueError('no stage38 ring files found; point to one N13 case')
    groups={}
    for f in files:
        # Read only requested timestep files, and also verify each row step.
        m=re.search(r'_t(\d+)\.dat$',f.name)
        if not m or int(m.group(1))!=args.step: continue
        for line in f.read_text().splitlines():
            if not line.strip() or line.lstrip().startswith(('#','!')): continue
            row=np.array(line.replace('D','E').replace('d','e').split(),float)
            if row.size!=20 or not np.isfinite(row).all(): raise ValueError(f'bad row in {f}')
            if row[2]!=args.step: raise ValueError('step mismatch')
            key=(int(row[0]),int(row[1]))
            if key in groups: raise ValueError(f'duplicate ring/theta {key}; select single dump/case')
            groups[key]=row
    if not groups: raise ValueError('requested step absent')
    d=np.array(list(groups.values()))
    if np.ptp(d[:,3])>1e-10: raise ValueError('mixed time')
    rings=[]
    for rid in sorted(set(d[:,0])):
        r=d[d[:,0]==rid]; r=r[r[:,6]>0]
        if len(r)<4: raise ValueError('insufficient positive quadrature rows')
        r=r[np.argsort(r[:,5])]
        mu,w=leggauss(len(r))
        if max(np.max(abs(r[:,5]-mu)),np.max(abs(r[:,6]-w)))>1e-8:
            raise ValueError('ring not complete unnormalized Gauss-Legendre rule')
        if np.ptp(r[:,4])>1e-9: raise ValueError('mixed ring radii')
        rad=float(r[0,4]); n=np.c_[mu,np.sqrt(1-mu*mu)]; tangent=np.c_[-n[:,1],n[:,0]]
        if np.max(abs(r[:,7:9]-rad*n))>1e-8: raise ValueError('ring geometry mismatch')
        rms=lambda x:float(np.sqrt(np.sum(w*np.asarray(x)**2)/2))
        mean=lambda x:float(np.sum(w*x)/2)
        u=r[:,9:11]; L=r[:,12:14]; diff=u-L
        un=np.sum(u*n,axis=1); ln=np.sum(L*n,axis=1)
        ut=np.sum(u*tangent,axis=1); lt=np.sum(L*tangent,axis=1)
        pd=r[:,11]-r[:,14]; area=4*np.pi*(A*rad)**2
        grad=r[:,15:19].reshape(-1,2,2)
        stress=1e-4*(grad+grad.transpose(0,2,1))
        stress[:,0,0]-=r[:,11]; stress[:,1,1]-=r[:,11]
        traction=np.einsum('nij,nj->ni',stress,n)
        rc={str(int(c)):int(np.count_nonzero(r[:,19]==c)) for c in np.unique(r[:,19])}
        rings.append(dict(radius_a=rad,points=len(r),rc_counts=rc,
          sem_normal_rms=rms(un),lamb_normal_rms=rms(ln),
          sem_tangent_rms=rms(ut),lamb_tangent_rms=rms(lt),
          velocity_matching_vector_rms=float(np.sqrt(mean(np.sum(diff**2,axis=1)))),
          pressure_matching_gauge_free_rms=rms(pd-mean(pd)),
          sem_net_flux_m3_s=area*mean(un),lamb_net_flux_m3_s=area*mean(ln),
          normal_mismatch_absolute_flux_m3_s=area*mean(abs(un-ln)),
          sem_traction_axial_integral_N=area*mean(traction[:,0]),
          sem_tangential_shear_rms_Pa=rms(np.sum(traction*tangent,axis=1))))
    result={'scope':'N13 stored Stage38 ring comparison; no BF comparison or proof of physical leakage',
            'step':args.step,'time':float(d[0,3]),'rings':rings,
            'notes':['SEM traction assumes stored derivatives are dimensional per metre; verify source.',
                     'rc counts reported, not interpreted without source.',
                     'Off-wall traction integral is not particle drag. SEM wall trace is not Lamb physical wall.',
                     'No automatic choice of physical matching interface. No new CFD.']}
    if args.coeff:
        c=np.loadtxt(args.coeff)
        if c.shape!=(3,2) or not np.isfinite(c).all(): raise ValueError('expected n=1..3, P Phi, 3x2 table')
        matches=[]
        for rid in sorted(set(d[:,0])):
            r=d[(d[:,0]==rid)&(d[:,6]>0)]
            if np.min(r[:,4])<1-1e-8: continue
            L=lamb(A*r[:,7:9],c,A,1e-4,1.)
            w=r[:,6]/r[:,6].sum()
            diff=L[:,2]-r[:,14]
            matches.append((float(np.sqrt(np.sum(w*np.sum((L[:,:2]-r[:,12:14])**2,axis=1)))),
                            float(np.sqrt(np.sum(w*(diff-np.sum(w*diff))**2)))))
        if not matches or max(max(m) for m in matches)>1e-7:
            raise ValueError('coefficient phase/formula inconsistent with stored Lamb rings')
        mu,w=leggauss(384); normal=np.c_[mu,np.sqrt(1-mu*mu)]
        tangent=np.c_[-normal[:,1],normal[:,0]]
        area=4*np.pi*A*A
        forces=[]
        for dh in (1e-4,5e-5,2.5e-5):
            L=np.array([lamb(A*(1+i*dh)*normal,c,A,1e-4,1.) for i in range(5)])
            # Five-point forward derivative; wall tangential derivative vanishes for no-slip.
            dr=np.einsum('i,ijk->jk',np.array([-25,48,-36,16,-3])/12,L[:,:,:2])/(A*dh)
            shear=1e-4*np.sum(dr*tangent,axis=1)
            visc_normal=2e-4*np.sum(dr*normal,axis=1)
            axial_pressure=-L[0,:,2]*normal[:,0]
            axial_viscous=visc_normal*normal[:,0]+shear*tangent[:,0]
            fp=area*np.sum(w*axial_pressure)/2; fv=area*np.sum(w*axial_viscous)/2
            forces.append(dict(radial_step_a=dh,pressure_force_N=float(fp),viscous_force_N=float(fv),
                               total_force_N=float(fp+fv),Cd=float((fp+fv)/(.5*np.pi*A*A))))
        result['lamb_wall_force']={'scope':'stationary axisymmetric Lamb analytical field, outward particle normal; not BF validated',
                                  'ring_crosscheck_max_velocity_rms':max(m[0] for m in matches),
                                  'ring_crosscheck_max_gauge_free_pressure_rms':max(m[1] for m in matches),
                                  'radial_derivative_refinement':forces}
    dump(result,args.out)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    sub=p.add_subparsers(dest='mode',required=True)
    q=sub.add_parser('qr-history');q.add_argument('--archive',required=True);q.add_argument('--dt',type=float,default=2e-5);q.add_argument('--out',required=True);q.set_defaults(fn=qr)
    n=sub.add_parser('original');n.add_argument('--case',required=True);n.add_argument('--step',type=int,default=40000);n.add_argument('--out',required=True);n.add_argument('--coeff',help='optional same-phase 3x2 P Phi table');n.set_defaults(fn=original)
    a=p.parse_args()
    if a.mode=='qr-history' and (not np.isfinite(a.dt) or a.dt<=0):p.error('dt must be positive')
    a.fn(a)
if __name__=='__main__':main()
