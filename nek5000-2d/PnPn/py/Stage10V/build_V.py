#!/usr/bin/env python3
"""Construct a linear forced-Stokes transfer map on the verified native P8 geometry.
No BF field or force enters any runtime table."""
from pathlib import Path
import numpy as np
from scipy.interpolate import CubicSpline
from scipy.integrate import solve_ivp
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
import transport_U as u
from model_O import rule,extract
import json

NR=33
QE=16
Q=1.14
def transfer(radii, targets):
    nr=len(radii); nf=10*nr
    spline=CubicSpline(radii,np.eye(nr),axis=0)
    # All columns simultaneously: forced radial equations, linear in source.
    def rhs(x,y):
        a=y.reshape(5,4,nf); U,V,W,P=a.transpose(1,0,2)
        L=u.L[:,None]; b=spline(x)
        F=np.zeros((5,2,nf))
        for n in range(5):
            for j in range(2):
                F[n,j,2*n+j::10]=b
        return np.stack(((L*V-2*U)/x,W,
          F[:,1]+P/x-2*W/x+(L*V-2*U)/x**2,
          L*(W/x+(V-U)/x**2)-F[:,0]),axis=1).reshape(20,nf)
    s=np.zeros((20,nf)); prev=1.; out=[]
    # Integrate exactly to all requested radii and spline knots.
    stops=np.unique(np.r_[radii,targets])
    states={}
    for end in stops:
        if end>prev:
            nn=max(1,int(np.ceil((end-prev)/.00035))); h=(end-prev)/nn
            for j in range(nn):
                x=prev+j*h
                a=rhs(x,s);b=rhs(x+h/2,s+h*a/2)
                c=rhs(x+h/2,s+h*b/2);d=rhs(x+h,s+h*c)
                s+=h*(a+2*b+2*c+d)/6
        states[float(end)]=s.copy();prev=end
    return np.array([states[float(q)] for q in targets])
def sample_table(radii):
    rows=[]
    for k,q in enumerate(radii,1):
        m,w=rule(q,QE)
        y,d=u.basis(m); st=np.sqrt(1-m*m)
        for j in range(len(m)):
            rows.append([k,q*m[j]*sp.A,q*st[j]*sp.A,m[j],
                *(2*np.pi*w[j]*y[j]),*(2*np.pi*w[j]*d[j]/u.L)])
    return np.asarray(rows)
def cage_coords(src):
    rows=np.vstack([np.loadtxt(f,ndmin=2) for f in sorted(src.glob('sn_nodes_FINAL_r*_t040000.dat')) if f.stat().st_size>200])
    sp.req(rows.shape==(162,22),'native cage evidence shape')
    xy=rows[rows[:,11]==1,4:6]/sp.A
    xy=np.unique(np.round(xy,12),axis=0)
    sp.req(len(xy)==23 and np.min(np.linalg.norm(xy,axis=1))>=1-1e-10,'cage geometry')
    return xy
def project_actual(f,radii,qe):
    return np.array([u.projected_force(f,None,q,*rule(q,qe))[0] for q in radii])
def make(src,out):
    out.mkdir(parents=True,exist_ok=False)
    field=sp.Field(src/'set0.f00002')
    sp.req(field.affine and field.n==9 and abs(field.time-.4)<1e-10,'9R checkpoint')
    xy=cage_coords(src); r=np.maximum(1,np.linalg.norm(xy,axis=1))
    radii=np.linspace(1,Q,NR)
    M=transfer(radii,np.r_[Q,r])
    table=sample_table(radii)
    forces=project_actual(field,radii,QE)
    # Cage physical velocity maps (axial/radial), pressure particular identically
    # zero in all original interior pressure constraints by chosen extension.
    mu=xy[:,0]/r; st=xy[:,1]/r; Y,D=u.basis(np.clip(mu,-1,1))
    W=np.zeros((20+2*len(xy),NR*10));W[:20]=M[0]
    for i in range(len(xy)):
        s=M[i+1].reshape(5,4,-1)
        if r[i]<=1+1e-10: continue
        R=Y[i]@s[:,0];T=D[i]@s[:,1]
        W[20+2*i]=mu[i]*R-st[i]*T
        W[21+2*i]=st[i]*R+mu[i]*T
    # Independent solve_ivp checks all mapped states for actual forcing.
    spl=CubicSpline(radii,forces,axis=0)
    ref=solve_ivp(lambda x,y:u.ode(x,y,spl),(1,Q),np.zeros(20),
        rtol=2e-12,atol=2e-14,max_step=.0005,dense_output=True)
    y=W@forces.ravel()
    e=float(np.max(abs(M@forces.ravel()-ref.sol(np.r_[Q,r]).T)))
    fine=np.linspace(1,Q,65); fineforce=project_actual(field,fine,32)
    fine_sol=solve_ivp(lambda x,y:u.ode(x,y,CubicSpline(fine,fineforce,axis=0)),
        (1,Q),np.zeros(20),rtol=2e-12,atol=2e-14,max_step=.0005,dense_output=True)
    rel=float(np.linalg.norm(y[:20]-fine_sol.sol(Q))/np.linalg.norm(fine_sol.sol(Q)))
    # verify original scalar-product correction from actual archived sample
    m,w=rule(Q,QE); obs=field.affine_sample(Q*np.c_[m,np.sqrt(1-m*m)])
    corr=u.particular(m,y[:20].reshape(5,4))
    c0=extract(Q,m,w,obs[:,:3]); c1=extract(Q,m,w,obs[:,:3]-corr)
    # Full runtime table is generated only from verified 9R geometry and field.
    # Numeric columns use Fortran read(*,*) and sequential explicit index order.
    with (out/'vv_tables.dat').open('w') as f:
        f.write(f'{NR} {len(table)} {len(xy)} {len(W)}\n')
        for a in table:
            f.write(str(int(a[0]))+' '+' '.join(f'{v:.17e}' for v in a[1:])+'\n')
        for a in xy*sp.A: f.write(' '.join(f'{v:.17e}' for v in a)+'\n')
        for a in W: f.write(' '.join(f'{v:.17e}' for v in a)+'\n')
        f.write(' '.join(f'{v:.17e}' for v in forces.ravel())+'\n')
    np.savez(out/'vv_tables.npz',radial=radii, samples=table, cage=xy, mapping=W,frozen_force=forces,
             original_coeff=c0,corrected_coeff=c1)
    result={'scope':'actual 9R only; BF excluded from table generation',
      'source_field_sha256':sp.sha(field.path),'nrad':NR,'angular_QE':QE,
      'sample_count':len(table),'cage_unique':len(xy),'map_vs_independent_ode_max':e,
      'coarse_fine_state_relative':rel,'cage_particular_max_m_s':float(abs(y[20:]).max()),
      'shell_particular_velocity_max_m_s':float(abs(corr[:,:2]).max()),
      'shell_particular_pressure_max_Pa':float(abs(corr[:,2]).max()),
      'original_coeff':c0.tolist(),'corrected_coeff':c1.tolist(),
      'coeff_relative_change':float(np.linalg.norm(c1-c0)/np.linalg.norm(c0))}
    sp.req(e<1e-8 and rel<1e-3,'radial transfer map convergence gate')
    (out/'report.json').write_text(json.dumps(result,indent=2))
    return result
if __name__=='__main__':
    import argparse
    p=argparse.ArgumentParser();p.add_argument('--source',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    with threadpool_limits(limits=1):print(json.dumps(make(a.source,a.out),indent=2))
