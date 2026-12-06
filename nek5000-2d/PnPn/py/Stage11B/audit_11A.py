#!/usr/bin/env python3
"""Independent modal Cauchy-defect decomposition for Stage11A.
No PDE solve, no BF-driven correction. Signed contributions, not additive norms."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.integrate import solve_ivp
from threadpoolctl import threadpool_limits
from interface_11A import a,y,z,A,k,RI,Q,Lift,harmonics,norm,rms,poly,dump

def modal(sample,x,N,order=64,extraction_rule=False):
    if extraction_rule:m,w=a.sp.split_rule(32).T
    else:m,w=y.ring(x,order);w=w/x**2
    h=np.sqrt(1-m*m)
    v,dz,dr=sample(x*m,x*h)
    radial=m[:,None]*dz+h[:,None]*dr
    Y,D,_=harmonics(m,N);L=np.arange(1,N+1)*np.arange(2,N+2)
    U=2*np.pi*Y.T@(w*(m*v[:,0]+h*v[:,1]))
    V=2*np.pi*D.T@(w*(-h*v[:,0]+m*v[:,1]))/L
    W=2*np.pi*D.T@(w*(-h*radial[:,0]+m*radial[:,1]))/L
    P=2*np.pi*Y.T@(w*v[:,2])/k
    return np.r_[np.stack((U,V,W,P),axis=1).ravel(),np.average(v[:,2],weights=w)/k]

def extract(s,N):
    m,w=a.sp.split_rule(32).T;h=np.sqrt(1-m*m)
    Y,D,_=harmonics(m,N);U,V,W,P=s[:4*N].reshape(N,4).T
    ur=Y@U;ut=D@V;pr=k*(Y@P+s[-1])
    return a.sp.raw_from_rule(m,w,m*ur-h*ut,h*ur+m*ut,pr)

def analyze(folder,bf,out):
    folder=Path(folder);report=json.loads((folder/'report.json').read_text());P=a.Patch();N=report['modes']
    last=list(report['cases'])[-1]
    # independently recompute wall traction with original validated wall convention
    # particular wall state has zero value and radial derivative.
    with np.load(bf) as b:
        mu,w,wall=b['mu'],b['w'],b['wall'];rw,_=a.sp.wall_values(wall,mu,w/w.sum())
        for name,info in report['cases'].items():
            d=np.asarray(info['inner_coeff']);lw,_=a.sp.lamb_wall(mu,d,w/w.sum())
            # use exact analytic derivatives as primary; sp.lamb_wall finite difference as crosscheck.
            v,dz,dr=a.exact(mu,np.sqrt(1-mu*mu),d)
            h=np.sqrt(1-mu*mu);sh=dr[:,0]+dz[:,1]
            pp=v[:,2]-np.average(v[:,2],weights=w)
            tz=k*(2*mu*dz[:,0]+h*sh)-mu*pp
            tr=k*(mu*sh+2*h*dr[:,1])-h*pp
            tn=mu*tz+h*tr;tt=-h*tz+mu*tr
            info['wall_traction_BF_relative']=float(np.sqrt(np.average((tn-rw[:,4])**2+(tt-rw[:,3])**2,weights=w)/np.average(rw[:,3]**2+rw[:,4]**2,weights=w)))
            info['wall_traction_independent_replay_max_Pa']=float(np.max(abs(np.c_[pp,tt,tn]-lw)))
    with np.load(folder/(last+'.npz')) as b:
        c=b['outer_coeff'];d=b['inner_coeff'];u=b['residual_u'];p=b['residual_p'];n=P.n
        lift=Lift(b['ri'],b['ro'],b['fi'],b['fo'],N)
        def outer(zz,rr):
            return tuple(v+t for v,t in zip(P.sample(np.c_[u[:n],u[n:],p],zz,rr),a.exact(zz,rr,c)))
        def inner(zz,rr):
            return tuple(v+t for v,t in zip(a.exact(zz,rr,d),lift.eval(zz,rr)))
        si=modal(inner,RI,N);so=modal(outer,RI,N);sq=modal(outer,Q,N,extraction_rule=True)
        sq_high=modal(outer,Q,N)
        def advance(s):
            sol=solve_ivp(lambda x,state:lift.rhs(x,state,lift.spl[1](x)),(RI,Q),s,
                         rtol=1e-11,atol=1e-13,max_step=.001)
            if not sol.success:raise RuntimeError(sol.message)
            return sol.y[:,-1]
        pi=advance(si);po=advance(so)
        ci,co,cq=map(lambda s:extract(s,N),(pi,po,sq))
        m,w=a.sp.split_rule(32).T;h=np.sqrt(1-m*m)
        vp=lift.eval(Q*m,Q*h)[0]
        part=a.sp.raw_from_rule(m,w,*vp.T)
        cdiff=c-d[:10]
        interface=co-ci;volume=cq-co
        # Split transported interface defect into velocity and derivative/pressure states.
        dv=(so-si).copy();dv[:4*N].reshape(N,4)[:,2:]=0;dv[-1]=0
        cv=extract(advance(si+dv),N)-ci
        ct=interface-cv
        # W is the radial derivative of tangential velocity; P is pressure/k.
        dshear=np.zeros_like(so);dshear[:4*N].reshape(N,4)[:,2]=(so-si)[:4*N].reshape(N,4)[:,2]
        cp=extract(advance(si+dshear),N)-ci
        cpress=ct-cp
        closure=norm(cdiff-interface-volume)/max(norm(cdiff),1e-30)
        analytic_replay=norm(ci-part-d[:10])/max(norm(d[:10]),1e-30)
        qreplay=norm(cq-part-c)/max(norm(c),1e-30)
        # Harmonic completeness diagnostic: fraction of interface velocity
        # jump in retained normal/tangent modes vs higher unresolved moments.
        v,dz,dr=outer(RI*m,RI*h);iv,_,_=inner(RI*m,RI*h);e=v[:,:2]-iv[:,:2]
        # use split at actual interface rather than extraction nodes for spectrum
        m,w=y.ring(RI,64);h=np.sqrt(1-m*m);e=outer(RI*m,RI*h)[0][:,:2]-inner(RI*m,RI*h)[0][:,:2]
        en=m*e[:,0]+h*e[:,1];et=-h*e[:,0]+m*e[:,1]
        Y,D,_=harmonics(m,20);Y=np.c_[np.full(len(m),1/np.sqrt(4*np.pi)),Y]
        w=w/RI**2;L=np.arange(1,21)*np.arange(2,22)
        rn=2*np.pi*Y.T@(w*en);rt=2*np.pi*D.T@(w*et)/np.sqrt(L)
        report['cauchy_defect']={
          'definition':'c_outer - d_inner = transported interface Cauchy jump + annular ODE consistency defect',
          'outer_minus_inner':cdiff.tolist(),'interface_contribution':interface.tolist(),
          'annular_contribution':volume.tolist(),'closure_relative':closure,
          'inner_continuation_replay_relative':analytic_replay,'outer_modal_extraction_replay_relative':qreplay,
          'outer_minus_inner_relative':norm(cdiff)/norm(c),
          'interface_contribution_relative':norm(interface)/norm(c),
          'annular_contribution_relative':norm(volume)/norm(c),
          'interface_velocity_state_contribution_relative':norm(cv)/norm(c),
          'interface_derivative_pressure_state_contribution_relative':norm(ct)/norm(c),
          'interface_shear_state_contribution_relative':norm(cp)/norm(c),
          'interface_pressure_state_contribution_relative':norm(cpress)/norm(c),
          'interface_shear_state_contribution':cp.tolist(),'interface_pressure_state_contribution':cpress.tolist(),
          'higher_quadrature_extraction_relative':norm(extract(sq_high,N)-cq)/norm(c),
          'interface_normal_mode_amplitudes':rn.tolist(),'interface_tangential_mode_amplitudes':rt.tolist(),
          'scope':'Annular defect includes strong momentum/divergence, source truncation/interpolation and modal sampling. Not a causal proof.'}
        report['cauchy_defect']['closure_gate']=bool(closure<1e-6 and analytic_replay<1e-8 and qreplay<1e-8)
    report['gate']['traction']=report['cases'][last]['wall_traction_BF_relative']<=.01
    report['gate']['cauchy_decomposition']=report['cauchy_defect']['closure_gate']
    report['local_gate_pass']=all(report['gate'].values())
    dump(out,report)
    print(json.dumps(report['cauchy_defect'],indent=2),flush=True)
if __name__=='__main__':
    p=argparse.ArgumentParser(description=__doc__);p.add_argument('--folder',type=Path,required=True);p.add_argument('--bf',type=Path,required=True);p.add_argument('--out',type=Path,required=True)
    p.add_argument('--threads',type=int,default=32);args=p.parse_args()
    with threadpool_limits(limits=args.threads):analyze(args.folder,args.bf,args.out)
