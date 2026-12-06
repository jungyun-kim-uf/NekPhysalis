#!/usr/bin/env python3
"""Stage8E: frozen radius cross-validation. No solver or case modifications."""
import argparse, hashlib, json, csv
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, Legendre

SHA="ce4d8a21c24375f97c566057d5cf1bf399a77b9eb32bde5ac085e57258c0fb62"
A=.005
NU=1e-4
MU=1e-4
Q=1.14

def mat(n,r):
 a=1/r
 ap=(1-.5*n*(2*n-1)/(n+1)*a**(2*n+1))*r**n
 bp=-n*(2*n-1)*(2*n+1)/(n+1)*a**(n+1)
 au=.25*n*(2*(n+3)/(2*n+3)+(n-2-n*(2*n+1)/(2*n+3)*a*a)*a**(2*n+1))*r**(n+1)
 bu=n*(n+1+.5*((n-2)*(2*n+1)*r*r-n*(2*n-1))*a**(2*n+1))*r**(n-1)
 ar=n/(2*(2*n+3))*r**(n+1)-.25*n*r**(-n)+.25*n*(2*n+1)/(2*n+3)*r**(-n-2)
 br=n*r**(n-1)-.5*n*(2*n+1)*r**(-n)+.5*n*(2*n-1)*r**(-n-2)
 return np.array([[ap,bp],[au,bu],[ar,br]])


def basis(x,n):
    l=Legendre.basis(n)
    f=np.sqrt((2*n+1)/(4*np.pi))
    return f*l(x),-f*np.sqrt(1-x*x)*l.deriv()(x)

def moments(x,w,z,r,p,n):
    y,dy=basis(x,n)
    st=np.sqrt(1-x*x)
    ut=-z*st+r*x
    un=z*x+r*st
    return 2*np.pi*np.array([
        A*A/(MU*NU)*np.dot(w*y,p-np.average(p,weights=w)),
        A/NU*np.dot(w*dy,ut),
        A/NU*np.dot(w*y,un)])

def field(x,c,q):
    p=np.zeros_like(x); ut=p.copy(); un=p.copy()
    for n,v in enumerate(c,1):
        y,dy=basis(x,n)
        m=mat(n,q)@v
        p+=MU*NU/A**2*m[0]*y
        ut+=NU/A*m[1]/(n*(n+1))*dy
        un+=NU/A*m[2]*y
    st=np.sqrt(1-x*x)
    return np.column_stack((un*x-ut*st,un*st+ut*x,p))

def selftest():
    x,w=leggauss(48)
    c=np.random.default_rng(41).normal(size=(8,2))*100
    f=field(x,c,Q)
    err=max(np.linalg.norm(np.linalg.solve(mat(n,Q)[:2],
         moments(x,w,*f.T,n)[:2])-c[n-1]) for n in range(1,9))
    radial=max(abs((mat(n,Q)@c[n-1])[2]-moments(x,w,*f.T,n)[2])
               for n in range(1,9))
    wall=np.max(abs(field(x,c,1.)[:,:2]))
    assert err<1e-8 and radial<1e-8 and wall<1e-10
    return dict(coefficient_max_abs=float(err),radial_moment_max_abs=float(radial),
                wall_velocity_max_abs=float(wall))

def load(path,ncol):
    a=np.loadtxt(path,ndmin=2)
    if a.shape[1]!=ncol or not np.isfinite(a).all():
        raise ValueError(f"Invalid columns or nonfinite values: {path}, {a.shape}")
    if not np.equal(a[:,:2],np.round(a[:,:2])).all():
        raise ValueError(f"Noninteger step or index: {path}")
    return a

def rms(w,x):
    return float(np.sqrt(np.dot(w,x*x)/sum(w)))

def metrics(x,w,f,pred):
    d=f-pred
    d[:,2]-=np.average(d[:,2],weights=w)
    st=np.sqrt(1-x*x)
    return dict(velocity_rms=float(np.sqrt(np.dot(w,np.sum(d[:,:2]**2,axis=1))/sum(w))),
                radial_rms=rms(w,d[:,0]*x+d[:,1]*st),
                tangential_rms=rms(w,-d[:,0]*st+d[:,1]*x),
                pressure_gf_rms=rms(w,d[:,2]))


def read_member(path,suffix):
    import tarfile,io
    with tarfile.open(path) as t:
        ms=[m for m in t.getmembers() if m.isfile() and m.name.endswith(suffix)]
        if len(ms)!=1: raise ValueError(f"Expected one {suffix}: {len(ms)}")
        return t.extractfile(ms[0]).read()

def wall_metrics(c,b):
    x=np.cos(np.deg2rad(b[:,0])); w=b[:,1]; st=np.sqrt(1-x*x)
    p=field(x,c,1.)[:,2]; p-=np.average(p,weights=w)
    bp=b[:,2]-np.average(b[:,2],weights=w)
    results=[]
    for dh in (1e-4,5e-5,2.5e-5):
        v=sum(k*field(x,c,1+i*dh)[:,:2] for i,k in enumerate([-25,48,-36,16,-3]))/(12*dh*A)
        tau=MU*(-st*v[:,0]+x*v[:,1])
        normal=2*MU*(x*v[:,0]+st*v[:,1])
        den=.5*np.pi*A*A
        cp=np.dot(w,-p*x)/den
        cv=np.dot(w,normal*x-tau*st)/den
        results.append(dict(dh=dh,pressure_rel=rms(w,p-bp)/rms(w,bp),
            shear_rel=rms(w,tau-b[:,4])/rms(w,b[:,4]),Cd_pressure=float(cp),
            Cd_viscous=float(cv),Cd=float(cp+cv)))
    return results

def main():
    import io,tarfile
    ap=argparse.ArgumentParser(description="Frozen-radius cross-validation; no solver changes")
    ap.add_argument('--stage8a',type=Path,required=True)
    ap.add_argument('--stage8d',type=Path,required=True)
    ap.add_argument('--bf',type=Path,required=True)
    ap.add_argument('--out',type=Path,required=True)
    a=ap.parse_args()
    x,w=leggauss(48)
    def arr(data,**kw): return np.loadtxt(io.BytesIO(data),ndmin=2,**kw)
    hist=read_member(a.stage8d,'/ne_coeff_history.dat')
    if hist!=read_member(a.stage8a,'/ne_coeff_history.dat'): raise ValueError('history mismatch')
    h=arr(hist); h=h[h[:,0]==40000]; h=h[h[:,1].argsort()]
    if h.shape!=(3,8) or not np.array_equal(h[:,1],[1,2,3]): raise ValueError('bad history')
    samples=arr(read_member(a.stage8d,'/ne_samples.dat'))
    s=samples[samples[:,0]==40000]; s=s[s[:,1].argsort()]
    if s.shape!=(48,11) or not np.array_equal(s[:,1],np.arange(1,49)) or not np.allclose(s[:,3:5],np.c_[x,w],rtol=0,atol=1e-12): raise ValueError('bad samples')
    with tarfile.open(a.stage8a) as t:
        ms=[m for m in t.getmembers() if m.isfile() and 'stage38_rings_' in m.name and m.name.endswith('_t040000.dat')]
        if len(ms)!=16: raise ValueError('expected 16 rank dumps')
        rings=np.vstack([arr(t.extractfile(m).read()) for m in ms])
    if rings.shape!=(336,20) or not np.isfinite(rings).all() or np.any(rings[:,2]!=40000) or np.max(abs(rings[:,3]-h[0,2]))>1e-10 or np.any(rings[:,19]!=0): raise ValueError('bad ring rows or findpts status')
    data={}
    for q in sorted(set(rings[:,4])):
        r=rings[rings[:,4]==q]; r=r[r[:,5].argsort()]
        if r.shape!=(48,20) or not np.allclose(r[:,5:7],np.c_[x,w],rtol=0,atol=1e-12): raise ValueError('bad GL ring')
        if not np.allclose(r[:,7:9],q*np.c_[x,np.sqrt(1-x*x)],rtol=0,atol=1e-10): raise ValueError('bad ring geometry')
        if max(metrics(x,w,r[:,12:15],field(x,h[:,6:8],q)).values())>1e-7: raise ValueError('Lamb phase mismatch')
        data[float(q)]=r[:,9:12]
    q0=min(data,key=lambda q:abs(q-Q))
    if abs(q0-Q)>1e-10: raise ValueError('no control radius')
    bridge=metrics(x,w,data[q0],s[:,5:8])
    if max(bridge.values())>1e-7: raise ValueError('legacy sample bridge mismatch')
    b=arr(read_member(a.bf,'/wall_01_ideal_finalN13.csv'),delimiter=',',skiprows=1)
    if b.shape!=(768,10) or not np.isfinite(b).all() or np.any(b[:,1]<=0) or abs(sum(b[:,1])/(4*np.pi*A*A)-1)>1e-4: raise ValueError('bad BF quadrature')
    baseline=wall_metrics(h[:,6:8],b)
    # Compare stored Lamb columns, not just force; guard phase and normalization.
    xb=np.cos(np.deg2rad(b[:,0])); wb=b[:,1]
    pp=field(xb,h[:,6:8],1)[:,2]; pp-=np.average(pp,weights=wb)
    if rms(wb,pp-b[:,3])>1e-7: raise ValueError('BF comparison phase mismatch')
    cases=[]
    for label,q,f in [('legacy_ring',q,f) for q,f in data.items()]+[('native_control',Q,s[:,8:11])]:
        c=np.array([np.linalg.solve(mat(n,q)[:2],moments(x,w,*f.T,n)[:2]) for n in range(1,9)])
        for N in (3,4,5,6,8):
            cn=c[:N]
            hold=[dict(radius=r,**metrics(x,w,g,field(x,cn,r))) for r,g in data.items() if abs(r-q)>1e-10]
            cases.append(dict(sampling=label,radius=q,HN=N,coefficients=cn.tolist(),
                training=metrics(x,w,f,field(x,cn,q)),other_legacy_rings=hold,
                wall_BF_t04_N13_t08=wall_metrics(cn,b)))
    result=dict(scope='frozen N13 field, legacy radius sweep; BF t=.4 vs N13 t=.8; no coupled CFD, no radius selection',
        legacy_bridge=bridge,baseline_committed_wall=baseline,selftest=selftest(),cases=cases)
    a.out.mkdir(parents=True,exist_ok=False)
    (a.out/'radius_audit.json').write_text(json.dumps(result,indent=2,allow_nan=False))
    with (a.out/'radius_summary.csv').open('w',newline='') as fp:
        wr=csv.writer(fp);wr.writerow(['sampling','q_a','HN','training_u_rms','training_radial_rms','training_tangent_rms','training_p_rms','wall_p_rel','wall_shear_rel','Cd_p','Cd_v','Cd'])
        for c in cases:
            z=c['training']; v=c['wall_BF_t04_N13_t08'][-1]
            wr.writerow([c['sampling'],c['radius'],c['HN'],z['velocity_rms'],z['radial_rms'],z['tangential_rms'],z['pressure_gf_rms'],v['pressure_rel'],v['shear_rel'],v['Cd_pressure'],v['Cd_viscous'],v['Cd']])
    print(a.out)
if __name__=='__main__': main()
