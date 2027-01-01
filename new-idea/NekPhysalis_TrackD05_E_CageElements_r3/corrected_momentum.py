"""Corrected strong residual only, not the native unmasked discrete Nek residual."""
import numpy as np
from scipy.special import roots_legendre,roots_jacobi
from verified_residual import native_pressure_from_export,element_residual,tensor,bdf2
from field_tools import A,RHO,MU,rms

def common_momentum(f,z,r,w,older=None):
    q=np.column_stack((z.ravel(),r.ravel()));w=w.ravel()
    xn=f.nodes;px=roots_legendre(f.n-2)[0];pa=roots_jacobi(f.n-2,0,1)[0]
    iz=np.floor((q[:,0]-f.zmin)/f.hx).astype(int);ir=np.floor((q[:,1]-f.rmin)/f.hy).astype(int)
    assert (iz>=0).all() and (iz<f.nz).all() and (ir>=0).all() and (ir<f.nr).all()
    es=f.lookup[ir,iz];x=2*(q[:,0]-f.zmin-iz*f.hx)/f.hx-1;y=2*(q[:,1]-f.rmin-ir*f.hy)/f.hy-1
    div=np.empty(len(q));spatial=np.empty_like(q);temporal=np.zeros_like(q);err=0.
    for el in np.unique(es):
        s=es==el;py=pa if np.max(np.abs(f.xy[el,1,0]))<1e-10 else px
        p,ee=native_pressure_from_export(f.f[el,2],xn,xn,px,py)
        assert ee<2e-9*max(1.,np.max(abs(f.f[el,2]))),(el,ee)
        err=max(err,ee)
        a=element_residual(f.xy[el],f.f[el,:2],p,xn,xn,px,py,x[s],y[s],Rea=RHO*f.velocity_scale*A/MU)
        div[s]=a['div'];spatial[s]=a['spatial']
        if older is not None:
            f1,f2,dt=older
            u1=tensor(f1.f[el,:2],xn,xn,x[s],y[s])[0];u2=tensor(f2.f[el,:2],xn,xn,x[s],y[s])[0]
            temporal[s]=RHO*A*A/MU*bdf2(a['velocity'],u1,u2,dt)
    d={'div':div,'mom_z':spatial[:,0],'mom_r':spatial[:,1],'mom_mag':np.linalg.norm(spatial,axis=1)}
    if older is not None:d.update(temporal_mag=np.linalg.norm(temporal,axis=1),mom_full_mag=np.linalg.norm(spatial+temporal,axis=1))
    result={'pressure_roundtrip_max':err}
    for name,v in d.items():
        assert np.isfinite(v).all()
        result[name+'_RMS']=float(rms(v,w));result[name+'_Linf_sampled']=float(np.max(abs(v)))
    lo=f.lo[es];hi=f.hi[es]
    rmin=np.linalg.norm(np.maximum(np.maximum(lo,-hi),0),axis=1);rmax=np.linalg.norm(np.maximum(abs(lo),abs(hi)),axis=1)
    noncut=~((rmin<1-1e-9)&(rmax>1+1e-9))
    result['noncut_volume_fraction']=float(w[noncut].sum()/w.sum())
    if np.any(noncut):
        k='mom_full_mag' if older is not None else 'mom_mag'
        result['noncut_'+k+'_RMS']=float(rms(d[k][noncut],w[noncut]))
    return result
