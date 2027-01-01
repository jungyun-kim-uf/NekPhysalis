"""Element-local strong residual in dimensionless physical coordinates z/a,r/a.
Geometry and velocities use supplied velocity nodes; pressure uses separate native GL/GJ nodes.
No assembly/averaging of pressure. Not a replacement for the native weak residual.
"""
import numpy as np
from scipy.special import roots_jacobi, roots_legendre
from functools import lru_cache
from numpy.polynomial.legendre import legvander,legder

def gll(n): return np.r_[-1.,roots_jacobi(n-2,1,1)[0],1.]
def glj(n): return np.r_[-1.,roots_jacobi(n-2,1,2)[0],1.]
@lru_cache(None)
def coeff(nodes): return np.linalg.inv(legvander(nodes,len(nodes)-1))
def basis(nodes,x,d=0):
    c=coeff(tuple(nodes)); c=legder(c,m=d,axis=0) if d else c
    return legvander(np.atleast_1d(x),c.shape[0]-1)@c

def tensor(f,xn,yn,xi,eta):
    """Return values, reference gradient and Hessian at paired points."""
    f=np.asarray(f); f=f[None] if f.ndim==2 else f
    bx=[basis(xn,xi,i) for i in range(3)]; by=[basis(yn,eta,i) for i in range(3)]
    ev=lambda a,b:np.einsum('qi,cij,qj->qc',by[b],f,bx[a],optimize=True)
    v=ev(0,0); g=np.stack([ev(1,0),ev(0,1)],axis=-1)
    H=np.stack([np.stack([ev(2,0),ev(1,1)],axis=-1),np.stack([ev(1,1),ev(0,2)],axis=-1)],axis=-2)
    return v,g,H

def physical_derivatives(f,xn,yn,xi,eta,geom):
    pos,J,J2=geom
    if np.any(np.linalg.det(J)<=0): raise ValueError('nonpositive geometry Jacobian')
    K=np.linalg.inv(J)
    v,g,H=tensor(f,xn,yn,xi,eta)
    G=np.einsum('qca,qai->qci',g,K)
    Href=H-np.einsum('qci,qiab->qcab',G,J2)
    Hp=np.einsum('qai,qcab,qbj->qcij',K,Href,K)
    return v,G,Hp

def native_pressure_from_export(p,xn,yn,px,py):
    # Element-local inverse of the polynomial extension; not independent native output.
    px,py=np.asarray(px),np.asarray(py)
    recovered=basis(yn,py)@p@basis(xn,px).T
    recon=basis(py,yn)@recovered@basis(px,xn).T
    err=float(np.max(np.abs(recon-p)))
    return recovered,err

def cylindrical(v,G,H,r,axis_tol=1e-12,regular_tol=1e-8):
    """Axis limit requires regular vector field. Fail closed on nonregular traces.
    At finite r use complete cylindrical terms; do not replace r by epsilon.
    """
    r=np.asarray(r); axis=np.abs(r)<=axis_tol; off=~axis
    if np.any(r < -axis_tol): raise ValueError('negative radius')
    if np.any(axis):
        reg=max(np.max(abs(v[axis,1])),np.max(abs(G[axis,0,1])),np.max(abs(H[axis,1,1,1])),np.max(abs(H[axis,1,0,0])))
        if reg>regular_tol: raise ValueError(f'nonregular axis trace: {reg:.3e}')
    div=G[:,0,0]+G[:,1,1]; lap=H[:,:,0,0]+H[:,:,1,1]
    div[off]+=v[off,1]/r[off]; lap[off,0]+=G[off,0,1]/r[off]
    lap[off,1]+=(G[off,1,1]-v[off,1]/r[off])/r[off]
    div[axis]+=G[axis,1,1]; lap[axis,0]=H[axis,0,0,0]+2*H[axis,0,1,1];lap[axis,1]=0.
    return div,lap

def element_residual(xy,u,p,xn,yn,px,py,xi,eta,Rea=50.,temporal=None,force=None):
    geom=tensor(xy,xn,yn,xi,eta)
    v,G,H=physical_derivatives(u,xn,yn,xi,eta,geom)
    pv,pg,_=physical_derivatives(p,px,py,xi,eta,geom)
    div,lap=cylindrical(v,G,H,geom[0][:,1]);conv=np.einsum('qj,qij->qi',v,G)
    spatial=Rea*(conv+pg[:,0])-lap
    if force is not None: spatial=spatial-force
    return dict(pos=geom[0],velocity=v,div=div,lap=lap,pressure=pv[:,0],pressure_grad=pg[:,0],conv=conv,spatial=spatial,full=spatial+temporal if temporal is not None else None)

def bdf2(u,u1,u2,dt):
    if not np.isfinite(dt) or dt<=0: raise ValueError('positive dt required')
    # Difference form avoids cancellation of the common steady value.
    return (3*(u-u1)-(u1-u2))/(2*dt)
