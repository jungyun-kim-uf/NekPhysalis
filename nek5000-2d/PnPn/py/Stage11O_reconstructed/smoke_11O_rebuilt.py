#!/usr/bin/env python3
"""Independent nonzero manufactured Stokes test for reconstructed geometry."""
import os
for k in ("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS"):os.environ[k]="1"
import json
import numpy as np
import outer_11O_rebuilt as e
import steady_11O_rebuilt as j
import transient_11O_rebuilt as t

def main():
    O=e.Outer(4,16,True,8,6)
    F=j.FaceTransfer(O)
    I=e.rad.Annulus(2.4,24,65,76)
    # Exact no-slip polynomial velocity, with nonzero pressure and forcing.
    # The original 11K polynomial forcing is independent of the discrete matrix.
    from scipy.sparse.linalg import splu
    def exact(z,r):
        u,dz,dr,lap,p=t.polynomial(z,r)
        return np.c_[u,p],np.c_[dz,np.zeros(len(z))],np.c_[dr,np.zeros(len(z))]
    outer=np.zeros((O.P.n,3))
    outer[O.P.outer]=exact(*O.P.xy[O.P.outer].T)[0]
    bc,face=F.boundary(O,outer,exact)
    rhs=np.zeros(2*O.P.n)
    for i,v,B,Z,D,rat,w,z,r in O.parts:
        _,_,_,lap,_=t.polynomial(z,r)
        force=-e.k*lap
        force[:,0]+=t.CP
        rhs[v]+=np.r_[B.T@(w*force[:,0]),B.T@(w*force[:,1])]
    x=splu(O.mat).solve(np.r_[rhs[O.free]-(O.K@bc)[O.free],O.Dp@bc])
    u=bc.copy();u[O.free]=x[:O.nv];p=x[O.nv:]
    ue=t.polynomial(*O.P.xy.T)[0].T.ravel()
    active=np.r_[O.active,O.active]
    mom=e.norm((O.K@u)[O.free]-O.Div.T@p-rhs[O.free])
    err=e.norm((u-ue)[active])/e.norm(ue[active])
    g=np.zeros(2*I.N)
    s,p0=I.linear(g[:I.N],g[I.N:],np.zeros((I.nr,2*I.N+1)))
    summary=dict(removed_elements=len(O.removed),active_elements=len(O.els),
        interface_faces=len(O.faces),face=face,relative_velocity_error=float(err),
        momentum_residual=float(mom),weak_divergence=float(e.norm(O.Dp@u)),
        strong_divergence_s_inv=O.divergence((u,p)),
        zero_inner_state_norm=float(e.norm(s)), production_ready=False)
    print(json.dumps(summary,indent=2))
    assert err<1e-9 and mom<1e-9 and abs(face['hole_flux_after'])<1e-10
if __name__=='__main__':main()
