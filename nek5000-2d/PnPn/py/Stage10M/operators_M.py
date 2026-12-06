"""Stage10M: native-to-cut weak operators; P8 axisymmetric fixed sphere.
All integration uses z/a,r/a and r dr dz; physical scales applied in Fortran.
"""
import numpy as np
from scipy.linalg import block_diag,eigvalsh
import Stage10A as a
import Stage10C as tc
import operators_L as old
ALL_MODES=("M0_CONTROL","M1_CUT_PPE","M2_PAIRED_GRAD","M3_IMPLICIT_VISC","M4_HELMHOLTZ_PRED","M5_ANALYTIC_DEFECT")
CASE_MODES=(0,2,3,4,5)
MODES=tuple(ALL_MODES[i] for i in CASE_MODES)
THETA=0.10 # fixed screening regularization, not a calibrated parameter
def make(order=48):
    P,bs=old.make(order)
    for b in bs:
        e=b["el"]
        z,r,w=P.quad(e,"native",9); B,Z,R=P.basis(e,z,r); W=w[:,None]
        kn=Z.T@(W*Z)+R.T@(W*R)
        gn=np.vstack([B.T@(W*Z),B.T@(W*R)])
        rat=np.zeros_like(B);q=r>1e-13;rat[q]=B[q]/r[q,None];rat[~q]=R[~q]
        rat[:,P.axis[e["ids"]]]=0.
        rn=rat.T@(W*rat)
        z,r,w,B,Z,R,rat=b["fluid"];W=w[:,None]
        kf=Z.T@(W*Z)+R.T@(W*R)
        gf=np.vstack([B.T@(W*Z),B.T@(W*R)])
        rf=rat.T@(W*rat)
        b.update(Kn=kn,Kf=kf,Gn=gn,Gf=gf,dK=kf-kn,dR=rf-rn,dG=gf-gn)
        # b["flux"] already nu/a times exact normal derivative; scale a^2 in Fortran
    return P,bs
def reference_matrices(P,bs,ghost):
    """Element-local analytical interpolation error in weak continuity,
    including actual interpolant sphere flux, not BF fitting.
    Exact continuum analytic no-slip/divergence => same functional is zero.
    """
    from scipy.spatial import cKDTree
    z,r=a.sp.nodes(8);X,R=np.meshgrid(z,r,indexing="ij")
    tree=cKDTree(np.c_[X.ravel(),R.ravel()])
    ghost=np.asarray(ghost).reshape(153,2,10)
    for b in bs:
        ids=b["el"]["ids"];xy=P.xy[ids]
        dist,ix=tree.query(xy);a.req(dist.max()<1e-10,"ghost geometry")
        zz,rr=xy.T; ext=np.hypot(zz,rr)>=1-1e-12
        u=np.zeros((81,2,10));u[~ext]=ghost[ix[~ext]]
        for k,c in enumerate(np.eye(10)):
            u[ext,:,k]=a.exact(zz[ext],rr[ext],c)[0][:,:2]
        _,_,w,B,Z,R,rat=b["fluid"]
        D=B.T@(w[:,None]*np.c_[Z,R+rat])
        mu,r,ws,Bs=b["wall"]
        Bwall=np.c_[Bs.T@((-ws*mu)[:,None]*Bs),
                    Bs.T@((-ws*r)[:,None]*Bs)]
        b["ref"]=(-D+Bwall)@u.transpose(1,0,2).reshape(162,10)
    return bs
def write(path,bs,mode):
    with open(path,'x') as f:
        f.write(f"{mode} {len(bs)} {THETA:.17e}\n")
        for b in bs:
            f.write(f'{b["eid"]}\n')
            for x in (b["xy"],b["mn"][:,None],b["dK"],b["dR"],b["dG"],b["flux"],b["ref"]):
                np.savetxt(f,x,fmt="%.17e")
def assemble(P,bs):
    N=P.assemble("native",9); C={k:v.copy() for k,v in N.items()}
    for b in bs:
        ids=b["el"]["ids"]; ix=np.ix_(ids,ids)
        C["K"][ix]+=b["dK"]; C["R"][ix]+=b["dR"]
        C["Gz"][ix]+=b["dG"][:81]; C["Gr"][ix]+=b["dG"][81:]
    return N,C
def preflight(P,bs,fixed=None):
    N,C=assemble(P,bs); n=P.n
    G=np.vstack([C["Gz"],C["Gr"]])
    if fixed is None:
        fixed=np.repeat(P.outer[:,None],3,axis=1); fixed[:,1]|=P.axis
        fixed|=P.inside[:,None]
    ip=np.flatnonzero(~fixed[:,2]); iv=np.flatnonzero(~fixed[:,:2].T.ravel())
    K=C["K"][np.ix_(ip,ip)]; Kn=N["K"][np.ix_(ip,ip)]
    m=np.tile(np.diag(N["M"]),2)
    X=G[np.ix_(iv,ip)]
    S=X.T@(X/m[iv,None]); KS=(1-THETA)*S+THETA*K
    alpha=1.5*a.A/a.DT
    Hn=block_diag(alpha*N["M"]+a.NU/a.A*N["K"],
                  alpha*N["M"]+a.NU/a.A*(N["K"]+N["R"]))
    Hf=block_diag(alpha*N["M"]+a.NU/a.A*C["K"],
                  alpha*N["M"]+a.NU/a.A*(C["K"]+C["R"]))
    Hn=Hn[np.ix_(iv,iv)];Hf=Hf[np.ix_(iv,iv)]
    def stats(x,pre):
        d=np.diag(x); assert d.min()>0
        es=eigvalsh(x/np.sqrt(d[:,None]*d[None,:]))
        ev=eigvalsh(x,pre)
        assert es[0]>0 and ev[0]>0
        return dict(diag_scaled_min=float(es[0]),diag_scaled_max=float(es[-1]),
          diag_scaled_cond=float(es[-1]/es[0]),native_preconditioned_min=float(ev[0]),
          native_preconditioned_max=float(ev[-1]))
    out={"mask_scope":"local patch fixed outer boundary; actual masks if supplied",
      "pressure_free":len(ip),"velocity_free":len(iv),"theta":THETA,
      "K_cut":stats(K,Kn),"K_schur_blend":stats(KS,Kn),
      "H_cut":stats(Hf,Hn),"K_constant_max":float(np.max(abs(C["K"]@np.ones(n)))),
      "G_constant_max":float(np.max(abs(G@np.ones(n))))}
    rng=np.random.default_rng(726);v=rng.normal(size=len(iv));q=rng.normal(size=len(ip))
    out["adjoint_relative"]=float(abs(v@(X@q)-q@(X.T@v))/max(abs(v@(X@q)),1e-30))
    # Independently integrate classical/mixed Stokes pressure projection identity.
    # For exact Stokes, a = grad(p); test against analytic derivative, not A*x_exact.
    out["weak_stokes_tests"]=old.preflight(P,bs)
    out["S_energy_relative"]=float(abs(q@S@q-np.dot((X@q)**2,1/m[iv]))/max(abs(q@S@q),1e-30))
    return out
