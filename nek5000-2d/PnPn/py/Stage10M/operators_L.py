"""P8 fixed sphere cut-weak defect: z/a,r/a, axisymmetric r dr dz."""
import numpy as np
import Stage10A as a
from pathlib import Path
MODES=("L0_CONTROL","L1_SPATIAL","L2_MASS","L3_STRESS","L4_TRACTION")
def make(order=48):
    P=a.Patch()
    blocks=[]
    for el in P.els:
        if not el["cut"]:continue
        z,r,w=P.quad(el,"native",9);B,Z,R=P.basis(el,z,r)
        rat=np.zeros_like(B);q=r>1e-13
        rat[q]=B[q]/r[q,None];rat[~q]=R[~q]
        rat[:,P.axis[el["ids"]]]=0
        W=w[:,None];Kn=Z.T@(W*Z)+R.T@(W*R)
        Rn=rat.T@(W*rat);Gn=np.vstack([B.T@(W*Z),B.T@(W*R)])
        mn=w.copy()
        z,r,w=P.quad(el,"fluid",order);B,Z,R=P.basis(el,z,r);W=w[:,None]
        rat=B/r[:,None];rat[:,P.axis[el["ids"]]]=0
        Kf=Z.T@(W*Z)+R.T@(W*R);Rf=rat.T@(W*rat)
        Gf=np.vstack([B.T@(W*Z),B.T@(W*R)])
        Mf=B.T@(W*B);Div=np.c_[Z,R+rat];DD=Div.T@(W*Div)
        mu,rr,ws=P.wall(max(96,2*order));ii=(mu<0 if el["i"]==1 else mu>=0)
        mu,rr,ws=mu[ii],rr[ii],ws[ii];Bs,_,_=P.basis(el,mu,rr)
        V=np.vstack([Bs.T@(ws[:,None]*mu[:,None]*Bs),Bs.T@(ws[:,None]*rr[:,None]*Bs)])
        gauge=np.r_[Bs.T@(ws*mu),Bs.T@(ws*rr)]
        flux=np.zeros((162,10));pflux=flux.copy()
        for k,c in enumerate(np.eye(10)):
            u,dz,dr=a.exact(mu,rr,c)
            der=mu[:,None]*dz[:,:2]+rr[:,None]*dr[:,:2]
            flux[:,k]=a.NU/a.A*np.r_[Bs.T@(ws*der[:,0]),Bs.T@(ws*der[:,1])]
            pflux[:,k]=np.r_[Bs.T@(ws*mu*u[:,2]),Bs.T@(ws*rr*u[:,2])]
        O=np.zeros((81,81));blk=lambda k,rr:np.block([[k,O],[O,k+rr]])
        spatial=np.c_[a.NU/a.A*(blk(Kn,Rn)-blk(Kf,Rf)),Gn-Gf]
        # dimless momentum per a^2; pressure Pa and velocity m/s.
        Dm=np.diag(mn)-Mf
        blocks.append(dict(eid=71+el["i"],el=el,xy=P.xy[el["ids"]],mn=mn,Mf=Mf,Dm=Dm,
                           spatial=spatial,DD=DD,V=V,flux=flux,pflux=pflux,gauge=gauge,
                           fluid=(z,r,w,B,Z,R,rat),wall=(mu,rr,ws,Bs),
                           native=np.c_[a.NU/a.A*blk(Kn,Rn),Gn],
                           phys=np.c_[a.NU/a.A*blk(Kf,Rf),Gf]))
    return P,blocks
def matrices(b,mode):
    S=b["spatial"].copy();C=-b["flux"].copy();g=np.zeros(162)
    M=b["Dm"].copy() if mode>=2 else np.zeros((81,81))
    if mode>=3:S[:,:162]-=a.NU/a.A*b["DD"]
    if mode>=4:S[:,162:]-=b["V"];C+=b["pflux"];g=b["gauge"]
    if mode==0:S*=0;C*=0
    return S,M,C,g
def write(path,blocks,mode):
    with open(path,"x") as f:
        f.write(f"{mode} 2\n")
        for b in blocks:
            S,M,C,g=matrices(b,mode)
            f.write(f'{b["eid"]}\n')
            for arr in (b["xy"],b["mn"][:,None],S,M,C,g[:,None]):
                np.savetxt(f,arr,fmt="%.17e")
def preflight(P,blocks):
    # Independent continuous exact Stokes integration. Only element-interior
    # tests, because neighboring outer-element fluxes are not part of this test.
    c=np.array([-200.,400.,100.,-40.,-30.,5.,4.,-1.,2.,-.2]);out=[]
    for b in blocks:
        z,r,w,B,Z,R,rat=b["fluid"];v,dz,dr=a.exact(z,r,c)
        mu,rr,ws,Bs=b["wall"];wall,dzw,drw=a.exact(mu,rr,c)
        der=mu[:,None]*dzw[:,:2]+rr[:,None]*drw[:,:2]
        axial=Z.T@(w*dz[:,0])+R.T@(w*dr[:,0])
        radial=Z.T@(w*dz[:,1])+R.T@(w*dr[:,1])+rat.T@(w*v[:,1]/r)
        visc=a.NU/a.A*np.r_[axial,radial]
        pressure=np.r_[B.T@(w*dz[:,2]),B.T@(w*dr[:,2])]
        boundary=a.NU/a.A*np.r_[Bs.T@(ws*der[:,0]),Bs.T@(ws*der[:,1])]
        idx=np.arange(81).reshape(9,9)[1:-1,1:-1].ravel();ii=np.r_[idx,81+idx]
        scale=max(np.linalg.norm(visc[ii])+np.linalg.norm(pressure[ii])+np.linalg.norm(boundary[ii]),1e-30)
        err=np.linalg.norm((visc+pressure+boundary)[ii])/scale
        div=np.sqrt(np.sum(w*(dz[:,0]+dr[:,1]+v[:,1]/r)**2)/w.sum())
        S,M,C,g=matrices(b,4)
        gaugeerr=np.max(abs(S[:,162:]@np.ones(81)+g))
        # mass coupling restricted to actual candidate-free nodes assessed separately.
        out.append(dict(eid=b["eid"],continuous_weak_relative=float(err),continuous_divergence=float(div),gauge_action_max=float(gaugeerr),
                        fluid_mass_min_eigenvalue=float(np.linalg.eigvalsh(b["Mf"])[0])))
        a.req(err<1e-8 and gaugeerr<1e-11,"weak sign/gauge test")
    return out
