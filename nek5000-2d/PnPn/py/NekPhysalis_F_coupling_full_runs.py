#!/usr/bin/env python3
"""F-series research full-run generator for fixed axisymmetric sphere, A03 PNPN-2.
No direct body forcing, no surface multiplier, no post-solve velocity overwrite.
Experimental polynomial analytical patch: prescribed internal Dirichlet targets
generated from live HN3 Lamb coefficients; pressure lift extended to patch.
Requires NumPy for prepare. Does not itself execute CFD except through sbatch.
"""
import argparse, csv, hashlib, json, math, os, re, shutil, subprocess, sys, tarfile
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss

SOURCE_HASHES = {'set.usr': '3a569dd3f5bbd88b741c0d7b8d369ec4aa45a7ed0cd9b472ca9da37fb860385d', 'set.par': 'baadc83c0821444e55ed4e47201ba3396be4f6d0ed47ef8d39effd101b6193f2', 'SIZE': '3cde0d681f9f6b7ac926fd3feba048cd8ed4293e482928c4cd602351bd767e29', 'ACTIVE_CORE_BK/core/navier1.f': '2f662c6e61649ae274748b5895416e9db91e1da93c0f1bea9f199393d653d401', 'ACTIVE_CORE_BK/core/induct.f': '3dace10cb6d0def73083dc29dfd5376e7359a606b727b031110822612a17c273', 'ACTIVE_CORE_BK/core/bdry.f': '83cbf6339be2d251f12bf5074dd9bd3387a54bb5a0f89c6b943c1d18f2efc729', 'ACTIVE_CORE_BK/core/planx.f': '597ad11e679807933cf7b399987467f69e645bddbd1e048634a8a71bb4f9e677'}
# (name, P, q/a, fit). 'S1' is the unchanged A03 spatial method.
CASES = [
 ("E00_P6_S1_Q114",6,1.14,"S1"),
 ("E01_P6_S1_Q160",6,1.60,"S1"),
 ("E02_P6_S1_Q180",6,1.80,"S1"),
 ("E03_P6_POLY_V_Q160",6,1.60,"V"),
 ("E04_P6_POLY_B_Q160",6,1.60,"B"),
 ("E05_P6_POLY_V_Q180",6,1.80,"V"),
 ("E06_P6_POLY_B_Q180",6,1.80,"B"),
 ("E07_P8_S1_Q160",8,1.60,"S1"),
 ("E08_P8_POLY_B_Q160",8,1.60,"B"),
 ("E09_P10_S1_Q160",10,1.60,"S1"),
 ("E10_P10_POLY_B_Q160",10,1.60,"B"),
 ("E11_P12_S1_Q160",12,1.60,"S1"),
 ("E12_P12_POLY_B_Q160",12,1.60,"B"),
]
def once(s,a,b):
    if s.count(a)!=1: raise RuntimeError(f"source anchor count {s.count(a)}: {a[:110]!r}")
    return s.replace(a,b,1)
def section(s,name):
    i=s.index("      subroutine "+name+"\n")
    j=s.index("\n      end\n",i)+len("\n      end\n")
    return i,j,s[i:j]
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()

def lamb_unit(z,r,c):
    # Exact port of archived s35ad_axisym8_vel/press, with a=nu=rho=1.
    z,r=np.broadcast_arrays(z,r); s=np.hypot(z,r)
    if np.any(s<=1e-12): raise ValueError("singular Lamb evaluation")
    x=z/s; st=r/s; un=np.zeros_like(s); ut=un.copy(); p=un.copy()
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
        un+=(pr*P+fr*F)*Y; ut+=(pt*P+ft*F)*dY
        p+=((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P
             -n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    return np.stack([un*x-ut*st,un*st+ut*x,p],-1)

def v_basis(z,r,pairs):
    z,r=np.broadcast_arrays(z,r); g=z*z+r*r-1
    Q=np.stack([z**i*r**(2*j) for i,j in pairs],-1)
    Qz=np.stack([i*z**(i-1)*r**(2*j) if i else z*0 for i,j in pairs],-1)
    Qr=np.stack([2*j*z**i*r**(2*j-1) if j else z*0 for i,j in pairs],-1)
    return np.stack([(2*g*g+4*r*r*g)[...,None]*Q+(r*g*g)[...,None]*Qr,
        -r[...,None]*(4*z[...,None]*g[...,None]*Q+g[...,None]**2*Qz)],-2)

def p_basis(z,r,pairs):
    z,r=np.broadcast_arrays(z,r); g=z*z+r*r-1
    return np.stack([np.ones_like(z),z,z*z,z**3]+
                    [g*z**i*r**(2*j) for i,j in pairs],-1)

def solve_map(A,B):
    scale=np.linalg.norm(A,axis=0)
    if np.any(scale<=0): raise ValueError("zero fit column")
    M=A/scale
    q,res,rank,sv=np.linalg.lstsq(M,B,rcond=1e-11)
    if rank!=M.shape[1]: raise ValueError("analytical fit lost rank")
    return q/scale[:,None],float(sv[0]/sv[-1])

def fit_maps(N,kind):
    # The degree restrictions are sufficient for BOTH components to lie in Q_N.
    vp=[(i,j) for i in range(N-3) for j in range((N-4)//2+1)
        if i==0 or 2*j+5<=N]
    pp=[(i,j) for i in range(N-3) for j in range((N-4)//2+1)]
    x,w=leggauss(64); z,r=np.meshgrid(x,(x+1)/2,indexing="ij")
    area=np.outer(w,w/2)*r
    ext=z*z+r*r>=1; zi,ri=z[~ext],r[~ext]; wi=area[~ext]; wi/=wi.sum()
    ze,re=z[ext],r[ext]; we=area[ext]; we/=we.sum()
    zb=np.r_[x,np.ones_like(x),-np.ones_like(x)]
    rb=np.r_[np.ones_like(x),(x+1)/2,(x+1)/2]
    wb=np.r_[w,w/2*(x+1)/2,w/2*(x+1)/2]; wb/=wb.sum()
    mu,ws=leggauss(96); st=np.sqrt(1-mu*mu); ws=ws/2
    Ve=v_basis(ze,re,vp); Vb=v_basis(zb,rb,vp); Vi=v_basis(zi,ri,vp)
    # d u_theta / d(s/a) at s=a: -8 sin(theta) Q(mu,sin(theta)).
    S=-8*st[:,None]*np.stack([mu**i*st**(2*j) for i,j in vp],-1)
    shear_w=0.0001 if kind=="V" else 0.005
    inner_w=0.001
    A=np.vstack([Ve.reshape(-1,len(vp))*np.repeat(np.sqrt(we),2)[:,None],
                 Vb.reshape(-1,len(vp))*np.repeat(np.sqrt(wb),2)[:,None],
                 Vi.reshape(-1,len(vp))*np.repeat(np.sqrt(inner_w*wi),2)[:,None],
                 S*np.sqrt(shear_w*ws)[:,None]])
    Pe=p_basis(ze,re,pp); Pb=p_basis(zb,rb,pp); Pi=p_basis(zi,ri,pp)
    Pw=p_basis(mu,st,pp)
    # Exact HN3 pressure at wall as degree-3 polynomial in Z; regular fit off wall.
    AP=np.vstack([Pe[:,4:]*np.sqrt(we)[:,None],Pb[:,4:]*np.sqrt(wb)[:,None],
                  Pi[:,4:]*np.sqrt(1e-4*wi)[:,None]])
    bv=[]; bp=[]; p0s=[]; shearcols=[]
    for k in range(6):
        c=np.zeros((3,2)); c.flat[k]=1.
        Le=lamb_unit(ze,re,c); Lb=lamb_unit(zb,rb,c); Lw=lamb_unit(mu,st,c)
        n=k//2+1
        if k%2==0:
            a0=n*(n+3)/(2*(2*n+3)); b0=.25*n*(n-2)
            c0=-.25*n*n*(2*n+1)/(2*n+3); ex=n+1
        else:
            a0=n*(n+1); b0=.5*n*(n-2)*(2*n+1)
            c0=-.5*n*n*(2*n-1); ex=n-1
        kd=(a0*ex-b0*n-c0*(n+2))/(n*(n+1))
        dy=-np.sqrt((2*n+1)/(4*np.pi))*st*Legendre.basis(n).deriv()(mu)
        shearcols.append(kd*dy)
        bv.append(np.r_[(Le[:,:2]*np.sqrt(we)[:,None]).ravel(),
                         (Lb[:,:2]*np.sqrt(wb)[:,None]).ravel(),
                         np.zeros(2*len(zi)),kd*dy*np.sqrt(shear_w*ws)])
        p0=np.linalg.lstsq(Pw[:,:4],Lw[:,2],rcond=1e-12)[0]
        if np.max(abs(Pw[:,:4]@p0-Lw[:,2]))>1e-10:
            raise ValueError("wall pressure polynomial mismatch")
        p0s.append(p0)
        bp.append(np.r_[(Le[:,2]-Pe[:,:4]@p0)*np.sqrt(we),
                         (Lb[:,2]-Pb[:,:4]@p0)*np.sqrt(wb),
                         -Pi[:,:4]@p0*np.sqrt(1e-4*wi)])
    MV,condv=solve_map(A,np.array(bv).T)
    MPtail,condp=solve_map(AP,np.array(bp).T)
    MP=np.vstack([np.array(p0s).T,MPtail])
    # Test independent angles AND tensor-product interpolant on actual P_N space.
    # Direct wall zero follows algebraically; nodal interpolation must preserve it.
    from numpy.polynomial.legendre import legvander
    gll=np.r_[-1.,Legendre.basis(N).deriv().roots(),1.]
    # Physical tensor interpolation is independent of node distribution.
    # Test both generic GLL and an independent nonuniform radial grid.
    rad=(gll+1)/2
    testmu,_=leggauss(769); testr=np.sqrt(1-testmu**2)
    Ctest=np.array([[-336.68618616,517.69451341],
                    [517.27414123,-134.32526806],
                    [-198.12995886,21.28241222]])
    cv=Ctest.ravel()*.02; cp=Ctest.ravel()*.0004
    qv=MV@cv; qp=MP@cp
    err=0.; maxnode=0.
    for side in (-1,1):
        zn=(gll+1)/2+(0 if side==1 else -1)
        Z,R=np.meshgrid(zn,rad,indexing="ij")
        VV=v_basis(Z,R,vp)@qv
        maxnode=max(maxnode,float(np.max(np.linalg.norm(VV,axis=-1))))
        sel=testmu*side>=0
        tx=testmu[sel]; tr=testr[sel]
        def lag(nodes,pts):
            ans=np.ones((len(pts),len(nodes)))
            for i in range(len(nodes)):
                for j in range(len(nodes)):
                    if i!=j: ans[:,i]*=(pts-nodes[j])/(nodes[i]-nodes[j])
            return ans
        val=np.einsum("pi,pj,ijc->pc",lag(zn,tx),lag(rad,tr),VV)
        err=max(err,float(np.max(abs(val))))
    if err>1e-9: raise ValueError(f"polynomial trace self-test failed: {err}")
    L=lamb_unit(ze,re,Ctest)[:,:2]*.02
    LB=lamb_unit(zb,rb,Ctest)[:,:2]*.02
    met=dict(N=N,fit=kind,n_velocity_basis=len(vp),n_pressure_basis=MP.shape[0],
             fit_condition_velocity=condv,fit_condition_pressure=condp,
             offline_surface_tensor_max=err,offline_max_nodal_speed=maxnode,
             offline_exterior_velocity_rms=float(np.sqrt(np.sum(we*np.sum((Ve@qv-L)**2,axis=-1)))),
             offline_interface_velocity_rms=float(np.sqrt(np.sum(wb*np.sum((Vb@qv-LB)**2,axis=-1)))),
             offline_wall_shear_mismatch_rms=float(.02*np.sqrt(np.sum(ws*(S@qv-np.array(shearcols).T@cv)**2))),
             offline_exterior_pressure_rms=float(np.sqrt(np.sum(we*(Pe@qp-lamb_unit(ze,re,Ctest)[:,2]*.0004)**2))))
    return vp,pp,MV,MP,met

def fnum(v):
    return f"{float(v):.16e}".replace("e","d")

def data_array(name,vals):
    vals=list(vals)
    return ("      data "+name+" /\n"+
            "".join("     $ "+str(v)+("," if i<len(vals)-1 else "/")+"\n"
                    for i,v in enumerate(vals)))

def fit_fortran(N,kind):
    vp,pp,MV,MP,met=fit_maps(N,kind)
    nv=len(vp); npb=MP.shape[0]
    f="""      subroutine es_fit_coeff(es_cv,es_cp)
      include 'SIZE'
      include 'TOTAL'
      real es_cv(%d),es_cp(%d)
      real es_mv(%d,6),es_mp(%d,6),es_c(6)
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      integer es_i,es_j
      real es_rho,es_nu
"""%(nv,npb,nv,npb)
    f+=data_array("es_mv",[fnum(v) for v in MV.ravel(order="F")])
    f+=data_array("es_mp",[fnum(v) for v in MP.ravel(order="F")])
    f+="""      es_rho=max(abs(param(1)),1.0d-30)
      es_nu=abs(param(2))/es_rho
      do es_i=1,3
         es_c(2*es_i-1)=s35p8(es_i)
         es_c(2*es_i)=s35f8(es_i)
      enddo
      do es_i=1,%d
         es_cv(es_i)=0.0d0
         do es_j=1,6
            es_cv(es_i)=es_cv(es_i)+es_mv(es_i,es_j)*es_c(es_j)
         enddo
         es_cv(es_i)=es_cv(es_i)*es_nu/phys_a
      enddo
      do es_i=1,%d
         es_cp(es_i)=0.0d0
         do es_j=1,6
            es_cp(es_i)=es_cp(es_i)+es_mp(es_i,es_j)*es_c(es_j)
         enddo
         es_cp(es_i)=es_cp(es_i)*es_rho*(es_nu/phys_a)**2
      enddo
      return
      end

      subroutine es_poly_vel(es_z,es_r,es_cv,es_uz,es_ur)
      real es_z,es_r,es_cv(%d),es_uz,es_ur
      real es_q,es_qz,es_qr,es_g,es_v
      integer es_i,es_j,es_k,es_iz(%d),es_ir(%d)
"""%(nv,npb,nv,nv,nv)
    f+=data_array("es_iz",[i for i,j in vp])
    f+=data_array("es_ir",[2*j for i,j in vp])
    f+="""      es_q=0.0d0
      es_qz=0.0d0
      es_qr=0.0d0
      es_g=es_z*es_z+es_r*es_r-1.0d0
      do es_k=1,%d
         es_i=es_iz(es_k)
         es_j=es_ir(es_k)
         es_v=es_cv(es_k)
         es_q=es_q+es_v*es_z**es_i*es_r**es_j
         if (es_i.gt.0) es_qz=es_qz+
     $       es_i*es_v*es_z**(es_i-1)*es_r**es_j
         if (es_j.gt.0) es_qr=es_qr+
     $       es_j*es_v*es_z**es_i*es_r**(es_j-1)
      enddo
      es_uz=(2*es_g**2+4*es_r**2*es_g)*es_q+
     $      es_r*es_g**2*es_qr
      es_ur=-es_r*(4*es_z*es_g*es_q+es_g**2*es_qz)
      return
      end

      subroutine es_poly_press(es_z,es_r,es_cp,es_p)
      real es_z,es_r,es_cp(%d),es_p,es_g
      integer es_k,es_iz(%d),es_ir(%d)
"""%(nv,npb,len(pp),len(pp))
    f+=data_array("es_iz",[i for i,j in pp])
    f+=data_array("es_ir",[2*j for i,j in pp])
    f+="""      es_g=es_z*es_z+es_r*es_r-1.0d0
      es_p=es_cp(1)+es_cp(2)*es_z+es_cp(3)*es_z**2+
     $     es_cp(4)*es_z**3
      do es_k=1,%d
         es_p=es_p+es_g*es_cp(4+es_k)*
     $       es_z**es_iz(es_k)*es_r**es_ir(es_k)
      enddo
      return
      end

"""%len(pp)
    f+=POLY_TARGET_TEMPLATE.replace("@NV@",str(nv)).replace("@NP@",str(npb))
    if kind=="L":
        f=once(f,"            call es_poly_press(es_z,es_r,es_cp,es_p)",
               """            if (es_z**2+es_r**2.ge.1.0d0) then
               call s35ad_axisym8_press(phys_a*es_r,0.0d0,
     $              phys_a*es_z,phys_a*sqrt(es_z**2+es_r**2),
     $              phys_a,es_p)
            else
               call es_poly_press(es_z,es_r,es_cp,es_p)
            endif""")
        met=dict(N=N,fit=kind,pressure_auxiliary_fit_condition=met["fit_condition_pressure"],
                 note="Original exterior Lamb velocity; polynomial interior pressure only. No polynomial velocity target applied.")
    return f,met

POLY_TARGET_TEMPLATE = r"""
      subroutine es_patch_masks
      include 'SIZE'
      include 'TOTAL'
      integer mask_inside_u(lx1,ly1,lz1,lelv)
      integer mask_cage_u(lx1,ly1,lz1,lelv)
      integer mask_inside_p(lx2,ly2,lz2,lelv)
      integer mask_cage_p(lx2,ly2,lz2,lelv)
      common /physalis_masks_u/ mask_inside_u,mask_cage_u
      common /physalis_masks_p/ mask_inside_p,mask_cage_p
      integer es_cut(lelv),es_e,es_i,es_j
      real es_mark(lx1,ly1,lz1,lelv)
      common /es_geom_i/ es_cut
      common /es_geom_r/ es_mark
      do es_e=1,nelv
         do es_j=1,ly1
         do es_i=1,lx1
            if (es_mark(es_i,es_j,1,es_e).gt.0.5d0.and.
     $          mask_inside_u(es_i,es_j,1,es_e).ne.1)
     $          mask_cage_u(es_i,es_j,1,es_e)=1
         enddo
         enddo
c        P_N-P_(N-2) pressure is discontinuous across elements.
c        No free velocity in the two analytical patch elements:
c        remove ALL their pressure correction rows via existing
c        Stage23 cage lifting, rather than leaving a zero Schur block.
         if (es_cut(es_e).ne.0) then
            do es_j=1,ly2
            do es_i=1,lx2
               mask_inside_p(es_i,es_j,1,es_e)=0
               mask_cage_p(es_i,es_j,1,es_e)=1
            enddo
            enddo
         endif
      enddo
      return
      end

      subroutine es_poly_targets
      include 'SIZE'
      include 'TOTAL'
      real u_bc_cage(lx1,ly1,lz1,lelv)
      real v_bc_cage(lx1,ly1,lz1,lelv)
      real w_bc_cage(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ u_bc_cage,v_bc_cage,w_bc_cage
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      real es_mark(lx1,ly1,lz1,lelv)
      common /es_geom_r/ es_mark
      real es_cv(@NV@),es_cp(@NP@),es_z,es_r,es_uz,es_ur
      integer es_i,es_j,es_e
      call es_fit_coeff(es_cv,es_cp)
      do es_e=1,nelv
      do es_j=1,ly1
      do es_i=1,lx1
         if (es_mark(es_i,es_j,1,es_e).lt.0.5d0) cycle
         es_z=(xm1(es_i,es_j,1,es_e)-phys_zp)/phys_a
         es_r=ym1(es_i,es_j,1,es_e)/phys_a
         call es_poly_vel(es_z,es_r,es_cv,es_uz,es_ur)
         u_bc_cage(es_i,es_j,1,es_e)=es_uz
         v_bc_cage(es_i,es_j,1,es_e)=es_ur
         w_bc_cage(es_i,es_j,1,es_e)=0.0d0
      enddo
      enddo
      enddo
      return
      end

      subroutine es_poly_pressure
      include 'SIZE'
      include 'TOTAL'
      real p_bc_cage(lx2,ly2,lz2,lelv)
      common /physalis_bc_p/ p_bc_cage
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      integer es_cut(lelv),es_e,es_i,es_j
      common /es_geom_i/ es_cut
      real es_cv(@NV@),es_cp(@NP@),es_z,es_r,es_p,es_shift
      call es_fit_coeff(es_cv,es_cp)
      do es_e=1,nelv
         if (es_cut(es_e).eq.0) cycle
         do es_j=1,ly2
         do es_i=1,lx2
            es_z=(xm2(es_i,es_j,1,es_e)-phys_zp)/phys_a
            es_r=ym2(es_i,es_j,1,es_e)/phys_a
            call es_poly_press(es_z,es_r,es_cp,es_p)
            call physalis_sp_pressure_frame_shift
     $         (phys_a*es_r,0.0d0,phys_a*es_z,es_shift)
            p_bc_cage(es_i,es_j,1,es_e)=es_p+es_shift
         enddo
         enddo
      enddo
      return
      end
"""

GEOMETRY = r"""
      subroutine es_setup
c     The exact polynomial proof applies only to the verified affine
c     two-element patch [-a,0]x[0,a] and [0,a]x[0,a].
c     Refuse different geometry rather than silently missing the wall.
      include 'SIZE'
      include 'TOTAL'
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      integer es_cut(lelv),es_e,es_i,es_j,es_l,es_h,es_bad
      common /es_geom_i/ es_cut
      real es_mark(lx1,ly1,lz1,lelv)
      common /es_geom_r/ es_mark
      real es_left,es_right,es_low,es_high,es_x,es_y
      real es_tol,es_err,es_gerr
      logical es_done
      save es_done
      data es_done /.false./
      es_tol=1.0d-8
      if (ldim.ne.2.or..not.ifaxis.or.ifsplit.or.
     $    lx2.ne.lx1-2.or.lx1.ne.@LX1@) then
         if (nid.eq.0) write(6,*) 'ES FATAL wrong formulation'
         call exitt
      endif
      if (abs(phys_a-0.005d0).gt.1.0d-12.or.
     $    abs(phys_xp)+abs(phys_yp)+abs(phys_zp).gt.1.0d-12.or.
     $    abs(phys_up)+abs(phys_vp)+abs(phys_wp)+
     $    abs(phys_ox)+abs(phys_oy)+abs(phys_oz).gt.1.0d-12) then
         if (nid.eq.0) write(6,*) 'ES FATAL fixed sphere only'
         call exitt
      endif
      if (es_done) return
      call izero(es_cut,lelv)
      call rzero(es_mark,lx1*ly1*lz1*nelv)
      es_l=0
      es_h=0
      es_bad=0
      es_err=0.0d0
      do es_e=1,nelv
         es_left=xm1(1,1,1,es_e)/phys_a
         es_right=xm1(lx1,1,1,es_e)/phys_a
         es_low=ym1(1,1,1,es_e)/phys_a
         es_high=ym1(1,ly1,1,es_e)/phys_a
         if (abs(es_low).gt.es_tol.or.
     $       abs(es_high-1.0d0).gt.es_tol) cycle
         if (abs(es_left+1.0d0).lt.es_tol.and.
     $       abs(es_right).lt.es_tol) then
            es_cut(es_e)=-1
            es_l=es_l+1
         elseif (abs(es_left).lt.es_tol.and.
     $       abs(es_right-1.0d0).lt.es_tol) then
            es_cut(es_e)=1
            es_h=es_h+1
         else
            cycle
         endif
         if (.not.ifrzer(es_e)) es_bad=es_bad+1
c        Verify linear reference-to-physical maps at the actual
c        native GLL/GLJ and GL/GJ nodes, not output-file GLL values.
         do es_j=1,ly1
         do es_i=1,lx1
            es_x=es_left+0.5d0*(1.0d0+zgm1(es_i,1))
            es_y=0.5d0*(1.0d0+zam1(es_j))
            es_err=max(es_err,
     $        abs(xm1(es_i,es_j,1,es_e)/phys_a-es_x),
     $        abs(ym1(es_i,es_j,1,es_e)/phys_a-es_y))
            es_mark(es_i,es_j,1,es_e)=1.0d0
         enddo
         enddo
         do es_j=1,ly2
         do es_i=1,lx2
            es_x=es_left+0.5d0*(1.0d0+zgm2(es_i,1))
            es_y=0.5d0*(1.0d0+zam2(es_j))
            es_err=max(es_err,
     $        abs(xm2(es_i,es_j,1,es_e)/phys_a-es_x),
     $        abs(ym2(es_i,es_j,1,es_e)/phys_a-es_y))
         enddo
         enddo
      enddo
      es_l=iglsum(es_l,1)
      es_h=iglsum(es_h,1)
      es_bad=iglsum(es_bad,1)
      es_gerr=glmax(es_err,1)
      if (es_l.ne.1.or.es_h.ne.1.or.es_bad.ne.0.or.
     $    es_gerr.gt.es_tol) then
         if (nid.eq.0) write(6,*) 'ES FATAL geometry ',
     $        es_l,es_h,es_bad,es_gerr
         call exitt
      endif
c     Shared velocity nodes must receive identical prescribed targets.
      call dsop(es_mark,'MXA',lx1,ly1,lz1)
      if (nid.eq.0) write(6,*) 'ES AFFINE PATCH VERIFIED ',
     $     es_l,es_h,es_gerr
      es_done=.true.
      return
      end

      subroutine es_lagrange(es_n,es_nodes,es_x,es_l,es_d)
c     Product form evaluates endpoints without division by x-node.
      integer es_n,es_i,es_j,es_k
      real es_nodes(es_n),es_x,es_l(es_n),es_d(es_n)
      real es_prod,es_den
      do es_i=1,es_n
         es_l(es_i)=1.0d0
         es_d(es_i)=0.0d0
         do es_j=1,es_n
            if (es_i.eq.es_j) cycle
            es_l(es_i)=es_l(es_i)*(es_x-es_nodes(es_j))/
     $        (es_nodes(es_i)-es_nodes(es_j))
         enddo
         do es_k=1,es_n
            if (es_k.eq.es_i) cycle
            es_prod=1.0d0
            es_den=es_nodes(es_i)-es_nodes(es_k)
            do es_j=1,es_n
               if (es_j.eq.es_i.or.es_j.eq.es_k) cycle
               es_prod=es_prod*(es_x-es_nodes(es_j))/
     $          (es_nodes(es_i)-es_nodes(es_j))
            enddo
            es_d(es_i)=es_d(es_i)+es_prod/es_den
         enddo
      enddo
      return
      end
"""

AUDIT_HEAD = r"""
      subroutine es_audit(es_phase,es_u,es_v)
c     Noninvasive physical-coordinate interpolation of the ACTUAL
c     velocity arrays on both axis-adjacent elements, not Lamb values.
c     Every PCORR before/after and every completed timestep.
      include 'SIZE'
      include 'TOTAL'
      integer es_ns
      parameter(es_ns=131)
      character*(*) es_phase
      real es_u(lx1,ly1,lz1,lelv),es_v(lx1,ly1,lz1,lelv)
      integer es_cut(lelv)
      common /es_geom_i/ es_cut
      real u_bc_cage(lx1,ly1,lz1,lelv)
      real v_bc_cage(lx1,ly1,lz1,lelv)
      real w_bc_cage(lx1,ly1,lz1,lelv)
      common /physalis_bc_u/ u_bc_cage,v_bc_cage,w_bc_cage
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      real es_mu(es_ns),es_w(es_ns)
      real es_wx(lx1,es_ns),es_wy(ly1,es_ns)
      real es_dx(lx1,es_ns),es_dy(ly1,es_ns)
      real es_px(lx2,es_ns),es_py(ly2,es_ns)
      real es_nodesx(lx1),es_nodesy(ly1)
      real es_np_x(lx2),es_np_y(ly2),es_dummy(lx2)
      integer es_owner(es_ns)
      integer es_i,es_j,es_e,es_k,es_side,es_nloc,es_ng
      integer es_fu,es_fd
      real es_st,es_ct,es_wt,es_gwt,es_zwt,es_rwt
      real es_uz,es_ur,es_tz,es_tr,es_un,es_ut,es_tn,es_tt
      real es_n2,es_t2,es_mn,es_mt,es_flux,es_target
      real es_bn2,es_bt2,es_maxnode,es_pole,es_eq
      real es_gzz,es_gzr,es_grz,es_grr,es_div,es_pr
      real es_shear,es_visn,es_luz,es_lur,es_lup,es_lp
      real es_lun,es_lut,es_rho,es_nu,es_vis,es_rr
      character*80 es_fname
      logical es_cached,es_detail
      save es_cached,es_owner,es_wx,es_wy,es_dx,es_dy,
     $ es_px,es_py
      data es_cached /.false./
"""
AUDIT_BODY = r"""
      if (istep.le.0) return
      call es_setup
      if (.not.es_cached) then
         call izero(es_owner,es_ns)
         es_nloc=0
         do es_k=1,es_ns
            es_ct=es_mu(es_k)
            es_st=sqrt(max(0.0d0,1.0d0-es_ct*es_ct))
            es_side=1
            if (es_ct.lt.0.0d0) es_side=-1
            do es_e=1,nelv
               if (es_cut(es_e).ne.es_side) cycle
               es_owner(es_k)=es_e
               es_nloc=es_nloc+1
               do es_i=1,lx1
                  es_nodesx(es_i)=xm1(es_i,1,1,es_e)/phys_a
               enddo
               do es_j=1,ly1
                  es_nodesy(es_j)=ym1(1,es_j,1,es_e)/phys_a
               enddo
               do es_i=1,lx2
                  es_np_x(es_i)=xm2(es_i,1,1,es_e)/phys_a
               enddo
               do es_j=1,ly2
                  es_np_y(es_j)=ym2(1,es_j,1,es_e)/phys_a
               enddo
               call es_lagrange(lx1,es_nodesx,es_ct,
     $           es_wx(1,es_k),es_dx(1,es_k))
               call es_lagrange(ly1,es_nodesy,es_st,
     $           es_wy(1,es_k),es_dy(1,es_k))
               call es_lagrange(lx2,es_np_x,es_ct,
     $           es_px(1,es_k),es_dummy)
               call es_lagrange(ly2,es_np_y,es_st,
     $           es_py(1,es_k),es_dummy)
            enddo
         enddo
         es_ng=iglsum(es_nloc,1)
         if (es_ng.ne.es_ns) then
            if (nid.eq.0) write(6,*) 'ES FATAL sample count ',es_ng
            call exitt
         endif
         es_cached=.true.
      endif
      es_detail=es_phase.eq.'FINAL'.and.
     $ (istep.eq.1.or.mod(istep,10000).eq.0.or.lastep.eq.1)
      es_n2=0.0d0
      es_t2=0.0d0
      es_mn=0.0d0
      es_mt=0.0d0
      es_flux=0.0d0
      es_bn2=0.0d0
      es_bt2=0.0d0
      es_pole=0.0d0
      es_eq=0.0d0
      es_maxnode=0.0d0
      es_rho=max(abs(param(1)),1.0d-30)
      es_vis=abs(param(2))
      es_nu=es_vis/es_rho
      if (es_detail) then
         write(es_fname,'("es_native_r",I5.5,"_t",I6.6,".dat")')
     $      nid,istep
         open(newunit=es_fd,file=es_fname,status='replace')
         write(es_fd,'(A)')
     $    '# step id mu w un ut lamb_un lamb_ut p lamb_p '//
     $    'shear normal_traction div uz ur gzz gzr grz grr'
      endif
      do es_e=1,nelv
         if (es_cut(es_e).eq.0) cycle
         do es_j=1,ly1
         do es_i=1,lx1
            es_maxnode=max(es_maxnode,
     $       abs(es_u(es_i,es_j,1,es_e)-
     $           u_bc_cage(es_i,es_j,1,es_e)),
     $       abs(es_v(es_i,es_j,1,es_e)-
     $           v_bc_cage(es_i,es_j,1,es_e)))
         enddo
         enddo
      enddo
      do es_k=1,es_ns
         es_e=es_owner(es_k)
         if (es_e.eq.0) cycle
         es_ct=es_mu(es_k)
         es_st=sqrt(max(0.0d0,1.0d0-es_ct*es_ct))
         es_uz=0.0d0
         es_ur=0.0d0
         es_tz=0.0d0
         es_tr=0.0d0
         es_gzz=0.0d0
         es_gzr=0.0d0
         es_grz=0.0d0
         es_grr=0.0d0
         do es_j=1,ly1
         do es_i=1,lx1
            es_wt=es_wx(es_i,es_k)*es_wy(es_j,es_k)
            es_uz=es_uz+es_wt*es_u(es_i,es_j,1,es_e)
            es_ur=es_ur+es_wt*es_v(es_i,es_j,1,es_e)
            es_tz=es_tz+es_wt*u_bc_cage(es_i,es_j,1,es_e)
            es_tr=es_tr+es_wt*v_bc_cage(es_i,es_j,1,es_e)
            if (es_detail) then
               es_zwt=es_dx(es_i,es_k)*es_wy(es_j,es_k)/phys_a
               es_rwt=es_wx(es_i,es_k)*es_dy(es_j,es_k)/phys_a
               es_gzz=es_gzz+es_zwt*es_u(es_i,es_j,1,es_e)
               es_gzr=es_gzr+es_rwt*es_u(es_i,es_j,1,es_e)
               es_grz=es_grz+es_zwt*es_v(es_i,es_j,1,es_e)
               es_grr=es_grr+es_rwt*es_v(es_i,es_j,1,es_e)
            endif
         enddo
         enddo
         es_un=es_ct*es_uz+es_st*es_ur
         es_ut=-es_st*es_uz+es_ct*es_ur
         es_tn=es_ct*es_tz+es_st*es_tr
         es_tt=-es_st*es_tz+es_ct*es_tr
         es_gwt=0.5d0*es_w(es_k)
         es_n2=es_n2+es_gwt*es_un**2
         es_t2=es_t2+es_gwt*es_ut**2
         es_bn2=es_bn2+es_gwt*es_tn**2
         es_bt2=es_bt2+es_gwt*es_tt**2
         es_flux=es_flux+es_gwt*es_un
         es_mn=max(es_mn,abs(es_un))
         es_mt=max(es_mt,abs(es_ut))
         if (es_k.eq.129.or.es_k.eq.131)
     $      es_pole=max(es_pole,abs(es_un),abs(es_ut))
         if (es_k.eq.130)
     $      es_eq=max(es_eq,abs(es_un),abs(es_ut))
         if (es_detail) then
            es_pr=0.0d0
            do es_j=1,ly2
            do es_i=1,lx2
               es_pr=es_pr+es_px(es_i,es_k)*es_py(es_j,es_k)*
     $              pr(es_i,es_j,1,es_e)
            enddo
            enddo
            es_shear=es_vis*(2*es_ct*es_st*(es_grr-es_gzz)+
     $        (es_ct**2-es_st**2)*(es_gzr+es_grz))
            es_visn=2*es_vis*(es_ct**2*es_gzz+
     $        es_st**2*es_grr+es_ct*es_st*(es_gzr+es_grz))
            if (es_st.gt.1.0d-12) then
               es_div=es_gzz+es_grr+es_ur/(phys_a*es_st)
            else
               es_div=es_gzz+2*es_grr
            endif
            call s35ad_axisym8_vel(phys_a*es_st,0.0d0,
     $         phys_a*es_ct,phys_a,phys_a,es_nu,
     $         es_lur,es_lup,es_luz)
            call s35ad_axisym8_press(phys_a*es_st,0.0d0,
     $         phys_a*es_ct,phys_a,phys_a,es_lp)
            es_lun=es_ct*es_luz+es_st*es_lur
            es_lut=-es_st*es_luz+es_ct*es_lur
            write(es_fd,'(2I9,1x,1p17e24.15)')
     $        istep,es_k,es_ct,es_w(es_k),es_un,es_ut,
     $        es_lun,es_lut,es_pr,es_lp,es_shear,es_visn-es_pr,
     $        es_div,es_uz,es_ur,es_gzz,es_gzr,es_grz,es_grr
         endif
      enddo
      if (es_detail) close(es_fd)
      es_n2=glsum(es_n2,1)
      es_t2=glsum(es_t2,1)
      es_bn2=glsum(es_bn2,1)
      es_bt2=glsum(es_bt2,1)
      es_flux=glsum(es_flux,1)
      es_mn=glmax(es_mn,1)
      es_mt=glmax(es_mt,1)
      es_pole=glmax(es_pole,1)
      es_eq=glmax(es_eq,1)
      es_maxnode=glmax(es_maxnode,1)
      if (nid.eq.0) then
         open(newunit=es_fu,file='es_surface_history.dat',
     $     status='unknown',position='append')
         write(es_fu,'(A,1x,I9,1x,1p11e24.15)')
     $     es_phase,istep,time,sqrt(es_n2),sqrt(es_t2),
     $     es_mn,es_mt,es_flux,sqrt(es_bn2),sqrt(es_bt2),
     $     es_maxnode,es_pole,es_eq
         close(es_fu)
      endif
      return
      end
"""

NATIVE_EXTRACT = r"""
      subroutine es_native_extract(es_n,es_mu,es_rs,
     $ es_outz,es_outr,es_outp)
c     Native GLL/GLJ velocity and GL/GJ pressure on verified affine
c     rectangles. Corrects the known GLL-only findpts sampling risk.
c     This is the HN3 coefficient sampling operation, not wall forcing.
      include 'SIZE'
      include 'TOTAL'
      integer es_n
      real es_mu(es_n),es_rs,es_outz(es_n),es_outr(es_n),
     $ es_outp(es_n)
      integer es_owner(48),es_i,es_j,es_e,es_k,es_count,es_bad
      real es_wx(lx1,48),es_wy(ly1,48)
      real es_px(lx2,48),es_py(ly2,48)
      real es_xn(lx1),es_yn(ly1),es_xp(lx2),es_yp(ly2)
      real es_d1(lx1),es_d2(lx2),es_work(48)
      real es_a,es_b,es_c,es_d,es_x,es_y,es_xq,es_yq
      real es_xref,es_yref,es_tol,es_err,es_gerr,es_w
      real es_saved_rs
      logical es_cached
      save es_cached,es_owner,es_wx,es_wy,es_px,es_py
      save es_saved_rs
      data es_cached /.false./
      if (es_n.ne.48) then
         if (nid.eq.0) write(6,*) 'ES FATAL extraction count'
         call exitt
      endif
      if (es_cached) then
         if (abs(es_rs-es_saved_rs).gt.1.0d-13) then
            if (nid.eq.0) write(6,*) 'ES FATAL changed sample radius'
            call exitt
         endif
      else
         call izero(es_owner,es_n)
         es_bad=0
         es_err=0.0d0
         es_tol=1.0d-12
         do es_k=1,es_n
            es_xq=es_rs*es_mu(es_k)
            es_yq=es_rs*sqrt(max(0.0d0,1.0d0-es_mu(es_k)**2))
            es_count=0
            do es_e=1,nelv
               es_a=xm1(1,1,1,es_e)
               es_b=xm1(lx1,1,1,es_e)
               es_c=ym1(1,1,1,es_e)
               es_d=ym1(1,ly1,1,es_e)
               if (es_xq.lt.es_a-es_tol.or.
     $             es_xq.gt.es_b+es_tol.or.
     $             es_yq.lt.es_c-es_tol.or.
     $             es_yq.gt.es_d+es_tol) cycle
               es_count=es_count+1
               es_owner(es_k)=es_e
               do es_j=1,ly1
               do es_i=1,lx1
                  es_xref=zgm1(es_i,1)
                  es_yref=zgm1(es_j,2)
                  if (ifrzer(es_e)) es_yref=zam1(es_j)
                  es_x=es_a+(es_b-es_a)*0.5d0*(1.0d0+es_xref)
                  es_y=es_c+(es_d-es_c)*0.5d0*(1.0d0+es_yref)
                  es_err=max(es_err,
     $              abs(xm1(es_i,es_j,1,es_e)-es_x),
     $              abs(ym1(es_i,es_j,1,es_e)-es_y))
               enddo
               enddo
               do es_j=1,ly2
               do es_i=1,lx2
                  es_xref=zgm2(es_i,1)
                  es_yref=zgm2(es_j,2)
                  if (ifrzer(es_e)) es_yref=zam2(es_j)
                  es_x=es_a+(es_b-es_a)*0.5d0*(1.0d0+es_xref)
                  es_y=es_c+(es_d-es_c)*0.5d0*(1.0d0+es_yref)
                  es_err=max(es_err,
     $              abs(xm2(es_i,es_j,1,es_e)-es_x),
     $              abs(ym2(es_i,es_j,1,es_e)-es_y))
               enddo
               enddo
               do es_i=1,lx1
                  es_xn(es_i)=xm1(es_i,1,1,es_e)
               enddo
               do es_j=1,ly1
                  es_yn(es_j)=ym1(1,es_j,1,es_e)
               enddo
               do es_i=1,lx2
                  es_xp(es_i)=xm2(es_i,1,1,es_e)
               enddo
               do es_j=1,ly2
                  es_yp(es_j)=ym2(1,es_j,1,es_e)
               enddo
               call es_lagrange(lx1,es_xn,es_xq,
     $          es_wx(1,es_k),es_d1)
               call es_lagrange(ly1,es_yn,es_yq,
     $          es_wy(1,es_k),es_d1)
               call es_lagrange(lx2,es_xp,es_xq,
     $          es_px(1,es_k),es_d2)
               call es_lagrange(ly2,es_yp,es_yq,
     $          es_py(1,es_k),es_d2)
            enddo
            es_count=iglsum(es_count,1)
            if (es_count.ne.1) es_bad=es_bad+1
         enddo
         es_gerr=glmax(es_err,1)
         if (es_bad.ne.0.or.es_gerr.gt.1.0d-10) then
            if (nid.eq.0) write(6,*) 'ES FATAL sample geometry ',
     $        es_bad,es_gerr
            call exitt
         endif
         es_saved_rs=es_rs
         es_cached=.true.
         if (nid.eq.0) write(6,*) 'ES NATIVE HN3 SAMPLING ',
     $     es_n,es_rs,es_gerr
      endif
      call rzero(es_outz,es_n)
      call rzero(es_outr,es_n)
      call rzero(es_outp,es_n)
      do es_k=1,es_n
         es_e=es_owner(es_k)
         if (es_e.eq.0) cycle
         do es_j=1,ly1
         do es_i=1,lx1
            es_w=es_wx(es_i,es_k)*es_wy(es_j,es_k)
            es_outz(es_k)=es_outz(es_k)+es_w*vx(es_i,es_j,1,es_e)
            es_outr(es_k)=es_outr(es_k)+es_w*vy(es_i,es_j,1,es_e)
         enddo
         enddo
         do es_j=1,ly2
         do es_i=1,lx2
            es_w=es_px(es_i,es_k)*es_py(es_j,es_k)
            es_outp(es_k)=es_outp(es_k)+es_w*pr(es_i,es_j,1,es_e)
         enddo
         enddo
      enddo
      call gop(es_outz,es_work,'+  ',es_n)
      call gop(es_outr,es_work,'+  ',es_n)
      call gop(es_outp,es_work,'+  ',es_n)
      return
      end
"""

# Native-extraction control at original radius separates changes from q and patch.
CASES.insert(1,("E00N_P6_S1_NATIVE_Q114",6,1.14,"S1"))
CASES.extend([
 ("E13_P6_LAMB_PATCH_Q160",6,1.60,"L"),
 ("E14_P6_LAMB_PATCH_Q180",6,1.80,"L"),
 ("E15_P12_LAMB_PATCH_Q160",12,1.60,"L"),
])

def patch_source(usr,ind,N,q,kind,native):
    if usr.count("r_sample_over_a = 1.14000000")!=2:
        raise ValueError("unexpected extraction-radius anchors")
    usr=usr.replace("r_sample_over_a = 1.14000000",
                    f"r_sample_over_a = {q:.8f}")
    usr=once(usr,"      call stage9_seed_velocity_bc",
             "      call es_setup\n"+
             ("      call es_patch_masks\n" if kind!="S1" else "")+
             "      call stage9_seed_velocity_bc")
    if kind!="S1":
        # Restrict change of topology validation to the actual mode-1008 branch.
        a,b,r=section(usr,"physalis_build_gll_cage")
        anchor="                  if (n_cage_p_g.le.0 .or.\n     $                max_rp_over_a.ge.1.0) then"
        if r.count(anchor)!=2: raise ValueError("pressure topology anchors")
        r=r.replace(anchor,"                  if (n_cage_p_g.le.0) then",1)
        # The new patch contains all pressure DOFs on both rectangles.
        # The geometry/extraction gate is a deliberate hard failure.
        r=once(r,"         if (sample_gap_h.lt.0.15) then",
               """         if (sample_gap_h.lt.0.15d0) then
            if (nid.eq.0) write(6,*) 'ES FATAL extraction overlap ',
     $          max_ru_over_a,r_sample_over_a,sample_gap_h
            call exitt
         endif
         if (sample_gap_h.lt.0.15) then""")
        usr=usr[:a]+r+usr[b:]
        if kind!="L":
            a,b,r=section(usr,"s35bd_direct_exterior_velocity_cage")
            r=once(r,"      call physalis_update_velocity_cage_residual",
                   "      call es_poly_targets\n      call physalis_update_velocity_cage_residual")
            usr=usr[:a]+r+usr[b:]
        a,b,r=section(usr,"physalis_reconstruct_pressure_cage")
        # Avoid evaluating singular continuation at any new patch P node.
        r=once(r,"      integer s35e,s35i,s35j,s35k,s35nt",
               "      integer s35e,s35i,s35j,s35k,s35nt\n"
               "      integer es_cut(lelv)\n      common /es_geom_i/ es_cut")
        r=once(r,"      do s35e=1,nelv",
               "      do s35e=1,nelv\n         if (es_cut(s35e).ne.0) cycle")
        r=once(r,"\n      return\n      end\n",
               "\n      call es_poly_pressure\n      return\n      end\n")
        usr=usr[:a]+r+usr[b:]
    if native:
        a,b,r=section(usr,"s35ad_axisym8_update")
        k=r.index("      s35ltot=lx1*ly1*lz1*nelt")
        l=r.index("\n      s35pbar=0.0",k)
        r=r[:k]+"""      call es_native_extract(s35ng,s35gx,s35rs,
     $     s35uz,s35ur,s35pp)
"""+r[l:]
        usr=usr[:a]+r+usr[b:]
    # Preserve the existing userchk diagnostics and add native surface audit.
    a,b,r=section(usr,"userchk")
    r=once(r,"c     Stock Nek5000 Physalis port: no LPM particle solver is called.",
           "      if (istep.gt.0) call es_audit('FINAL',vx,vy)\n"+
           "c     Stock Nek5000 Physalis port: no LPM particle solver is called.")
    usr=usr[:a]+r+usr[b:]
    ind=once(ind,"      call q6d_vel('PCORR_BEFORE',ux,uy,uz)",
             "      call q6d_vel('PCORR_BEFORE',ux,uy,uz)\n"
             "      call es_audit('BEFORE',ux,uy)")
    ind=once(ind,"      call q6d_vel('PCORR_AFTER',ux,uy,uz)",
             "      call q6d_vel('PCORR_AFTER',ux,uy,uz)\n"
             "      call es_audit('AFTER',ux,uy)")
    k=ind.lower().index("subroutine s1_divaudit")
    ind=ind[:k]+once(ind[k:],"      if (istep.gt.100) return",
                     "c     ES: keep S1DIV for the entire run.")
    # More independent surface points than the extraction quadrature.
    x,w=leggauss(128)
    x=np.r_[x,-1.,0.,1.]; w=np.r_[w,0.,0.,0.]
    added=GEOMETRY.replace("@LX1@",str(N+1))
    added+=AUDIT_HEAD+data_array("es_mu",[fnum(v) for v in x])
    added+=data_array("es_w",[fnum(v) for v in w])+AUDIT_BODY
    if native: added+=NATIVE_EXTRACT
    met={}
    if kind!="S1":
        poly,met=fit_fortran(N,kind); added+=poly
    for line in added.splitlines():
        if line and line[0].lower() not in ("c","!","*") and len(line)>72:
            raise ValueError("fixed form line too long: "+line)
    usr+="\n"+added
    return usr,ind,met

def patch_size(s,N):
    s,n=re.subn(r"(?m)^      parameter \(lx1=7\).*$",
        f"      parameter (lx1={N+1})   ! P={N}",s)
    if n!=1: raise ValueError("unexpected SIZE lx1")
    s,n=re.subn(r"(?m)^      parameter \(lxd=14\).*$",
        f"      parameter (lxd={2*(N+1)})   ! legacy 2*lx1 workspace",s)
    if n!=1: raise ValueError("unexpected SIZE lxd")
    return s


# F-series: fixed P6; no forcing, no multiplier, no post-solve overwrite.
F_CONFIG = {
 "F00_S1_Q160": ("S1",.01,"legacy",0),
 "F01_LAMB_PIN_CLOSURE": ("L",.01,"pin",0),
 "F02_LAMB_FULL_PRESSURE": ("L",.01,"full",0),
 "F03_POLY_PIN_CLOSURE": ("B",.01,"pin",0),
 "F04_POLY_FULL_PRESSURE": ("B",.01,"full",0),
 "F05_MOMENTUM_FIT": ("M",.01,"full",0),
 "F06_MOMENTUM_RELAX": ("M",.001,"full",0),
 "F07_MOMENTUM_RAMP": ("M",.01,"full",1),
 "F08_POLY_RELAX": ("B",.001,"full",0),
 "F09_LAMB_RELAX": ("L",.001,"full",0),
}
CASES=[(name,6,1.60,c[0]) for name,c in F_CONFIG.items()]
_old_fit_maps=fit_maps
def _mul(a,b):
    c={}
    for (i,j),v in a.items():
        for (k,l),w in b.items(): c[i+k,j+l]=c.get((i+k,j+l),0)+v*w
    return {k:v for k,v in c.items() if v}
def _der(a,axis):
    return {(i-(axis==0),j-(axis==1)):v*(i if axis==0 else j)
            for (i,j),v in a.items() if (i if axis==0 else j)}
def _add(*aa):
    c={}
    for a in aa:
        for k,v in a.items(): c[k]=c.get(k,0)+v
    return {k:v for k,v in c.items() if v}
def _scale(a,k): return {p:k*v for p,v in a.items()}
def _shift(a,j): return {(i,k+j):v for (i,k),v in a.items()}
def _eval(a,z,r):
    return sum((v*z**i*r**j for (i,j),v in a.items()),np.zeros_like(z))
def _lap(a,radial):
    return _add(_der(_der(a,0),0),_der(_der(a,1),1),
                _shift(_der(a,1),-1),_scale(_shift(a,-2),-1) if radial else {})
def momentum_matrices(z,r,vp,pp):
    g={(2,0):1,(0,2):1,(0,0):-1}
    v=[]
    for i,j in vp:
        psi=_mul(_mul(g,g),{(i,2*j+2):1})
        uz=_shift(_der(psi,1),-1)
        ur=_scale(_shift(_der(psi,0),-1),-1)
        v.append(np.stack([_eval(_lap(uz,False),z,r),
                           _eval(_lap(ur,True),z,r)],-1))
    p=[{(i,0):1} for i in range(4)]+[_mul(g,{(i,2*j):1}) for i,j in pp]
    pm=[np.stack([_eval(_der(a,0),z,r),_eval(_der(a,1),z,r)],-1) for a in p]
    return np.stack(v,-1),np.stack(pm,-1)

def fit_maps(N,kind):
    vp,pp,V,P,met=_old_fit_maps(N,"B" if kind=="M" else kind)
    if kind!="M": return vp,pp,V,P,met
    # A regular finite polynomial cannot in general reproduce the exact
    # exterior Lamb Stokes solution. Fit a joint *approximate* Stokes residual
    # in dimensionless variables, preserving the original wall pressure modes.
    x,w=leggauss(48); z,r=np.meshgrid(x,(x+1)/2,indexing="ij")
    wt=np.outer(w,w/2)*r
    keep=z*z+r*r>=1; z,r,wt=z[keep],r[keep],wt[keep]
    wt=wt/wt.sum(); sw=np.repeat(np.sqrt(wt),2)
    nv=len(vp); npb=P.shape[0]; nt=npb-4
    A=v_basis(z,r,vp).reshape(-1,nv)*sw[:,None]
    B=p_basis(z,r,pp)*np.sqrt(wt)[:,None]
    L,G=momentum_matrices(z,r,vp,pp)
    L=L.reshape(-1,nv)*sw[:,None]
    G=G.reshape(-1,npb)*sw[:,None]
    # Retain wall pressure P[:4]; add a small prior to limit interior excursions.
    # Weights are explicitly research choices, not fitted CFD parameters.
    wm=.01; wp=1.; prior=.03
    X=np.vstack([np.c_[A,np.zeros((len(A),nt))],
                 np.c_[np.zeros((len(B),nv)),wp*B[:,4:]],
                 wm*np.c_[L,-G[:,4:]],
                 prior*np.eye(nv+nt)])
    yy=[]
    for k in range(6):
        c=np.zeros((3,2)); c.flat[k]=1
        exact=lamb_unit(z,r,c)
        yy.append(np.r_[(exact[:,:2].ravel()*sw),
              wp*(exact[:,2]*np.sqrt(wt)-B[:,:4]@P[:4,k]),
              wm*G[:,:4]@P[:4,k],prior*np.r_[V[:,k],P[4:,k]]])
    M,cond=solve_map(X,np.array(yy).T)
    VN=M[:nv]; PN=np.vstack([P[:4],M[nv:]])
    cv=np.array([[-336.68618616,517.69451341],[517.27414123,-134.32526806],
                 [-198.12995886,21.28241222]]).ravel()*.02
    # Stokes residual scaled with nu U/a^2; pressure unit rho*(nu/a)^2
    def res(v,p): return float(np.linalg.norm((L@v-G@p)@cv))
    met.update(fit="M",joint_condition=cond,momentum_weight=wm,
               prior_weight=prior,old_dimensionless_stokes_residual=res(V,P),
               new_dimensionless_stokes_residual=res(VN,PN),
               old_exterior_velocity_rms_same_grid=float(np.linalg.norm(A@V@cv-
                    lamb_unit(z,r,cv.reshape(3,2))[:,:2].ravel()*sw)),
               offline_exterior_velocity_rms=float(np.linalg.norm(A@VN@cv-
                    lamb_unit(z,r,cv.reshape(3,2))[:,:2].ravel()*sw)))
    # old metadata for B cannot be interpreted as the new M fit.
    for key in list(met):
        if key.startswith("offline_") and key!="offline_exterior_velocity_rms":
            met.pop(key)
    mu,_=leggauss(769)
    wall=v_basis(mu,np.sqrt(1-mu*mu),vp)@VN
    met["offline_surface_unit_basis_max"]=float(np.max(abs(wall)))
    return vp,pp,VN,PN,met

_old_patch_source=patch_source
def patch_source(usr,ind,N,q,kind,native):
    # Per-case configuration is set by prepare. The wrapper reuses the actual
    # E-series source anchors and native surface diagnostics.
    name=_ACTIVE_CASE
    _,beta,closure,ramp=F_CONFIG[name]
    su,si,met=_old_patch_source(usr,ind,N,q,kind,native)
    # Keep legacy coefficient relaxation unchanged; change only the live HN3 update.
    if su.count("      beta_coeff       = 0.01000000")!=1:
        raise ValueError("unexpected baseline beta_coeff")
    # Log raw & committed HN3 coefficients at every update, including startup.
    a,b,r=section(su,"s35ad_axisym8_update")
    r=once(r,"      integer s35i,s35n,s35ltot,s35nf,s35nfg,s35fu",
              "      integer s35i,s35n,s35ltot,s35nf,s35nfg,s35fu\n"
              "      integer fseq\n      save fseq\n      data fseq /0/")
    if ramp:
        r=once(r,"         s35blend=beta_coeff",
                 f"         s35blend={beta:.8f}d0*min(1.0d0,\n"
                 "     $       0.1d0+0.9d0*float(istep)/5000.0d0)")
    else:
        r=once(r,"         s35blend=beta_coeff",
                 f"         s35blend={beta:.8f}d0")
    r=once(r,"      if (nid.eq.0 .and.\n     $   (istep.eq.1 .or. mod(istep,1000).eq.0)) then",
             """      if (nid.eq.0) then
         fseq=fseq+1
         open(newunit=s35fu,file='f_coeff_history.dat',
     $      status='unknown',position='append')
         do s35n=1,3
            write(s35fu,'(3I10,1x,1p6e24.15)')
     $         istep,fseq,s35n,time,s35blend,
     $         s35pr8(s35n),s35fr8(s35n),
     $         s35p8(s35n),s35f8(s35n)
         enddo
         close(s35fu)
      endif
      if (nid.eq.0 .and.
     $   (istep.eq.1 .or. mod(istep,1000).eq.0)) then""")
    su=su[:a]+r+su[b:]
    if closure=="pin":
        # Fully locked velocity elements have structurally zero pressure
        # correction rows. Keep original Pin-S1 TARGET on its nodes, but
        # close ALL remaining patch rows with the existing analytic lift.
        # This is not a literal original-pressure-mask experiment.
        a,b,r=section(su,"es_patch_masks")
        r=once(r,"      integer es_cut(lelv),es_e,es_i,es_j",
              "      integer es_cut(lelv),es_e,es_i,es_j\n"
              "      integer f_pin(lx2,ly2,lz2,lelv)\n"
              "      common /f_pin_i/ f_pin")
        r=once(r,"               mask_inside_p(es_i,es_j,1,es_e)=0",
              "               f_pin(es_i,es_j,1,es_e)=\n"
              "     $            mask_cage_p(es_i,es_j,1,es_e)\n"
              "               mask_inside_p(es_i,es_j,1,es_e)=0")
        su=su[:a]+r+su[b:]
        a,b,r=section(su,"es_poly_pressure")
        r=once(r,"      integer es_cut(lelv),es_e,es_i,es_j",
              "      integer es_cut(lelv),es_e,es_i,es_j\n"
              "      integer f_pin(lx2,ly2,lz2,lelv)\n"
              "      common /f_pin_i/ f_pin")
        r=once(r,"            call physalis_sp_pressure_frame_shift",
              """            if (f_pin(es_i,es_j,1,es_e).eq.1) then
               if (es_z**2+es_r**2.le.1.0d-20) then
                  if (nid.eq.0) write(6,*) 'F FATAL Pin origin'
                  call exitt
               endif
               call s35ad_axisym8_press(phys_a*es_r,0.0d0,
     $              phys_a*es_z,phys_a*sqrt(es_z**2+es_r**2),
     $              phys_a,es_p)
            endif
            call physalis_sp_pressure_frame_shift""")
        su=su[:a]+r+su[b:]
    met.update(beta=beta,pressure_closure=closure,relaxation_ramp=bool(ramp))
    return su,si,met

def prepare(src,out):
    src=src.resolve(); out=out.resolve()
    if any(c.isspace() for c in str(out)): raise ValueError("Nek build path contains whitespace")
    if out.exists(): raise FileExistsError(out)
    for f,h in SOURCE_HASHES.items():
        if not (src/f).is_file(): raise FileNotFoundError(src/f)
        if sha(src/f)!=h:
            raise ValueError(f"A03 archive source mismatch: {f}. Refusing unreviewed input.")
    required=["set.slurm","makenek","prepare_mesh.sh","postprocess_Q6_diag.py",
              "README_Q6_Diagnostic.md","STAGE12"]
    for f in required:
        if not (src/f).is_file(): raise FileNotFoundError(src/f)
    sl=(src/"set.slurm").read_text()
    if not re.search(r"(?m)^#SBATCH --ntasks=16\s*$",sl): raise ValueError("need 16-rank launcher")
    if not re.search(r"(?m)^#SBATCH --ntasks-per-node=16\s*$",sl): raise ValueError("need 16 tasks per node")
    if not re.search(r"(?m)^#SBATCH --nodes=1\s*$",sl): raise ValueError("need one node")
    usr=(src/"set.usr").read_text(); ind=(src/"ACTIVE_CORE_BK/core/induct.f").read_text()
    prepared=[]
    # Construct/validate all source patches before creating the output tree.
    for name,N,q,kind in CASES:
        global _ACTIVE_CASE
        _ACTIVE_CASE=name
        native=True
        su,si,met=patch_source(usr,ind,N,q,kind,native)
        sz=patch_size((src/"SIZE").read_text(),N)
        prepared.append((name,N,q,kind,native,su,si,sz,met))
    out.mkdir(parents=True)
    manifest=[]
    for name,N,q,kind,native,su,si,sz,met in prepared:
        d=out/name; d.mkdir()
        for f in src.iterdir():
            if f.is_file() and (f.name in {"SIZE","STAGE12","makenek","makefile"} or
                 f.suffix in {".sh",".py",".box",".re2",".ma2",".map",".rea",
                              ".usr",".par",".slurm",".h",".inc",".md",".cfg",".txt"}):
                shutil.copy2(f,d/f.name)
        shutil.copytree(src/"ACTIVE_CORE_BK/core",d/"ACTIVE_CORE_BK/core",
                        symlinks=False)
        (d/"set.usr").write_text(su)
        (d/"SIZE").write_text(sz)
        (d/"ACTIVE_CORE_BK/core/induct.f").write_text(si)
        # Verify SIZE has not been overwritten by the existing mesh helper.
        run=once(sl,"bash ./prepare_mesh.sh","""bash ./prepare_mesh.sh
grep -Eq '^[[:space:]]*parameter[[:space:]]*\\(lx1=%d\\)' SIZE || fail "mesh helper changed P"
grep -Eq '^[[:space:]]*parameter[[:space:]]*\\(lpmin=16\\)' SIZE || fail "mesh helper changed MPI layout"
sha256sum -c ES_INPUT_SHA256.txt || fail "prepared source changed"
"""%(N+1))
        run=run.replace("echo \"Q6D: cold start P6, 16 MPI, steps=40000, dt=2e-5\"",
                        f'echo "ES: {name}, 16 MPI, steps=40000, dt=2e-5"')
        run=once(run,'test -f drag.dat || fail "missing drag.dat"',
                 '''test -f es_surface_history.dat || fail "missing exact surface history"
awk '$1=="FINAL" {n++; if ($2!=n) bad=1} END{exit !(n==40000&&!bad)}' es_surface_history.dat || fail "incomplete FINAL steps"
test -f es_native_r00000_t040000.dat || fail "missing final native diagnostic"
test -f set0.f00004 || fail "missing final field"
printf 'CFD_COMPLETE\\n' > ES_RUN_STATUS.txt
test -f drag.dat || fail "missing drag.dat"''')
        # Shared third-party tree was a prior build-failure source. Serialize
        # builds within this F campaign; release the lock BEFORE MPI run.
        # Other campaigns must not mutate the same dependency tree concurrently.
        run=once(run,"echo N | bash ./makenek set","""command -v flock >/dev/null || fail "flock missing"
(
  flock -x 9
  echo N | bash ./makenek set
) 9>"$NEK_BASE/.f_physalis_build.lock"
""".rstrip())
        run=once(run,'cd "$case_dir"\n\nif command -v module',
                 'cd "$case_dir"\n'
                 'printf "STARTED\\n" > F_RUN_STATUS.txt\n'
                 'trap \'rc=$?; printf "EXIT_CODE=%s\\n" "$rc" >> F_RUN_STATUS.txt\' EXIT\n'
                 '\nif command -v module')
        run=run.replace("#SBATCH --nodes=1",
                        "#SBATCH --job-name="+name+"\n#SBATCH --nodes=1",1)
        # Keep old postprocessor, but distinguish a Python error from CFD completion.
        run=run.replace('exit 3\n}', 'printf "Q6_POSTPROCESS_FAILED\\n" >> ES_RUN_STATUS.txt\n}')
        # Private tree: existing launcher builds against bundled patched core.
        (d/"set.slurm").write_text(run)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        (d/"ES_INPUT_SHA256.txt").write_text("".join(
            f"{sha(d/f)}  {f}\n" for f in
            ("set.usr","set.par","SIZE","ACTIVE_CORE_BK/core/induct.f",
             "ACTIVE_CORE_BK/core/navier1.f","ACTIVE_CORE_BK/core/bdry.f",
             "ACTIVE_CORE_BK/core/planx.f")))
        meta=dict(case=name,P=N,q_over_a=q,fit=kind,native_hn3_sampling=native,
                  mpi_ranks=16,numSteps=40000,dt=2e-5,
                  analytical_patch=kind!="S1",source=str(src),fit_audit=met,
                  pressure_note=("All pressure rows in both analytical elements "
                                 "prescribed through existing Stage23 lift."
                                 if kind!="S1" else "A03 pressure topology unchanged."),
                  status="RESEARCH_CANDIDATE_NOT_VALIDATED",
                  f_config=F_CONFIG[name],
                  f_note=("Pin targets retained, all patch pressure rows closed" if F_CONFIG[name][2]=="pin" else
                          "HN3 relaxation ramp; not inner CFD iterations" if F_CONFIG[name][3] else
                          "HN3 relaxation only; legacy beta unchanged"))
        (d/"ES_META.json").write_text(json.dumps(meta,indent=2))
        manifest.append(meta)
        print("READY",name,met,flush=True)
    (out/"manifest.json").write_text(json.dumps(manifest,indent=2))
    names=" ".join(x[0] for x in CASES)
    submit="""#!/bin/bash
set -uo pipefail
cd "$(dirname "$0")"
touch jobs.tsv
failed=0
for c in %s; do
  if grep -q "^${c}[[:space:]]" jobs.tsv; then
     echo "SKIP already submitted: $c"; continue
  fi
  if [[ -e "$c/nek5000" || -e "$c/es_surface_history.dat" ]]; then
     echo "REFUSE nonfresh case: $c" >&2; failed=1; continue
  fi
  if jid=$(cd "$c" && sbatch --parsable set.slurm); then
     printf '%%s\\t%%s\\n' "$c" "$jid" | tee -a jobs.tsv
  else
     echo "SUBMISSION FAILED: $c" >&2; failed=1
  fi
done
exit "$failed"
"""%names
    (out/"submit_all.sh").write_text(submit)
    (out/"submit_all.sh").chmod(0o755)
    subprocess.run(["bash","-n",str(out/"submit_all.sh")],check=True)
    print(f"Prepared {len(CASES)} independent 16-MPI cases in {out}")

def analyze(root):
    rows=[]; hist_rows=[]; detail_rows=[]
    for name,N,q,kind in CASES:
        d=root/name; f=d/"es_surface_history.dat"
        row=dict(case=name,P=N,q_over_a=q,fit=kind,
                 status="MISSING_HISTORY",final_steps=0)
        if not f.exists(): rows.append(row); continue
        final=[]; before=[]; after=[]; parse_bad=0
        for line in f.read_text().splitlines():
            a=line.split()
            if len(a)!=13 or a[0] not in ("FINAL","BEFORE","AFTER"):
                parse_bad+=1; continue
            try:
                step=int(a[1]); z=list(map(float,a[2:]))
                if not np.all(np.isfinite(z)): raise ValueError("nonfinite")
            except ValueError:
                parse_bad+=1; continue
            x=[step]+z
            {"FINAL":final,"BEFORE":before,"AFTER":after}[a[0]].append(x)
        row["parse_bad"]=parse_bad; row["final_steps"]=len(final)
        if not final: rows.append(row); continue
        F=np.asarray(final)
        complete=(len(F)==40000 and np.array_equal(F[:,0],np.arange(1,40001))
                  and np.max(abs(F[:,1]-F[:,0]*2e-5))<1e-8)
        row.update(status="CFD_COMPLETE" if complete and parse_bad==0 and
                   (d/"ES_RUN_STATUS.txt").exists() else "INCOMPLETE_OR_REVIEW",
                   final_step=int(F[-1,0]), final_time=F[-1,1],
                   final_un_rms=F[-1,2],final_ut_rms=F[-1,3],
                   final_un_mse=F[-1,2]**2,final_ut_mse=F[-1,3]**2,
                   final_un_L2=F[-1,2]*math.sqrt(4*math.pi*.005**2),
                   final_ut_L2=F[-1,3]*math.sqrt(4*math.pi*.005**2),
                   final_un_max=F[-1,4],final_ut_max=F[-1,5],
                   peak_final_un_rms=F[:,2].max(),peak_final_ut_rms=F[:,3].max(),
                   peak_final_un_max=F[:,4].max(),peak_final_ut_max=F[:,5].max(),
                   peak_final_pole=F[:,10].max(),peak_final_equator=F[:,11].max(),
                   final_net_flux=4*math.pi*.005**2*F[-1,6],
                   final_target_trace_un=F[-1,7],final_target_trace_ut=F[-1,8],
                   final_cut_target_difference=F[-1,9],
                   n_before=len(before),n_after=len(after))
        if before and after:
            B,A=np.asarray(before),np.asarray(after)
            if B.shape==A.shape and np.array_equal(B[:,0],A[:,0]):
                row["pcorr_peak_rms_change_n"]=np.max(abs(A[:,2]-B[:,2]))
                row["pcorr_peak_rms_change_t"]=np.max(abs(A[:,3]-B[:,3]))
                row["pcorr_peak_after_un"]=A[:,2].max()
                row["pcorr_peak_after_ut"]=A[:,3].max()
        # Do not claim exact proof from 128 quadrature samples.
        row["all_final_sampled_wall_goal"]=bool(complete and
            max(F[:,2].max(),F[:,3].max())<=1e-6 and
            max(F[:,4].max(),F[:,5].max())<=1e-5)
        for x in final:
            hist_rows.append(dict(case=name,step=int(x[0]),time=x[1],un_rms=x[2],
                ut_rms=x[3],un_max=x[4],ut_max=x[5],mean_un=x[6],
                target_un_rms=x[7],target_ut_rms=x[8],cut_target_max=x[9],
                pole_max=x[10],equator_max=x[11]))
        # Actual native surface pressure and gradients at all checkpoints.
        bystep={}
        for ff in sorted(d.glob("es_native_r*_t*.dat")):
            for line in ff.read_text().splitlines():
                if not line.strip() or line.startswith("#"): continue
                a=line.split()
                if len(a)!=19: raise ValueError(f"{ff}: invalid native row")
                step,i=map(int,a[:2]); vals=list(map(float,a[2:]))
                if not np.all(np.isfinite(vals)): raise ValueError(f"{ff}: nonfinite")
                if i in bystep.setdefault(step,{}): raise ValueError(f"duplicate {name} {step} {i}")
                bystep[step][i]=vals
        for step,pts in sorted(bystep.items()):
            if set(pts)!=set(range(1,132)): raise ValueError(f"incomplete {name} {step}")
            V=np.array([pts[i] for i in range(1,132)])
            w=V[:,1]/2
            if abs(w.sum()-1)>1e-10: raise ValueError("bad quadrature")
            pg=V[:,6]-np.dot(w,V[:,6]); lp=V[:,7]-np.dot(w,V[:,7])
            if step==int(F[-1,0]):
                row["native_surface_pressure_gf_rms"]=np.sqrt(np.dot(w,pg**2))
                row["native_surface_pressure_lamb_gf_diff_rms"]=np.sqrt(np.dot(w,(pg-lp)**2))
                row["native_surface_shear_rms"]=np.sqrt(np.dot(w,V[:,8]**2))
                row["native_surface_divergence_rms"]=np.sqrt(np.dot(w,V[:,10]**2))
                row["native_lamb_un_rms"]=np.sqrt(np.dot(w,V[:,4]**2))
                row["native_lamb_ut_rms"]=np.sqrt(np.dot(w,V[:,5]**2))
                row["native_final_un_rms_crosscheck"]=np.sqrt(np.dot(w,V[:,2]**2))
                row["native_final_ut_rms_crosscheck"]=np.sqrt(np.dot(w,V[:,3]**2))
            for i,v in enumerate(V):
                detail_rows.append(dict(case=name,step=step,id=i+1,
                    theta_deg=math.degrees(math.acos(np.clip(v[0],-1,1))),weight=v[1],
                    un=v[2],ut=v[3],un_squared=v[2]**2,ut_squared=v[3]**2,
                    lamb_un=v[4],lamb_ut=v[5],p=v[6],p_lamb=v[7],
                    p_gaugefree=pg[i],p_lamb_gaugefree=lp[i],shear=v[8],
                    normal_traction_gaugefree=v[9]+np.dot(w,V[:,6]),
                    divergence=v[10],uz=v[11],ur=v[12],gzz=v[13],
                    gzr=v[14],grz=v[15],grr=v[16]))
        cf=d/"f_coeff_history.dat"
        if cf.exists():
            try:
                C=np.loadtxt(cf,ndmin=2)
                if C.shape[1]!=9 or not np.isfinite(C).all():
                    raise ValueError("bad coefficient history")
                # columns step, update sequence, mode, time, beta, rawP, rawF, commitP, commitF
                row["coeff_updates"]=len(np.unique(C[:,1]))
                row["peak_abs_raw_coeff"]=float(np.max(abs(C[:,5:7])))
                row["peak_abs_committed_coeff"]=float(np.max(abs(C[:,7:9])))
                row["peak_abs_raw_minus_commit"]=float(np.max(abs(C[:,5:7]-C[:,7:9])))
                row["last_beta"]=float(C[-1,4])
            except Exception as exc:
                row["coeff_audit_error"]=str(exc)
        if before and after:
            row["peak_before_cut_target_difference"]=float(np.max(np.asarray(before)[:,9]))
            row["peak_after_cut_target_difference"]=float(np.max(np.asarray(after)[:,9]))
        rows.append(row)
    def write(name,data):
        if not data: return
        keys=list(dict.fromkeys(k for r in data for k in r))
        with (root/name).open("w",newline="") as f:
            writer=csv.DictWriter(f,fieldnames=keys); writer.writeheader(); writer.writerows(data)
    write("ES_COMPARISON.csv",rows); write("ES_FINAL_HISTORY.csv",hist_rows)
    write("ES_NATIVE_SURFACE.csv",detail_rows)
    for r in rows: print(r["case"],r["status"],r.get("final_step"),
                          r.get("final_un_rms"),r.get("final_ut_rms"))
    print("No acceptance claim: inspect continuity, extraction fit, pressure/stress and BF errors.")

def collect(root,dest,fields):
    if dest.exists(): raise FileExistsError(dest)
    with tarfile.open(dest,"w:gz") as tf:
        for f in root.iterdir():
            if f.is_file() and f.suffix in {".csv",".json",".tsv",".sh"}:
                tf.add(f,arcname=root.name+"/"+f.name)
        for name,*_ in CASES:
            d=root/name
            if not d.exists(): continue
            for f in d.iterdir():
                if not f.is_file(): continue
                if (f.suffix in {".dat",".out",".err",".log",".csv",".json",".par",".usr",".slurm",".txt"}
                    or f.name=="SIZE" or (fields and re.fullmatch(r"set0\.f\d+",f.name))):
                    tf.add(f,arcname=root.name+"/"+name+"/"+f.name)
            for fn in ("navier1.f","induct.f","bdry.f","planx.f"):
                f=d/"ACTIVE_CORE_BK/core"/fn
                if f.exists(): tf.add(f,arcname=root.name+"/"+name+"/ACTIVE_CORE_BK/core/"+fn)
    print(dest)

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["prepare","analyze","collect","selftest"])
    p.add_argument("--source",type=Path,default=Path("STAGE1_FULL_RUNS/A03_CONSISTENT"))
    p.add_argument("--out",type=Path,default=Path("F_COUPLING_FULL_RUNS"))
    p.add_argument("--archive",type=Path,default=Path("F_COUPLING_FULL_RESULTS.tar.gz"))
    p.add_argument("--fields",action="store_true")
    a=p.parse_args()
    if a.action=="prepare": prepare(a.source,a.out)
    elif a.action=="analyze": analyze(a.out)
    elif a.action=="collect": collect(a.out,a.archive,a.fields)
    else:
        for N,kind in sorted(set((x[1],x[3]) for x in CASES if x[3]!="S1")):
            _,_,_,_,m=fit_maps(N,kind); print(json.dumps(m))
if __name__=="__main__": main()
