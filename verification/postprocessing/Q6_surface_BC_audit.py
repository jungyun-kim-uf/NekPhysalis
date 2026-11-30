#!/usr/bin/env python3
"""
U20 NekPhysalis fixed-sphere surface boundary-condition audit.

Independently evaluates:
  (1) saved background SEM velocity on the geometrical surface s=a;
  (2) production axisymmetric Lamb reconstruction from the SAME time-step
      'stage35AD_signature.dat' coefficient record (P_n, Phi_n);
  (3) BF P24 SEM reference surface velocity, pressure, and traction.

All surface integrals are made using GL in mu=cos(theta), so:
    int f dOmega = 2*pi*sum(w_mu*f);
    int f dS     = a*a * int f dOmega.

The handwritten int f dtheta dphi (without sin(theta)) is ALSO reported
under *_flat_angle_* keys, but is NOT a surface area integral.

CAVEATS:
  * The NP global SEM trace inside/near the particle is not automatically
    identical to the physically reconstructed Lamb velocity.
  * Lamb surface no-slip is analytically completed; near-zero results alone
    do NOT prove independent coupling correctness.
  * The one-instant quantity 0.5*|u|^2 is NOT turbulence kinetic energy.
    Multi-snapshot fluctuation 'TKE' is reported as a temporal proxy and is
    not a converged turbulent kinetic-energy statistic.
  * Pressure comparisons subtract each method's surface area mean (gauge).
  * BF and NP final snapshots may be from different physical times.
  * This script does not change or rerun the Nek5000 simulation.
"""
from __future__ import annotations

import argparse
import configparser
import csv
import json
import math
import re
import zipfile
from xml.sax.saxutils import escape
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import Legendre,leggauss

# Self-contained native XUP reader and SEM interpolation.
# Nek prepost_map maps axis-adjacent GLJ data to GLL before field output.

def gll(n):
    """Legendre–Gauss–Lobatto nodes and barycentric differentiation matrix."""
    if n<2:raise ValueError('GLL requires at least two points')
    degree = n - 1
    # Real Newton iteration avoids spurious complex companion-matrix roots
    # in some NumPy/LAPACK builds at the BF reference's high order.
    nodes=-np.cos(np.pi*np.arange(n)/degree)
    if n>2:
        dpoly=Legendre.basis(degree).deriv()
        ddpoly=dpoly.deriv()
        for _ in range(60):
            correction=dpoly(nodes[1:-1])/ddpoly(nodes[1:-1])
            nodes[1:-1]-=correction
            if np.max(np.abs(correction))<8*np.finfo(float).eps:break
        else:raise RuntimeError(f'GLL roots did not converge for n={n}')
    nodes[0]=-1.;nodes[-1]=1.
    if np.any(np.diff(nodes)<=0):raise RuntimeError(f'Invalid GLL node ordering for n={n}')
    weights = np.empty(n)
    for j in range(n):
        weights[j] = 1. / np.prod(nodes[j] - np.delete(nodes, j))
    diff = nodes[:, None] - nodes[None, :]
    np.fill_diagonal(diff, 1.)
    D = (weights[None, :] / weights[:, None]) / diff
    np.fill_diagonal(D, 0.)
    np.fill_diagonal(D, -D.sum(axis=1))
    return nodes, weights, D



def read_nek_2d_xup(path):
    """Read standard single-file 4-/8-byte Nek5000 field XUP.

    Reject unsupported layouts rather than interpreting them incorrectly.
    """
    with Path(path).open("rb") as fp:
        header = fp.read(132).decode("ascii", "replace")
        fields = header.split()
        if len(fields) < 13 or fields[0] != "#std":
            raise ValueError("Unexpected Nek binary header: " + repr(header))
        wd = int(fields[1])
        nx, ny, nz = map(int, fields[2:5])
        nel, nfile = map(int, fields[5:7])
        time = float(fields[7].replace("D", "E"))
        step = int(fields[8])
        fileid = int(fields[9])
        nfiles = int(fields[10])
        variables = fields[11]
        if wd not in (4,8) or nx != ny or nz != 1 or variables != "XUP":
            raise ValueError(f"Require 2D square-grid XUP, got nx={nx},ny={ny},nz={nz},var={variables}")
        if nfiles != 1 or fileid != 0 or nfile != nel:
            raise ValueError("Multifile/partial element output unsupported; combine files first.")
        endian_test = fp.read(4)
        if len(endian_test) != 4:
            raise ValueError("Truncated endianness tag")
        import struct
        if math.isclose(struct.unpack("<f", endian_test)[0],6.54321,rel_tol=1.e-5):
            order = "<"
        elif math.isclose(struct.unpack(">f", endian_test)[0],6.54321,rel_tol=1.e-5):
            order = ">"
        else:
            raise ValueError("Invalid Nek5000 byte-order tag.")
        mapping = np.fromfile(fp, dtype=np.dtype(order+"i4"), count=nel)
        if len(mapping)!=nel or len(np.unique(mapping))!=nel:
            raise ValueError("Bad/truncated element map")
        dtype = np.dtype(order + ("f4" if wd==4 else "f8"))
        raw = np.fromfile(fp, dtype=dtype, count=5*nel*nx*ny)
        if raw.size != 5*nel*nx*ny:
            raise ValueError(f"Truncated XUP data: {raw.size} values")
    # XUP: per element, two coordinate arrays, two velocity arrays,
    # one pressure array, all stored with Fortran index order.
    a = raw.reshape((5*nel, nx*ny))
    def twofield(k):
        part = a[2*k*nel:2*(k+1)*nel]
        return np.stack([
            np.stack([part[2*e+c].reshape((nx,ny),order="F").astype(float)
                      for c in range(2)],axis=0)
            for e in range(nel)],axis=0)
    coords = twofield(0)
    vel = twofield(1)
    pres = np.stack([a[4*nel+e].reshape((nx,ny),order="F").astype(float)
                     for e in range(nel)],axis=0)
    z, radius = coords[:,0], coords[:,1]
    if z.min() >= z.max() or radius.min() < -1e-8 or not np.isfinite(coords).all():
        raise ValueError("Implausible physical coordinate range; check field layout.")
    return {"z":z, "R":radius, "uz":vel[:,0], "ur":vel[:,1],
            "p":pres, "step":step, "time":time, "n":nx, "nel":nel,
            "word_bytes":wd,
            "element_ids":mapping.tolist(), "header":header}



def deriv_ref(f, D):
    return D @ f, f @ D.T



def lagrange_at(t, nodes, weights, D):
    ix = int(np.argmin(np.abs(nodes-t)))
    if abs(nodes[ix]-t) < 1e-12:
        L = np.zeros(len(nodes))
        L[ix] = 1.
        return L, D[ix].copy()
    q = weights/(t-nodes)
    L = q/q.sum()
    S = np.sum(L/(t-nodes))
    deriv = L*(S - 1./(t-nodes))
    return L, deriv



def coordinate_roundoff_tolerance(field,bounds):
    """Eight source-precision epsilons at each element's coordinate scale.

    Float32 XUP coordinates may place the nominal analytic wall a fraction
    of an ulp outside a saved face. This is NOT a finite surface offset.
    """
    eps=np.finfo(np.float32 if field.get('word_bytes',8)==4 else np.float64).eps
    scale=np.maximum(np.max(np.abs(bounds),axis=-1),1e-30)
    return 8*eps*scale


class LocalSEM:
    def __init__(self, field, nodal, margin=1e-8):
        self.field=field
        self.nodal=nodal
        self.margin=margin
        self.nodes,self.weights,self.D=gll(field["n"])
        z=field["z"];r=field["R"]
        self.bounds=np.c_[z.min((1,2)),z.max((1,2)),r.min((1,2)),r.max((1,2))]
        self.centers=np.c_[(self.bounds[:,0]+self.bounds[:,1])/2.,
                          (self.bounds[:,2]+self.bounds[:,3])/2.]
        self.roundoff_tolerance=coordinate_roundoff_tolerance(field,self.bounds)
        self.nfailed=0

    def inverse(self, e, zz, rr):
        Z=self.field["z"][e]; R=self.field["R"][e]
        bn=self.bounds[e]
        scale=max(float(np.max(np.abs(bn))),1e-30)
        solve_tol=64*np.finfo(float).eps*scale
        xi=float(np.clip(2*(zz-bn[0])/max(bn[1]-bn[0],1e-14)-1,-.9,.9))
        eta=float(np.clip(2*(rr-bn[2])/max(bn[3]-bn[2],1e-14)-1,-.9,.9))
        # Coarse coordinate mapping may be rotated, so restart at center if needed.
        for restart in range(2):
            if restart: xi=eta=0.
            for _ in range(22):
                l,dl=lagrange_at(xi,self.nodes,self.weights,self.D)
                m,dm=lagrange_at(eta,self.nodes,self.weights,self.D)
                z0=float(l@Z@m);r0=float(l@R@m)
                f=np.array([z0-zz,r0-rr])
                if max(abs(f))<=solve_tol: break
                j=np.array([[dl@Z@m,l@Z@dm],
                            [dl@R@m,l@R@dm]])
                try: delta=np.linalg.solve(j,f)
                except np.linalg.LinAlgError: break
                if not np.all(np.isfinite(delta)): break
                xi-=float(delta[0]);eta-=float(delta[1])
                if max(abs(xi),abs(eta))>4: break
            # Recompute after the last Newton update (the old residual was stale).
            if not np.isfinite([xi,eta]).all() or max(abs(xi),abs(eta))>1+1e-5:
                continue
            l=lagrange_at(xi,self.nodes,self.weights,self.D)[0]
            m=lagrange_at(eta,self.nodes,self.weights,self.D)[0]
            residual=max(abs(float(l@Z@m)-zz),abs(float(l@R@m)-rr))
            excess=max(abs(xi),abs(eta))-1
            if residual<=8*solve_tol and excess<=1e-5:
                if excess<=0:return xi,eta
                # Accept only extensions smaller than coordinate storage error,
                # with an independent small reference-coordinate cap. The target
                # (z,R) remains unchanged; it is never replaced by s=a+epsilon.
                lc=lagrange_at(float(np.clip(xi,-1,1)),self.nodes,self.weights,self.D)[0]
                mc=lagrange_at(float(np.clip(eta,-1,1)),self.nodes,self.weights,self.D)[0]
                distance=np.hypot(float(lc@Z@mc)-zz,float(lc@R@mc)-rr)
                if distance<=self.roundoff_tolerance[e]:return xi,eta
        return None

    def get(self, z,r, fields):
        z=float(z);r=float(r)
        b=self.bounds
        padding=self.margin+self.roundoff_tolerance
        ix=np.nonzero((z>=b[:,0]-padding)&(z<=b[:,1]+padding)&
                      (r>=b[:,2]-padding)&(r<=b[:,3]+padding))[0]
        # Map may not be axis aligned. Checking bounding boxes is conservative.
        if len(ix)==0: self.nfailed+=1; return None
        ix=sorted(ix,key=lambda e:np.sum((self.centers[e]-[z,r])**2))
        for e in ix:
            uv=self.inverse(e,z,r)
            if uv is None:continue
            xi,eta=uv
            lx=lagrange_at(xi,self.nodes,self.weights,self.D)[0]
            ly=lagrange_at(eta,self.nodes,self.weights,self.D)[0]
            lc=lagrange_at(float(np.clip(xi,-1,1)),self.nodes,self.weights,self.D)[0]
            mc=lagrange_at(float(np.clip(eta,-1,1)),self.nodes,self.weights,self.D)[0]
            result={"element_global_id":self.field["element_ids"][e],
                    "local_element":e+1,"xi":xi,"eta":eta,
                    "boundary_distance":float(np.hypot(lc@self.field['z'][e]@mc-z,lc@self.field['R'][e]@mc-r)),
                    "coordinate_roundoff_tolerance":float(self.roundoff_tolerance[e])}
            for k in fields:
                value=self.field[k] if k in self.field else self.nodal[k]
                result[k]=float(lx@value[e]@ly)
            return result
        self.nfailed+=1
        return None



DEFAULT_NP_ROOT=Path(__file__).resolve().parent
DEFAULT_BF="/blue/bala1s/jungyun.kim/Nek5000-master/run/BF_S4_REPORT_CONVERGENCE_120CASES/02_polynomial_order_convergence_updated_dt/BF_Re100_P_24/set0.f00004"
GRAD=("uz_z","uz_R","ur_z","ur_R")
FIELDS=("uz","ur","p")+GRAD
RING_RADII=(1.,1.005,1.01,1.05,1.10,1.14,1.20,1.30)
INTERIOR_TOL=1e-12

def asfloat(s):
    return float(str(s).replace("D","E").replace("d","e"))

def write_csv(path,rows):
    path=Path(path);path.parent.mkdir(parents=True,exist_ok=True)
    if not rows:return
    cols=list(dict.fromkeys(k for row in rows for k in row))
    with path.open("w",newline="",encoding="utf-8") as f:
        w=csv.DictWriter(f,fieldnames=cols,extrasaction="ignore")
        w.writeheader()
        w.writerows({k:(v if not isinstance(v,(float,np.floating)) or np.isfinite(v) else "")
                     for k,v in row.items()} for row in rows)

def file_for_case(case,field_name):
    f=case/field_name
    if not f.is_file():
        raise FileNotFoundError(f"Required exact snapshot absent: {f}. "
                                "Do not silently substitute a different time.")
    return f

def case_for_order(root,p):
    matches=sorted(x for x in root.glob(f"P{p:02d}_U6400_HN3_GL048_S1S1_Q1140_*MPI") if x.is_dir())
    if len(matches)!=1:
        raise RuntimeError(f"Expected one P{p:02d} U20 case, found {matches}")
    return matches[0]


def check_case_parameters(case,p,args):
    """Reject a known P/N/material mismatch, without guessing missing settings."""
    info={}
    metadata=case/'CASE_META.json'
    if metadata.is_file():
        recorded=json.loads(metadata.read_text(encoding='utf-8-sig'))
        if 'P' in recorded and int(recorded['P'])!=p:
            raise ValueError(f'{metadata}: P differs from requested P{p}')
        harmonic=recorded.get('harmonic_degree_N')
        if harmonic is not None and int(harmonic)!=3:
            raise ValueError(f'{metadata}: this script implements production N=3, not N={harmonic}')
        info['case_metadata']=str(metadata)
        info['recorded_harmonic_degree_N']=harmonic
    par=case/'set.par'
    if par.is_file():
        config=configparser.ConfigParser(inline_comment_prefixes=('#',';'),interpolation=None)
        config.read(par,encoding='utf-8-sig')
        for key,expected in (('density',args.rho),('viscosity',args.mu_vis)):
            if config.has_option('VELOCITY',key):
                actual=asfloat(config.get('VELOCITY',key))
                info[key]=actual
                if actual>0 and not math.isclose(actual,expected,rel_tol=1e-8):
                    raise ValueError(f'{par}: {key}={actual} differs from audit value {expected}')
        if config.has_option('PROBLEMTYPE','swirl') and config.getboolean('PROBLEMTYPE','swirl'):
            raise ValueError(f'{par}: this audit requires no swirl')
        if config.has_option('PROBLEMTYPE','axiSymmetry') and not config.getboolean('PROBLEMTYPE','axiSymmetry'):
            raise ValueError(f'{par}: this audit requires axisymmetry')
    return info

def read_coeff_signature(case, step, time, strict=False):
    """Parse the actual U20 'stage35AD_signature.dat' writer at set.usr ~16414.

    # step time Unorm PmfNorm P1..P8 Phi1..Phi8
    """
    path=case/"stage35AD_signature.dat"
    if not path.is_file():
        if strict:raise FileNotFoundError(f"Missing Lamb-coefficient signature: {path}")
        return None,"SIGNATURE_NOT_FOUND"
    found=None
    with path.open(errors="replace") as h:
        for line in h:
            if not line.strip() or line.lstrip().startswith("#"): continue
            vals=line.split()
            if len(vals)<20:continue
            try:
                curr_step=int(vals[0])
                floats=np.array([asfloat(x) for x in vals[1:20]],float)
            except ValueError:continue
            if curr_step==step:found=floats
    if found is None:
        if strict:raise ValueError(f"No step {step} in {path}")
        return None,"STEP_NOT_IN_SIGNATURE"
    if abs(found[0]-time)>max(1e-7,1e-6*abs(time)):
        if strict:raise ValueError(f"Coefficient time {found[0]} vs field time {time}")
        return None,"COEFF_FIELD_TIME_MISMATCH"
    if not np.isfinite(found).all():
        raise ValueError(f"Nonfinite Lamb signature at step {step}: {path}")
    inactive=np.r_[found[6:11],found[14:19]]
    return {"step":step,"time":found[0],"norm_U":found[1],"norm_Pmf":found[2],
            "p8":found[3:11],"f8":found[11:19],
            "unused_modes_max_abs":float(np.max(np.abs(inactive))),
            "signature_path":str(path)},"MATCHED"

def y0_and_dtheta(n,mu):
    """Production s35ad_y0: normalized real Y_n0, dY/dtheta."""
    Pn=Legendre.basis(n)
    norm=np.sqrt((2*n+1)/(4*np.pi))
    pol=Pn(mu)
    Y=norm*pol
    dY=-norm*np.sqrt(np.maximum(0,1-mu*mu))*Pn.deriv()(mu)
    return Y,dY

def lamb_axisym8_at_radius(mu,s_over_a,p8,f8,a,nu,mu_vis):
    """Direct port of U20 's35ad_axisym8_vel/press' for n=1..3.

    Outputs: physical (u_z, u_R, p_tilde) at given spherical radius ratio.
    """
    mu=np.asarray(mu,dtype=float)
    if s_over_a<=0:raise ValueError("Lamb reconstruction requires s/a>0")
    rho=np.sqrt(np.maximum(0.,1.-mu**2))
    ur=np.zeros_like(mu)
    ut=np.zeros_like(mu)
    press=np.zeros_like(mu)
    r=s_over_a;ar=1./r
    for n in range(1,4):
        fn=float(n)
        y,dy=y0_and_dtheta(n,mu)
        au1=fn*(fn+3)/(2*(2*fn+3))*r**(n+1)
        au2=.25*fn*(fn-2)*r**(-n)
        au3=-.25*fn*fn*(2*fn+1)/(2*fn+3)*r**(-(n+2))
        pr=(au1/(fn+3)+au3/(-fn))*p8[n-1]
        pt=(au1+au3)/(fn*(fn+1))*p8[n-1]
        if n==2:pr-=.25*fn*r**(-n)*p8[n-1]
        else:
            pr+=(au2/(2-fn))*p8[n-1]
            pt+=(au2/(fn*(fn+1)))*p8[n-1]
        bu1=fn*(fn+1)*r**(n-1)
        bu2=.5*fn*(fn-2)*(2*fn+1)*r**(-n)
        bu3=-.5*fn*fn*(2*fn-1)*r**(-(n+2))
        fr=(bu1/(fn+1)+bu3/(-fn))*f8[n-1]
        ft=(bu1+bu3)/(fn*(fn+1))*f8[n-1]
        if n==2:fr-=.5*fn*(2*fn+1)*r**(-n)*f8[n-1]
        else:
            fr+=(bu2/(2-fn))*f8[n-1]
            ft+=(bu2/(fn*(fn+1)))*f8[n-1]
        ur+=(nu/a)*(pr+fr)*y
        ut+=(nu/a)*(pt+ft)*dy
        ap=(1-.5*fn*(2*fn-1)/(fn+1)*ar**(2*n+1))*r**n
        bp=-(fn*(2*fn-1)*(2*fn+1)/(fn+1))*ar**(n+1)
        press+=(ap*p8[n-1]+bp*f8[n-1])*y
    uz=ur*mu-ut*rho
    uR=ur*rho+ut*mu
    press=mu_vis*nu/a**2*press
    return {"uz":uz,"ur":uR,"p":press,"un":ur,"ut":ut}

def lamb_surface_radial_derivative(mu,p8,f8,a,nu,mu_vis,step=1e-4):
    """4th-order one-sided derivative, all samples s>=a (physically exterior)."""
    r=np.array([1+j*step for j in range(5)])
    un=np.stack([lamb_axisym8_at_radius(mu,x,p8,f8,a,nu,mu_vis)["un"] for x in r])
    ut=np.stack([lamb_axisym8_at_radius(mu,x,p8,f8,a,nu,mu_vis)["ut"] for x in r])
    coef=np.array([-25.,48.,-36.,16.,-3.])/(12.*a*step)
    return coef@un,coef@ut

def interpolate_native(field_path, z_arr, r_arr, region_radius):
    """Read saved field and interpolate velocity, pressure, and SEM gradients."""
    f=read_nek_2d_xup(field_path)
    D=gll(f["n"])[2]
    bounds=np.c_[f["z"].min((1,2)),f["z"].max((1,2)),
                 f["R"].min((1,2)),f["R"].max((1,2))]
    margin=2e-8*region_radius+coordinate_roundoff_tolerance(f,bounds)
    active=np.flatnonzero((bounds[:,1]>=np.min(z_arr)-margin)&
                           (bounds[:,0]<=np.max(z_arr)+margin)&
                           (bounds[:,2]<=np.max(r_arr)+margin)&
                           (bounds[:,3]>=np.min(r_arr)-margin))
    grad={key:np.full_like(f["uz"],np.nan) for key in GRAD}
    for e in active:
        Z=f["z"][e];R=f["R"][e]
        zs,zt=deriv_ref(Z,D);rs,rt=deriv_ref(R,D)
        J=zs*rt-zt*rs
        if (not np.isfinite(J).all() or np.min(np.abs(J))<1e-19
                or np.any(J*J.flat[0]<=0)):
            raise RuntimeError(f"Degenerate element {e} in {field_path}")
        for var in ("uz","ur"):
            fs,ft=deriv_ref(f[var][e],D)
            grad[var+"_z"][e]=(fs*rt-ft*rs)/J
            grad[var+"_R"][e]=(-fs*zt+ft*zs)/J
    locator=LocalSEM(f,grad,margin=2e-8*region_radius)
    values=np.full((len(z_arr),7),np.nan)
    metadata=[];extensions=[]
    for i,(z,r) in enumerate(zip(z_arr,r_arr)):
        v=locator.get(float(z),float(r),FIELDS)
        if v is not None:
            values[i]=[v[k] for k in FIELDS]
            if not np.isfinite(values[i]).all():
                raise ValueError(f"Nonfinite field/gradient at (z,R)=({z},{r}) in {field_path}")
            metadata.append((int(v["element_global_id"]),float(v["xi"]),float(v["eta"])))
            if max(abs(v['xi']),abs(v['eta']))>1:
                extensions.append(dict(element_global_id=int(v['element_global_id']),z_cm=float(z),R_cm=float(r),
                    reference_excess=float(max(abs(v['xi']),abs(v['eta']))-1),
                    boundary_distance_cm=v['boundary_distance'],coordinate_roundoff_tolerance_cm=v['coordinate_roundoff_tolerance']))
        else:metadata.append((None,None,None))
    # Precision-bounded polynomial extensions are reported explicitly.
    # Samples remain at the requested EXACT (z,R), without a radial shift.
    extrap=[max(abs(v[1]),abs(v[2]))-1 for v in metadata if v[0] is not None]
    meta={"field":str(field_path),"time":f["time"],"step":f["step"],
          "P":f["n"]-1,"elements":f["nel"],"active_elements":len(active),
          "n_points":len(z_arr),"located":int(np.isfinite(values[:,0]).sum()),
          "unlocated":int(np.isnan(values[:,0]).sum()),
          "count_tiny_reference_extrapolations":int(sum(x>0 for x in extrap)),
           "max_reference_excess":float(max([0]+extrap)),
           "coordinate_word_bytes":f.get('word_bytes',8),
           "extrapolation_rule":"Physical distance to the saved face <=8*source_dtype_eps*local_coordinate_scale; reference excess <=1e-5; no target coordinate change",
           "max_physical_extrapolation_distance_cm":max([0.]+[v['boundary_distance_cm'] for v in extensions]),
           "precision_bounded_extensions":extensions,
           "grid_note":"Saved XUP is on GLL (Nek prepost_map converts native axis GLJ before output)",
           "gradient_note":"Element-local velocity gradients; traction is a sampled trace, not a discrete wall-force operator"}
    return values,metadata,meta,f

def sample_native_with_grads(path, mu_grid, a, zc,rc, radii):
    zm=[]; rm=[]; lookup=[]
    sth=np.sqrt(np.maximum(0.,1-mu_grid**2))
    for sr in radii:
        for j,m in enumerate(mu_grid):
            zm.append(zc+a*sr*m);rm.append(rc+a*sr*sth[j])
            lookup.append((float(sr),j))
    values,elem,meta,full=interpolate_native(path,np.array(zm),np.array(rm),a*1.4)
    shaped=values.reshape(len(radii),len(mu_grid),len(FIELDS))
    meta['unlocated_by_radius']={str(sr):int(np.isnan(shaped[i,:,0]).sum()) for i,sr in enumerate(radii)}
    meta['unlocated_points']=[dict(s_over_a=sr,theta_deg=float(np.degrees(np.arccos(mu_grid[j]))),
                                  z_cm=zm[i*len(mu_grid)+j],R_cm=rm[i*len(mu_grid)+j])
                             for i,sr in enumerate(radii) for j in np.flatnonzero(np.isnan(shaped[i,:,0]))]
    return shaped,elem,meta,full

def surface_project(x,mu):
    """Project full 7-component field values onto surface normal/tangent."""
    uz,ur,p,uzz,uzR,urz,urR=np.moveaxis(x,-1,0)
    sn=np.sqrt(np.maximum(0.,1.-mu**2))
    un=uz*mu+ur*sn
    ut=-uz*sn+ur*mu
    return {"uz":uz,"ur":ur,"p":p,"un":un,"ut":ut,
            "speed_sq":uz**2+ur**2,"un_sq":un**2,"ut_sq":ut**2,
            "KE_instant":.5*(uz**2+ur**2),
            "uzz":uzz,"uzR":uzR,"urz":urz,"urR":urR}

def traction_sem(proj,mu,mu_vis,pgauge):
    sn=np.sqrt(np.maximum(0.,1-mu*mu))
    szz=-pgauge+2*mu_vis*proj["uzz"]
    sRR=-pgauge+2*mu_vis*proj["urR"]
    szR=mu_vis*(proj["uzR"]+proj["urz"])
    tz=szz*mu+szR*sn
    tR=szR*mu+sRR*sn
    return {"tn":tz*mu+tR*sn,"tt":-tz*sn+tR*mu,
            "tz":tz,"tR":tR}

def area_mean(v,w):
    return float(np.dot(w,v)/np.sum(w))

def rms(v,w):
    return float(np.sqrt(np.sum(w*v*v)/np.sum(w)))

def value_summary(proj,w,a,U,mu):
    un=np.asarray(proj["un"]);ut=np.asarray(proj["ut"])
    sq=un**2+ut**2
    return {"max_abs_un_cm_per_s":float(np.max(np.abs(un))),
            "rms_un_cm_per_s":rms(un,w),
            "max_abs_ut_cm_per_s":float(np.max(np.abs(ut))),
            "rms_ut_cm_per_s":rms(ut,w),
            "max_abs_un_over_U":float(np.max(np.abs(un))/U),
            "rms_un_over_U":rms(un,w)/U,
            "max_abs_ut_over_U":float(np.max(np.abs(ut))/U),
            "rms_ut_over_U":rms(ut,w)/U,
            "rms_speed_over_U":float(np.sqrt(np.dot(w,sq)/sum(w)))/U,
            "max_speed_over_U":float(np.sqrt(np.max(sq)))/U,
            "mean_un2_over_U2":area_mean(un*un,w)/U**2,
            "mean_ut2_over_U2":area_mean(ut*ut,w)/U**2,
            "mean_speed2_over_U2":area_mean(sq,w)/U**2,
            "mean_KE_instant_over_half_U2":area_mean(proj["KE_instant"],w)/(.5*U**2),
            "signed_flux_over_pi_a2_U":float(2*np.dot(w,un)/U),
            "absolute_flux_over_pi_a2_U":float(2*np.dot(w,np.abs(un))/U),
            "signed_flux_cm3_per_s":float(2*np.pi*a*a*np.dot(w,un)),
            "absolute_flux_cm3_per_s":float(2*np.pi*a*a*np.dot(w,np.abs(un))),
            "inward_flux_cm3_per_s":float(2*np.pi*a*a*np.dot(w,np.maximum(-un,0))),
            "outward_flux_cm3_per_s":float(2*np.pi*a*a*np.dot(w,np.maximum(un,0))),
            "inward_flux_over_pi_a2_U":float(2*np.dot(w,np.maximum(-un,0))/U),
            "outward_flux_over_pi_a2_U":float(2*np.dot(w,np.maximum(un,0))/U),
            "int_un2_dOmega_over_U2":float(2*np.pi*np.dot(w,un*un)/U**2),
            "int_ut2_dOmega_over_U2":float(2*np.pi*np.dot(w,ut*ut)/U**2),
            # User's handwritten angular form has no sin(theta).  Keep it
            # separate from the physically area-weighted dOmega/dS integral.
            "int_un2_flat_angle_over_U2":float(2*np.pi*np.dot(
                w/np.sqrt(np.maximum(1e-30,1.-mu**2)),un*un)/U**2),
            "int_ut2_flat_angle_over_U2":float(2*np.pi*np.dot(
                w/np.sqrt(np.maximum(1e-30,1.-mu**2)),ut*ut)/U**2),
            "int_un2_dS_cm4_per_s2":float(2*np.pi*a*a*np.dot(w,un*un)),
            "int_ut2_dS_cm4_per_s2":float(2*np.pi*a*a*np.dot(w,ut*ut)),
            "mean_KE_instant_cm2_per_s2":area_mean(proj["KE_instant"],w)}

def reference_comparison(p,pref,w,mu,a,U,mu_vis,
                         tr,reference_tr,lam=False,rho=1.):
    # Gauge: subtract *each* field's surface area mean independently.
    p0=p-area_mean(p,w)
    ref0=pref-area_mean(pref,w)
    pd=p0-ref0
    pd_rms=rms(pd,w)
    pref_rms=rms(ref0,w)
    dtn=tr["tn"]-reference_tr["tn"]
    dtt=tr["tt"]-reference_tr["tt"]
    norm_diff=np.sqrt(dtn**2+dtt**2)
    ref_norm=np.sqrt(reference_tr["tn"]**2+reference_tr["tt"]**2)
    s=np.sqrt(np.maximum(0,1-mu**2))
    wflat=w/s                 # exact change from dmu to dtheta
    return {"pressure_gaugefree_RMS":pd_rms,
            "pressure_gaugefree_relative_RMS_pct":float(100*pd_rms/pref_rms) if pref_rms>0 else np.nan,
            "pressure_Cp_gaugefree_RMS":float(pd_rms/(.5*rho*U**2)),
            "normal_traction_RMS_diff":rms(dtn,w),
            "tangential_traction_RMS_diff":rms(dtt,w),
            "normal_traction_max_abs_diff":float(np.max(np.abs(dtn))),
            "tangential_traction_max_abs_diff":float(np.max(np.abs(dtt))),
            "normal_traction_relative_L2_pct":100*rms(dtn,w)/rms(reference_tr["tn"],w) if rms(reference_tr["tn"],w)>0 else np.nan,
            "tangential_traction_relative_L2_pct":100*rms(dtt,w)/rms(reference_tr["tt"],w) if rms(reference_tr["tt"],w)>0 else np.nan,
            "traction_vector_RMS_diff":float(np.sqrt(area_mean(norm_diff**2,w))),
            "traction_vector_relative_L2_pct":float(100*np.sqrt(area_mean(norm_diff**2,w)/area_mean(ref_norm**2,w))) if area_mean(ref_norm**2,w)>0 else np.nan,
            "int_traction_mismatch_sq_dOmega":float(2*np.pi*np.dot(w,norm_diff**2)),
            "int_traction_mismatch_sq_dS":float(2*np.pi*a*a*np.dot(w,norm_diff**2)),
            "int_traction_mismatch_sq_flat_angle":float(2*np.pi*np.dot(wflat,norm_diff**2)),
            "int_pressure_mismatch_sq_dOmega":float(2*np.pi*np.dot(w,pd**2)),
            "int_pressure_mismatch_sq_flat_angle":float(2*np.pi*np.dot(wflat,pd**2)),
            "_pcenter":p0,"_pressure_difference":pd,"_traction_difference_sq":norm_diff**2,
            "_dtn":dtn,"_dtt":dtt}

def interior_nodal_stats(field,a,zc,rc,U):
    s=np.hypot(field["z"]-zc,field["R"]-rc)/a
    mask=s<1.-INTERIOR_TOL
    uz=field["uz"][mask];ur=field["ur"][mask]
    mag=np.hypot(uz,ur)/U
    rec={"interior_GLL_nodes":int(mask.sum()),
         "max_interior_speed_over_U":float(np.max(mag)) if len(mag) else np.nan,
         "rms_interior_speed_over_U":float(np.sqrt(np.mean(mag**2))) if len(mag) else np.nan,
         "fraction_interior_nodes_speed_gt_1e-3_U":float(np.mean(mag>1e-3)) if len(mag) else np.nan,
         "interpretation":"Unweighted GLL-node diagnostic (not physical fluid flow or volume quadrature)."}
    points={"z_over_a":((field["z"][mask]-zc)/a),
            "R_over_a":((field["R"][mask]-rc)/a),
            "speed_over_U":mag}
    return rec,points

def tke_proxy_at_surface(case,reference_step,reference_time,order,mu,a,zc,rc,U,mode,start_time=None):
    if mode=="off":
        return np.full(len(mu),np.nan),{"status":"NOT_REQUESTED","n_snapshots":0}
    paths=sorted(case.glob("set0.f[0-9][0-9][0-9][0-9][0-9]"))
    if len(paths)<2:
        return np.full(len(mu),np.nan),{"status":"INSUFFICIENT_SNAPSHOTS","n_snapshots":len(paths)}
    z=zc+a*mu;r=rc+a*np.sqrt(np.maximum(0,1-mu*mu))
    records=[];excluded=[]
    for path in paths:
        # Inspect the header before interpolation: exclude later restart files.
        with path.open("rb") as stream:
            header=stream.read(132).decode("ascii","replace").split()
        if len(header)<12:
            raise ValueError(f"Truncated temporal snapshot header: {path}")
        time=asfloat(header[7]);step=int(header[8])
        if not np.isfinite(time):raise ValueError(f"Nonfinite snapshot time: {path}")
        if time>reference_time+1e-9 or step>reference_step or (start_time is not None and time<start_time-1e-9):
            excluded.append(str(path));continue
        try:
            vals,_,meta,_=interpolate_native(path,z,r,a*1.3)
        except Exception as exc:
            return np.full(len(mu),np.nan),{"status":"FIELD_READ_ERROR","error":str(exc),"n_snapshots":len(records)}
        if meta["P"]!=order:
            raise ValueError(f"Temporal snapshot order mismatch in {path}: expected P{order}, got P{meta['P']}")
        if meta["unlocated"]:
            return np.full(len(mu),np.nan),{"status":"UNLOCATED_TIME_SERIES_SURFACE",
                            "field":str(path),"n_snapshots":len(records)}
        records.append((meta["time"],meta["step"],str(path),vals[:,:2]))
    records.sort(key=lambda x:x[0])
    times=[r[0] for r in records]
    if len(times)<2:
        return np.full(len(mu),np.nan),{"status":"INSUFFICIENT_SELECTED_SNAPSHOTS","n_snapshots":len(times),"excluded_files":excluded}
    if np.any(np.diff(times)<=1e-12):
        raise ValueError(f"Duplicate/restarted snapshot times in {case}; select one time history before computing variance")
    uu=np.stack([r[3] for r in records])
    mean=uu.mean(axis=0)
    tke=.5*np.mean(np.sum((uu-mean)**2,axis=-1),axis=0)
    return tke,{"status":"TEMPORAL_FLUCTUATION_PROXY_NOT_VALIDATED_TURBULENCE",
                 "times":times,"steps":[r[1] for r in records],"files":[r[2] for r in records],
                 "excluded_files":excluded,"n_snapshots":len(records),
                 "averaging":"Equally weighted snapshots (population variance), not time-weighted or a turbulence validation",
                 "note":"Requires statistical stationarity and adequate temporal sampling before interpreting as physical turbulent kinetic energy."}

def configure_plot_style():
    try:
        import matplotlib
        matplotlib.use("Agg")
        from matplotlib import font_manager
    except ImportError:
        print("matplotlib unavailable: numeric CSV/XLSX still generated; no figures")
        return False
    for base in (Path(__file__).resolve().parent/"plot_fonts",Path(__file__).resolve().parent.parent/"plot_fonts"):
        if base.is_dir():
            for path in base.rglob("*.ttf"):
                font_manager.fontManager.addfont(str(path))
    try:
        font_manager.findfont("Times New Roman",fallback_to_default=False)
        family="Times New Roman"
    except ValueError:
        family="STIXGeneral"
        print("Times New Roman unavailable: using STIXGeneral; copy ../plot_fonts for the original figure font")
    matplotlib.rcParams.update({"font.family":family,"mathtext.fontset":"stix",
        "font.size":22,"axes.labelsize":28,"axes.titlesize":30,
        "xtick.labelsize":22,"ytick.labelsize":22,"legend.fontsize":20,
        "figure.dpi":100,"savefig.dpi":260})
    return True


def plots_summary(rows,out):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:
        print("matplotlib not installed; CSVs still generated.")
        return
    specs=[
        ("max_abs_un_over_U","Max |normal velocity| / $U_\\infty$","Figure_Q6_max_penetration_vs_P.png"),
        ("rms_un_over_U","RMS normal velocity / $U_\\infty$","Figure_Q6_RMS_penetration_vs_P.png"),
        ("rms_ut_over_U","RMS tangential velocity / $U_\\infty$","Figure_Q6_RMS_slip_vs_P.png"),
        ("max_abs_ut_over_U","Max |tangential velocity| / $U_\\infty$","Figure_Q6_max_slip_vs_P.png"),
        ("mean_speed2_over_U2","Mean surface $|\\mathbf{u}|^2/U_\\infty^2$","Figure_Q6_speed_squared_vs_P.png"),
        ("absolute_flux_over_pi_a2_U","Absolute leakage flux / ($\\pi a^2 U_\\infty$)","Figure_Q6_absolute_leakage_vs_P.png"),
        ("int_un2_dOmega_over_U2","$\\int (u_n/U_\\infty)^2\\,d\\Omega$","Figure_Q6_normal_squared_integral_vs_P.png"),
        ("int_ut2_dOmega_over_U2","$\\int (u_t/U_\\infty)^2\\,d\\Omega$","Figure_Q6_tangential_squared_integral_vs_P.png"),
        ("int_un2_flat_angle_over_U2","Handwritten $\\int (u_n/U_\\infty)^2 d\\theta d\\phi$","Figure_Q6_normal_squared_flat_angle_vs_P.png"),
        ("int_ut2_flat_angle_over_U2","$\\int (u_t/U_\\infty)^2 d\\theta d\\phi$","Figure_Q6_tangential_squared_flat_angle_vs_P.png"),
        ("pressure_gaugefree_relative_RMS_pct","Gauge-free pressure RMS difference (%)","Figure_Q6_pressure_error_vs_P.png"),
        ("traction_vector_relative_L2_pct","Gauge-free traction-vector $L_2$ difference (%)","Figure_Q6_traction_error_vs_P.png"),
        ("normal_traction_RMS_diff","Normal traction RMS difference","Figure_Q6_normal_traction_error_vs_P.png"),
        ("tangential_traction_RMS_diff","Tangential traction RMS difference","Figure_Q6_tangential_traction_error_vs_P.png"),
        ("int_traction_mismatch_sq_dOmega","$\\int |(\\sigma-\\sigma_{BF})\\mathbf{n}|^2\\,d\\Omega$","Figure_Q6_stress_squared_integral_vs_P.png"),
        ("int_traction_mismatch_sq_dS","$\\int |(\\sigma-\\sigma_{BF})\\mathbf{n}|^2\\,dS$","Figure_Q6_stress_squared_area_integral_vs_P.png"),
        ("int_traction_mismatch_sq_flat_angle","$\\int |(\\sigma-\\sigma_{BF})\\mathbf{n}|^2\\,d\\theta\\,d\\phi$","Figure_Q6_stress_squared_flat_angle_vs_P.png"),
        ("mean_KE_instant_over_half_U2","Mean instantaneous KE / $(U_\\infty^2/2)$","Figure_Q6_surface_KE_vs_P.png"),
        ("tke_temporal_proxy_mean_over_half_U2","Mean temporal fluctuation proxy / $(U_\\infty^2/2)$","Figure_Q6_temporal_fluctuation_proxy_vs_P.png")
    ]
    for key,ylabel,filename in specs:
        fig,ax=plt.subplots(figsize=(12.8,7.6))
        ok=False
        for repr_ in ("SEM_trace","Lamb"):
            ordered=sorted([r for r in rows if r["representation"]==repr_ and np.isfinite(r.get(key,np.nan))],
                           key=lambda r:r["P"])
            if not ordered:continue
            ok=True
            ax.plot([r["P"] for r in ordered],[r[key] for r in ordered],
                    "-o",label=repr_,lw=2.2,ms=8)
        if not ok:
            plt.close(fig);continue
        ax.set_xlabel("Polynomial order $P$")
        ax.set_ylabel(ylabel)
        ax.set_xticks(sorted({r["P"] for r in rows}))
        ax.legend()
        ax.grid(alpha=.25)
        fig.tight_layout()
        fig.savefig(out/filename,dpi=260)
        plt.close(fig)

def plot_per_case(p,mu,sem,lamb,bf, extras_sem,extras_lamb,tke,out):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:return
    th=np.degrees(np.arccos(mu))
    ids=np.argsort(th)
    fig,axes=plt.subplots(3,3,figsize=(25.6,20))
    U=extras_sem["_U"]
    data=[
        ("$u_n/U_\\infty$",sem["un"],lamb.get("un"),bf["un"],U),
        ("$u_t/U_\\infty$",sem["ut"],lamb.get("ut"),bf["ut"],U),
        ("$u_n^2/U_\\infty^2$",sem["un_sq"],lamb.get("un_sq"),bf["un_sq"],U**2),
        ("$u_t^2/U_\\infty^2$",sem["ut_sq"],lamb.get("ut_sq"),bf["ut_sq"],U**2),
        ("$|\\mathbf{u}|^2/U_\\infty^2$",sem["speed_sq"],lamb.get("speed_sq"),bf["speed_sq"],U**2),
        ("$\\frac{1}{2}|\\mathbf{u}|^2/(U_\\infty^2/2)$",sem["KE_instant"],lamb.get("KE_instant"),bf["KE_instant"],.5*U**2),
        ("$p-\\langle p\\rangle_S$",extras_sem["_pcenter"],extras_lamb.get("_pcenter"),extras_sem["_refcenter"],1),
        ("$|\\Delta\\sigma\\mathbf{n}|^2$",extras_sem["_traction_difference_sq"],extras_lamb.get("_traction_difference_sq"),np.zeros_like(mu),1),
        ("Gauge-free pressure difference",extras_sem["_pressure_difference"],extras_lamb.get("_pressure_difference"),np.zeros_like(mu),1)]
    for ax,(lab,s,l,b,scale) in zip(axes.flat,data):
        if b is not None:ax.plot(th[ids],np.asarray(b)[ids]/scale,"k-",label="BF P24")
        ax.plot(th[ids],np.asarray(s)[ids]/scale,"--",label=f"NP P{p} SEM trace")
        if l is not None:ax.plot(th[ids],np.asarray(l)[ids]/scale,":",label=f"NP P{p} Lamb")
        ax.set_ylabel(lab)
        ax.set_xlabel("Polar angle $\\theta$ (degrees)")
        ax.grid(alpha=.24);ax.legend()
    fig.suptitle(f"P{p}: exactly at $s=a$; SEM trace vs Lamb reconstruction",fontsize=30)
    fig.tight_layout()
    fig.savefig(out/f"Figure_Q6_P{p:02d}_surface_distributions.png",dpi=260)
    plt.close(fig)
    # Explicit pressure and stress comparisons.
    fig,axs=plt.subplots(1,3,figsize=(25.6,7.6))
    for ax,key,lab in [(axs[0],"_pressure_difference","Pressure difference, gauge-free"),
                        (axs[1],"_dtn","Normal traction difference"),
                        (axs[2],"_dtt","Tangential traction difference")]:
        ax.plot(th[ids],np.asarray(extras_sem[key])[ids],label="NP SEM - BF",lw=2)
        if key in extras_lamb:
            ax.plot(th[ids],np.asarray(extras_lamb[key])[ids],label="NP Lamb - BF",lw=2)
        ax.set_xlabel("$\\theta$ (degrees)");ax.set_ylabel(lab);ax.grid(alpha=.24);ax.legend()
    fig.tight_layout()
    fig.savefig(out/f"Figure_Q6_P{p:02d}_pressure_stress_error.png",dpi=220)
    plt.close(fig)
    if np.isfinite(tke).any():
        fig,ax=plt.subplots(figsize=(9,5))
        ax.plot(th[ids],tke[ids]/(.5*U**2),"-o",ms=3)
        ax.set_ylabel("Temporal fluctuation proxy / $(U_\\infty^2/2)$")
        ax.set_xlabel("$\\theta$ (degrees)");ax.grid(alpha=.22)
        fig.tight_layout()
        fig.savefig(out/f"Figure_Q6_P{p:02d}_TKE_proxy.png",dpi=220)
        plt.close(fig)

def plot_interior(rows,out):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:return
    fig,ax=plt.subplots(figsize=(10,6))
    for key,lab in (("max_interior_speed_over_U","Maximum"),("rms_interior_speed_over_U","Unweighted nodal RMS")):
        ax.plot([r["P"] for r in rows],[r[key] for r in rows],"-o",label=lab,lw=2)
    ax.set_ylabel("Interior numerical SEM speed / $U_\\infty$")
    ax.set_xlabel("Polynomial order $P$")
    ax.grid(alpha=.25);ax.legend()
    fig.tight_layout()
    fig.savefig(out/"Figure_Q6_interior_numerical_velocity_vs_P.png",dpi=240)
    plt.close(fig)

def json_safe(value):
    if isinstance(value,dict):return {k:json_safe(v) for k,v in value.items()}
    if isinstance(value,(tuple,list,np.ndarray)):return [json_safe(v) for v in value]
    if isinstance(value,(float,np.floating)):return float(value) if np.isfinite(value) else None
    if isinstance(value,np.integer):return int(value)
    if isinstance(value,Path):return str(value)
    return value


def export_xlsx(out,summary,interior,near,bf_stats,metainfo):
    """Portable Excel export using only the Python standard library.

    Keep numeric values numeric and missing data as N/A, never as zero.
    CSV and JSON remain the machine-readable sources for this workbook.
    """
    ns='http://schemas.openxmlformats.org/spreadsheetml/2006/main'
    rel='http://schemas.openxmlformats.org/officeDocument/2006/relationships'
    sheets=[('Summary',summary),('Interior',interior),
            ('BF reference',[bf_stats]),('Near rings',near)]
    sources=[dict(method='BF',**metainfo['provenance']['BF'])]
    sources.extend(dict(method='NP',requested_P=int(p),**m) for p,m in metainfo['provenance']['NP'].items())
    sheets.append(('Sources',sources))
    definitions=[
        dict(item='Target',definition='Fixed, nonrotating, axisymmetric sphere; no swirl; relative wall velocity equals fluid velocity.'),
        dict(item='Normal / tangent',definition='n=(cos(theta),sin(theta)); t=(-sin(theta),cos(theta)) in (z,R).'),
        dict(item='RMS',definition='sqrt(sum(w*f^2)/sum(w)); w are GL weights in cos(theta); area-weighted surface RMS.'),
        dict(item='Maximum',definition='Maximum absolute value over the selected angular nodes, not a certified continuous supremum.'),
        dict(item='Leakage flux',definition='Q_abs=int |u.n| dS; signed/outward/inward fluxes also reported; normalization pi*a^2*Uinf.'),
        dict(item='Surface squared integrals',definition='dOmega=2*pi*dmu; dS=a^2*dOmega. Flat-angle integrals omit sin(theta) and are separate quantities.'),
        dict(item='Velocity units',definition='cm/s; velocities normalized by Uinf, squared values by Uinf^2. int u^2 dS has units cm^4/s^2.'),
        dict(item='Instantaneous KE',definition='0.5*|u|^2, per unit mass. Normalized by 0.5*Uinf^2. This is not TKE.'),
        dict(item='Temporal proxy',definition='0.5*mean_snapshots(|u-mean_snapshots(u)|^2); equal snapshot weights; only selected times <= final snapshot. Not a stationary turbulence statistic.'),
        dict(item='Pressure and traction',definition='Subtract each surface area mean pressure before p and sigma*n comparisons; mu is dynamic viscosity; stress units dyn/cm^2.'),
        dict(item='Traction mismatch',definition='Normal/tangential RMS differences and int |(sigma-sigma_BF)*n|^2 dS are reported against BF P24.'),
        dict(item='SEM trace',definition='Saved global polynomial at s=a; not certified as the physical Lamb field. Interior values are numerical diagnostics.'),
        dict(item='Lamb',definition='Production N=3 completed Lamb formula; its surface no-slip is analytic, so near-zero error is not independent coupling validation.'),
        dict(item='Missing Lamb coefficients',definition='N/A when no finite N=3 signature matches both selected field step and time. See Sources.'),
        dict(item='Interior',definition='Unweighted element-local GLL-node statistics; shared nodes may occur more than once. Not a physical volume integral.'),
        dict(item='Time comparison',definition=f"BF time={metainfo['BF_time']}; NP times in Sources. No interpolation in time or assertion of steady-state equivalence."),
        dict(item='Run parameters',definition=json.dumps({k:metainfo[k] for k in ('radius_cm','Uinf_cm_s','rho','dynamic_mu','P_orders','surface_theta_GL_points')})),
        dict(item='Numeric sources',definition='Q6_summary_vs_P.csv; Q6_interior_nodal_velocity_vs_P.csv; Q6_near_surface_SEM_Lamb_BF_vs_radius.csv; Q6_validation_status.json; surface_by_order/*.csv')]
    sheets.append(('Definitions',definitions))
    for path in sorted((out/'surface_by_order').glob('Q6_P*_surface_distributions.csv')):
        # Export only the selected orders; do not accidentally include stale runs.
        p=int(re.search(r'Q6_P(\d+)_',path.name).group(1))
        if p in metainfo['P_orders']:
            with path.open(encoding='utf-8',newline='') as f:
                records=[]
                for row in csv.DictReader(f):
                    for k,v in row.items():
                        try:row[k]=asfloat(v)
                        except ValueError:row[k]=v if v else None
                    records.append(row)
            sheets.append((f'Surface P{p:02d}',records))
    def text(v):
        if isinstance(v,(dict,list,tuple)):v=json.dumps(json_safe(v),ensure_ascii=False)
        return escape(re.sub(r'[\x00-\x08\x0b\x0c\x0e-\x1f]','',str(v)))
    def colname(i):
        result=''
        while i:
            i,r=divmod(i-1,26);result=chr(65+r)+result
        return result
    styles=f'''<styleSheet xmlns="{ns}"><numFmts count="1"><numFmt numFmtId="164" formatCode="0.000000E+00"/></numFmts><fonts count="2"><font><sz val="11"/><name val="Times New Roman"/></font><font><b/><color rgb="FFFFFFFF"/><sz val="11"/><name val="Times New Roman"/></font></fonts><fills count="3"><fill><patternFill patternType="none"/></fill><fill><patternFill patternType="gray125"/></fill><fill><patternFill patternType="solid"><fgColor rgb="FF203864"/><bgColor indexed="64"/></patternFill></fill></fills><borders count="1"><border/></borders><cellStyleXfs count="1"><xf/></cellStyleXfs><cellXfs count="4"><xf fontId="0" xfId="0"><alignment vertical="top" wrapText="1"/></xf><xf fontId="1" fillId="2" applyFill="1" applyFont="1" xfId="0"><alignment vertical="center" wrapText="1"/></xf><xf fontId="0" numFmtId="164" applyNumberFormat="1" xfId="0"/><xf fontId="0" numFmtId="1" applyNumberFormat="1" xfId="0"/></cellXfs><cellStyles count="1"><cellStyle name="Normal" xfId="0" builtinId="0"/></cellStyles></styleSheet>'''
    target=out/'Q6_surface_BC_audit.xlsx'
    with zipfile.ZipFile(target,'w',compression=zipfile.ZIP_DEFLATED) as z:
        types=['<Default Extension="rels" ContentType="application/vnd.openxmlformats-package.relationships+xml"/>','<Default Extension="xml" ContentType="application/xml"/>','<Override PartName="/xl/workbook.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.sheet.main+xml"/>','<Override PartName="/xl/styles.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.styles+xml"/>']
        wb=[];rels=[]
        for index,(name,records) in enumerate(sheets,1):
            columns=list(dict.fromkeys(k for row in records for k in row))
            if not columns:columns=['status'];records=[{'status':'No data available'}]
            end=f'{colname(len(columns))}{len(records)+1}'
            widths=''.join(f'<col min="{j}" max="{j}" width="{80 if name=="Definitions" and j==2 else 32}" customWidth="1"/>' for j in range(1,len(columns)+1))
            rowxml=[]
            for rownum,values in enumerate([columns]+[[r.get(k) for k in columns] for r in records],1):
                cells=[]
                for j,v in enumerate(values,1):
                    ref=f'{colname(j)}{rownum}'
                    numeric=isinstance(v,(int,float,np.number)) and not isinstance(v,(bool,np.bool_)) and np.isfinite(v)
                    if rownum>1 and numeric:
                        style=3 if isinstance(v,(int,np.integer)) or columns[j-1] in ('P','step','P_orders') else 2
                        cells.append(f'<c r="{ref}" s="{style}"><v>{v}</v></c>')
                    else:
                        value='N/A' if v is None or (isinstance(v,(float,np.floating)) and not np.isfinite(v)) else v
                        cells.append(f'<c r="{ref}" s="{1 if rownum==1 else 0}" t="inlineStr"><is><t xml:space="preserve">{text(value)}</t></is></c>')
                rowxml.append(f'<row r="{rownum}" ht="{78 if rownum==1 else 54 if name in ("Definitions","Sources") else 30}" customHeight="1">'+''.join(cells)+'</row>')
            sheet=f'<worksheet xmlns="{ns}"><dimension ref="A1:{end}"/><sheetViews><sheetView workbookViewId="0"><pane xSplit="1" ySplit="1" topLeftCell="B2" activePane="bottomRight" state="frozen"/></sheetView></sheetViews><cols>{widths}</cols><sheetData>'+''.join(rowxml)+f'</sheetData><autoFilter ref="A1:{end}"/></worksheet>'
            z.writestr(f'xl/worksheets/sheet{index}.xml',sheet)
            wb.append(f'<sheet name="{text(name)}" sheetId="{index}" r:id="rId{index}"/>')
            rels.append(f'<Relationship Id="rId{index}" Type="{rel}/worksheet" Target="worksheets/sheet{index}.xml"/>')
            types.append(f'<Override PartName="/xl/worksheets/sheet{index}.xml" ContentType="application/vnd.openxmlformats-officedocument.spreadsheetml.worksheet+xml"/>')
        z.writestr('[Content_Types].xml','<Types xmlns="http://schemas.openxmlformats.org/package/2006/content-types">'+''.join(types)+'</Types>')
        z.writestr('_rels/.rels',f'<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships"><Relationship Id="rId1" Type="{rel}/officeDocument" Target="xl/workbook.xml"/></Relationships>')
        z.writestr('xl/workbook.xml',f'<workbook xmlns="{ns}" xmlns:r="{rel}"><sheets>'+''.join(wb)+'</sheets></workbook>')
        rels.append(f'<Relationship Id="rIdStyles" Type="{rel}/styles" Target="styles.xml"/>')
        z.writestr('xl/_rels/workbook.xml.rels','<Relationships xmlns="http://schemas.openxmlformats.org/package/2006/relationships">'+''.join(rels)+'</Relationships>')
        z.writestr('xl/styles.xml',styles)
    return target


def self_test():
    """Unit tests: GL surface measure, zero normal slip, gauge invariance."""
    mu,w=leggauss(96)
    assert abs(2*np.pi*sum(w)-4*np.pi)<1e-12
    z=np.zeros_like(mu)
    rng=np.random.default_rng(15)
    p8=rng.normal(size=8);f8=rng.normal(size=8)
    u=lamb_axisym8_at_radius(mu,1.,p8,f8,.005,1e-4,1e-4)
    assert np.max(np.abs(u["un"]))<1e-11
    assert np.max(np.abs(u["ut"]))<1e-11
    assert np.max(np.abs(u["uz"]))<1e-11
    assert np.max(np.abs(u["ur"]))<1e-11
    u2=lamb_axisym8_at_radius(mu,1.01,p8,f8,.005,1e-4,1e-4)
    assert np.max(np.abs(u2["uz"]))>0
    p=rng.normal(size=len(mu))
    assert np.max(np.abs((p+33.-area_mean(p+33.,w))-(p-area_mean(p,w))))<1e-12
    umu={"un":np.ones_like(mu),"ut":z,"KE_instant":np.zeros_like(mu)}
    q=value_summary(umu,w,.005,1.,mu)
    assert abs(q["absolute_flux_over_pi_a2_U"]-4)<1e-12
    assert abs(q["int_un2_dOmega_over_U2"]-4*np.pi)<1e-12
    # A non-unit U catches accidental dimensional/normalized plot mixing.
    values=rng.normal(size=(len(mu),7))
    projected=surface_project(values,mu)
    assert np.allclose(projected['un_sq']+projected['ut_sq'],projected['speed_sq'],rtol=1e-13)
    U=2.3;uniform=np.zeros_like(values);uniform[:,0]=U
    uniform=surface_project(uniform,mu)
    stats=value_summary(uniform,w,.005,U,mu)
    assert abs(stats['rms_un_over_U']-1/np.sqrt(3))<1e-12
    assert abs(stats['rms_ut_over_U']-np.sqrt(2/3))<1e-12
    assert abs(stats['signed_flux_over_pi_a2_U'])<1e-12
    assert abs(stats['absolute_flux_over_pi_a2_U']-2)<1e-3
    assert abs(stats['mean_KE_instant_over_half_U2']-1)<1e-12
    # Verify stress projection against direct Cartesian tensor products.
    pg=rng.normal(size=len(mu));vis=.17
    tr=traction_sem(projected,mu,vis,pg)
    n=np.c_[mu,np.sqrt(1-mu*mu)];t=np.c_[-n[:,1],n[:,0]]
    sigma=np.zeros((len(mu),2,2))
    sigma[:,0,0]=-pg+2*vis*values[:,3];sigma[:,1,1]=-pg+2*vis*values[:,6]
    sigma[:,0,1]=sigma[:,1,0]=vis*(values[:,4]+values[:,5])
    force=np.einsum('nij,nj->ni',sigma,n)
    assert np.allclose(tr['tn'],np.sum(force*n,axis=1))
    assert np.allclose(tr['tt'],np.sum(force*t,axis=1))
    ref={'tn':-mu,'tt':n[:,1]};trial={'tn':2*mu,'tt':3*n[:,1]}
    comp=reference_comparison(pg+10,pg,w,mu,.005,U,vis,trial,ref)
    assert comp['pressure_gaugefree_RMS']<1e-12
    assert math.isclose(comp['int_traction_mismatch_sq_dOmega'],68*np.pi/3,rel_tol=1e-13)
    assert math.isclose(comp['int_traction_mismatch_sq_dS'],.005**2*68*np.pi/3,rel_tol=1e-13)
    # U20 set.usr s35ad analytic N3 fixture, independent of the no-slip test.
    p8=np.zeros(8);f8=np.zeros(8);p8[2]=1.234;f8[2]=-.456
    fixture=lamb_axisym8_at_radius(np.array([.37]),1.03,p8,f8,.005,1e-4,1e-4)
    assert np.allclose([fixture['ur'][0],fixture['uz'][0],fixture['p'][0]],
                       [-1.1012176229944176e-4,5.2336412795869190e-4,-1.2696295806200715e-3],rtol=1e-11,atol=1e-14)
    print("SELF-TEST PASS: self-contained reader; Lamb production N3 fixture/no-slip; surface projection; GL area/RMS/flux; gauge-free stress and squared-traction area integral.")

def main():
    parser=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    parser.add_argument("--np-root",type=Path,default=Path(DEFAULT_NP_ROOT))
    parser.add_argument("--bf-field",type=Path,default=Path(DEFAULT_BF))
    parser.add_argument("--out",type=Path,default=None,help="Default: <np-root>/Q6_surface_BC_results")
    parser.add_argument("--field-name",default="set0.f00004")
    parser.add_argument("--orders",type=int,nargs="+",default=[3,5,6,8,10,12],
                        help="Completed U20 study orders by default; add P4 explicitly only when its selected snapshot exists")
    parser.add_argument("--radius",type=float,default=.005,help="cm")
    parser.add_argument("--Uinf",type=float,default=1.,help="cm/s")
    parser.add_argument("--rho",type=float,default=1.,help="g/cm^3")
    parser.add_argument("--mu-vis",type=float,default=1e-4,help="dynamic viscosity g/(cm s)")
    parser.add_argument("--center-z",type=float,default=0.)
    parser.add_argument("--center-R",type=float,default=0.)
    parser.add_argument("--n-angle",type=int,default=96,help="Gauss-Legendre nodes in cos(theta)")
    parser.add_argument("--tke-series",choices=("off","auto"),default="auto",
                        help="auto uses saved NP set0.f##### snapshots; output is temporal proxy, NOT validated TKE")
    parser.add_argument("--tke-start-time",type=float,default=None,help="Optional start of the temporal-proxy window; ends at the selected field")
    parser.add_argument("--lamb-step",type=float,default=1e-4,help="dimensionless step for traction radial derivative")
    parser.add_argument("--strict-signature",action="store_true",help="Stop if no matching Lamb coefficients")
    parser.add_argument("--self-test",action="store_true",help="Run algebra/area/gauge tests without field files")
    parser.add_argument("--no-plots",action="store_true")
    parser.add_argument("--summary-plots-only",action="store_true",
                        help="Redraw P-summary figures from existing Q6_summary_vs_P.csv without reading field files")
    args=parser.parse_args()
    if args.self_test:self_test();return
    if args.summary_plots_only:
        out=args.out if args.out is not None else args.np_root.expanduser().resolve()/'Q6_surface_BC_results'
        source=out/'Q6_summary_vs_P.csv'
        if not source.is_file():raise FileNotFoundError(f'Existing Q6 summary missing: {source}; run the full audit first')
        with source.open(encoding='utf-8-sig',newline='') as f:
            summary=[]
            for row in csv.DictReader(f):
                for key,value in row.items():
                    if key=='P':row[key]=int(value)
                    elif key not in ('representation','surface_status'):row[key]=asfloat(value) if value.strip() else np.nan
                summary.append(row)
        if not configure_plot_style():raise RuntimeError('matplotlib is required to redraw summary plots')
        plots_summary(summary,out)
        print('Redrawn P-summary plots from:',source.resolve())
        return
    if (not np.isfinite([args.radius,args.Uinf,args.rho,args.mu_vis,args.center_z,args.center_R,args.lamb_step]).all()
            or min(args.radius,args.Uinf,args.rho,args.mu_vis,args.lamb_step)<=0 or args.n_angle<24):
        parser.error("Require radius,Uinf,rho,mu_vis>0 and n-angle>=24")
    if args.center_R!=0:parser.error("An axisymmetric sphere must be centred on R=0")
    if args.tke_start_time is not None and not np.isfinite(args.tke_start_time):parser.error("tke-start-time must be finite")
    if len(set(args.orders))!=len(args.orders) or min(args.orders)<1:parser.error("Orders must be unique positive integers")
    args.orders=sorted(args.orders)
    args.np_root=args.np_root.expanduser().resolve()
    if args.out is None:args.out=args.np_root/"Q6_surface_BC_results"
    # Verify all required snapshots before producing a partial run.
    for p in args.orders:
        case=case_for_order(args.np_root,p)
        file_for_case(case,args.field_name)
        check_case_parameters(case,p,args)
    if not args.bf_field.is_file():raise FileNotFoundError(f"BF P24 field missing: {args.bf_field}; set --bf-field")
    if not args.no_plots:configure_plot_style()
    args.out.mkdir(parents=True,exist_ok=True)
    (args.out/"surface_by_order").mkdir(exist_ok=True)
    print(f"Surface s=a at {args.n_angle} GL angular nodes, exact no 1.05 cutoff",flush=True)
    m,w=leggauss(args.n_angle)
    theta=np.arccos(m)
    sth=np.sqrt(np.maximum(0.,1.-m*m))
    # surface and neighbouring exterior radii, BF and NP same nodes.
    bfv,_,bfmeta,bffull=sample_native_with_grads(args.bf_field,m,args.radius,
                                                  args.center_z,args.center_R,RING_RADII)
    (args.out/'Q6_BF_locator_status.json').write_text(json.dumps(json_safe(bfmeta),indent=2,allow_nan=False),encoding='utf-8')
    if bfmeta["unlocated"]:
        raise RuntimeError(f"BF missing sample points ({bfmeta['unlocated']}). "
                           f"By radius: {bfmeta['unlocated_by_radius']}. "
                           f"See {args.out/'Q6_BF_locator_status.json'}. No points omitted or shifted.")
    if bfmeta['P']!=24:raise ValueError(f"Expected BF P24, got P{bfmeta['P']}: {args.bf_field}")
    bf=surface_project(bfv[0],m)
    pref=bf["p"]-area_mean(bf["p"],w)
    bft=traction_sem(bf,m,args.mu_vis,pref)
    bf_stats=value_summary(bf,w,args.radius,args.Uinf,m)
    write_csv(args.out/"Q6_BF_surface_points.csv",[
        {"theta_deg":np.degrees(theta[j]),"cos_theta":m[j],"GL_weight_dmu":w[j],
         "z_over_a":m[j],"R_over_a":sth[j],
         "BF_uz":bf["uz"][j],"BF_uR":bf["ur"][j],"BF_un":bf["un"][j],"BF_ut":bf["ut"][j],
         "BF_p":bf["p"][j],"BF_p_gaugefree":pref[j],
         "BF_traction_normal_gaugefree":bft["tn"][j],
         "BF_traction_tangential_gaugefree":bft["tt"][j]}
        for j in range(len(m))])
    (args.out/"Q6_BF_surface_summary.json").write_text(json.dumps(
        {"field":bfmeta,"surface_sem":bf_stats},indent=2))
    summary=[];interior_rows=[];near_rows=[];metas={"BF":bfmeta,"NP":{}}
    for P in args.orders:
        case=case_for_order(args.np_root,P)
        field=file_for_case(case,args.field_name)
        vals,_,meta,fielddata=sample_native_with_grads(field,m,args.radius,
                                             args.center_z,args.center_R,RING_RADII)
        (args.out/f'Q6_P{P:02d}_locator_status.json').write_text(json.dumps(json_safe(meta),indent=2,allow_nan=False),encoding='utf-8')
        print(f"P{P}: surface+near-ring located {meta['located']}/{meta['n_points']}",flush=True)
        metas["NP"][str(P)]=meta
        meta['case_parameters']=check_case_parameters(case,P,args)
        if meta["P"]!=P:
            raise RuntimeError(f"Order mismatch: expected P{P}, file contains P{meta['P']}")
        if meta["unlocated"]:
            raise RuntimeError(f"P{P} has {meta['unlocated']} unlocated surface/near points. "
                               "Stop: cannot calculate a fully sampled sphere.")
        coeff,coeffstatus=read_coeff_signature(case,meta["step"],meta["time"],args.strict_signature)
        metas["NP"][str(P)]["lamb_coeff_status"]=coeffstatus
        if coeff is not None:
            meta['lamb_coeff_source']=coeff['signature_path']
            meta['lamb_coeff_step']=coeff['step'];meta['lamb_coeff_time']=coeff['time']
            meta['lamb_unused_modes_max_abs']=coeff['unused_modes_max_abs']
        ns=surface_project(vals[0],m)
        nsc=ns["p"]-area_mean(ns["p"],w)
        nstr=traction_sem(ns,m,args.mu_vis,nsc)
        sc=reference_comparison(ns["p"],bf["p"],w,m,args.radius,args.Uinf,
                                args.mu_vis,nstr,bft,rho=args.rho)
        sc["_refcenter"]=pref
        sc["_U"]=args.Uinf
        summary_row={"P":P,"representation":"SEM_trace","surface_status":"POLYNOMIAL_EXTENSION_NOT_CERTIFIED_AS_PHYSICAL_BC",
                     **value_summary(ns,w,args.radius,args.Uinf,m),
                     **{k:v for k,v in sc.items() if not k.startswith("_")}}
        # Snapshot-based temporal variance; this is not inherently turbulent.
        tke,tkeinfo=tke_proxy_at_surface(case,meta["step"],meta["time"],P,m,args.radius,
                          args.center_z,args.center_R,args.Uinf,args.tke_series,args.tke_start_time)
        metas["NP"][str(P)]["temporal_fluctuation"] = tkeinfo
        summary_row["tke_temporal_proxy_mean_over_half_U2"] = (
          area_mean(tke,w)/(.5*args.Uinf**2) if np.isfinite(tke).all() else np.nan)
        summary_row["tke_temporal_proxy_mean_cm2_per_s2"]=(area_mean(tke,w) if np.isfinite(tke).all() else np.nan)
        summary.append(summary_row)
        if coeff is not None:
            nu=args.mu_vis/args.rho
            lamb=lamb_axisym8_at_radius(m,1.,coeff["p8"],coeff["f8"],
                                       args.radius,nu,args.mu_vis)
            lamb["speed_sq"]=lamb["uz"]**2+lamb["ur"]**2
            lamb["un_sq"]=lamb["un"]**2
            lamb["ut_sq"]=lamb["ut"]**2
            lamb["KE_instant"]=.5*lamb["speed_sq"]
            durn,durt=lamb_surface_radial_derivative(m,coeff["p8"],coeff["f8"],
                    args.radius,nu,args.mu_vis,args.lamb_step)
            # Surface u_n=u_t=0 for completed Lamb field; σ_rθ=μ∂r uθ,
            # σ_rr=-p+2μ∂r ur. Gauge-centre pressure before comparisons.
            plc=lamb["p"]-area_mean(lamb["p"],w)
            ltr={"tn":-plc+2*args.mu_vis*durn,"tt":args.mu_vis*durt}
            lc=reference_comparison(lamb["p"],bf["p"],w,m,args.radius,args.Uinf,
                                    args.mu_vis,ltr,bft,lam=True,rho=args.rho)
            summary.append({"P":P,"representation":"Lamb",
                            "surface_status":"ANALYTICALLY_NO_SLIP_COMPLETED_NOT_INDEPENDENT_COUPLING_PROOF",
                            **value_summary(lamb,w,args.radius,args.Uinf,m),
                            **{k:v for k,v in lc.items() if not k.startswith("_")},
                            "tke_temporal_proxy_mean_over_half_U2":np.nan})
        else:
            lamb={}
            lc={}
            summary.append({"P":P,"representation":"Lamb","surface_status":coeffstatus,
                            **{k:np.nan for k in summary_row if k not in ('P','representation','surface_status')}})
        # Per-surface-node values; include both handwritten flat-angle and dOmega
        # integrals in the summary (flat-angle is not a physically weighted area).
        surface_rows=[]
        for j in range(len(m)):
            r={"P":P,"theta_deg":float(np.degrees(theta[j])),"cos_theta":float(m[j]),
               "dmu_GL_weight":float(w[j]),"z_over_a":float(m[j]),"R_over_a":float(sth[j]),
               "BF_un":float(bf["un"][j]),"BF_ut":float(bf["ut"][j]),
               "BF_p":float(bf["p"][j]),"BF_p_meanfree":float(pref[j]),
               "BF_traction_normal_meanfree":float(bft["tn"][j]),
               "BF_traction_tangential_meanfree":float(bft["tt"][j]),
               "NP_SEM_uz":float(ns["uz"][j]),"NP_SEM_uR":float(ns["ur"][j]),
               "NP_SEM_un":float(ns["un"][j]),"NP_SEM_ut":float(ns["ut"][j]),
               "NP_SEM_un_squared":float(ns["un_sq"][j]),"NP_SEM_ut_squared":float(ns["ut_sq"][j]),
               "NP_SEM_speed_squared":float(ns["speed_sq"][j]),
               "NP_SEM_KE_instant":float(ns["KE_instant"][j]),
               "NP_SEM_p":float(ns["p"][j]),
               "NP_SEM_p_meanfree":float(sc["_pcenter"][j]),
               "NP_SEM_pressure_error_meanfree":float(sc["_pressure_difference"][j]),
               "NP_SEM_pressure_error_squared":float(sc["_pressure_difference"][j]**2),
               "NP_SEM_traction_normal_error":float(sc["_dtn"][j]),
               "NP_SEM_traction_tangential_error":float(sc["_dtt"][j]),
               "NP_SEM_traction_error_squared":float(sc["_traction_difference_sq"][j]),
               "TKE_temporal_fluctuation_proxy":float(tke[j])}
            for name,key in (("uz","uz"),("uR","ur"),("un","un"),("ut","ut"),
                             ("p","p"),("un_squared","un_sq"),("ut_squared","ut_sq"),
                             ("speed_squared","speed_sq"),("KE_instant","KE_instant")):
                r["NP_Lamb_"+name]=float(lamb[key][j]) if coeff is not None else np.nan
            r["NP_Lamb_p_meanfree"]=float(lc["_pcenter"][j]) if coeff is not None else np.nan
            r["NP_Lamb_pressure_error_meanfree"]=float(lc["_pressure_difference"][j]) if coeff is not None else np.nan
            r["NP_Lamb_pressure_error_squared"]=float(lc["_pressure_difference"][j]**2) if coeff is not None else np.nan
            r["NP_Lamb_traction_normal_error"]=float(lc["_dtn"][j]) if coeff is not None else np.nan
            r["NP_Lamb_traction_tangential_error"]=float(lc["_dtt"][j]) if coeff is not None else np.nan
            r["NP_Lamb_traction_error_squared"]=float(lc["_traction_difference_sq"][j]) if coeff is not None else np.nan
            surface_rows.append(r)
        write_csv(args.out/"surface_by_order"/f"Q6_P{P:02d}_surface_distributions.csv",surface_rows)
        # Near-surface consistency scan, BF/SEM/Lamb at the same exterior radii.
        for ir,sr in enumerate(RING_RADII):
            point=surface_project(vals[ir],m)
            ref=surface_project(bfv[ir],m)
            L=lamb_axisym8_at_radius(m,sr,coeff["p8"],coeff["f8"],
                                     args.radius,args.mu_vis/args.rho,args.mu_vis) if coeff else None
            for j in range(len(m)):
                near_rows.append({
                  "P":P,"s_over_a":sr,"theta_deg":float(np.degrees(theta[j])),
                  "cos_theta":float(m[j]),
                  "BF_un":float(ref["un"][j]),"BF_ut":float(ref["ut"][j]),
                  "SEM_un":float(point["un"][j]),"SEM_ut":float(point["ut"][j]),
                  "Lamb_un":float(L["un"][j]) if L else np.nan,
                  "Lamb_ut":float(L["ut"][j]) if L else np.nan,
                  "SEM_minus_Lamb_un":float(point["un"][j]-L["un"][j]) if L else np.nan,
                  "SEM_minus_Lamb_ut":float(point["ut"][j]-L["ut"][j]) if L else np.nan})
        istats,interpoints=interior_nodal_stats(fielddata,args.radius,args.center_z,args.center_R,args.Uinf)
        istats["P"]=P
        interior_rows.append(istats)
        if P==6:
            write_csv(args.out/"Q6_P06_interior_nodal_scatter.csv",[
                  {"z_over_a":float(interpoints["z_over_a"][i]),
                   "R_over_a":float(interpoints["R_over_a"][i]),
                   "speed_over_U":float(interpoints["speed_over_U"][i])}
                for i in range(len(interpoints["speed_over_U"]))])
        if not args.no_plots:
            plot_per_case(P,m,ns,lamb,bf,sc,lc,tke,args.out/"surface_by_order")
        print(f"  SEM: RMS(un)/U={summary_row['rms_un_over_U']:.6g}, "
              f"absolute flux/(pi a^2 U)={summary_row['absolute_flux_over_pi_a2_U']:.6g}, "
              f"Lamb coefficients: {coeffstatus}",flush=True)
    write_csv(args.out/"Q6_summary_vs_P.csv",summary)
    write_csv(args.out/"Q6_interior_nodal_velocity_vs_P.csv",interior_rows)
    write_csv(args.out/"Q6_near_surface_SEM_Lamb_BF_vs_radius.csv",near_rows)
    metainfo={
      "definition":"Fixed axisymmetric sphere: exact spherical surface s=a",
      "radius_cm":args.radius,"Uinf_cm_s":args.Uinf,
      "rho":args.rho,"dynamic_mu":args.mu_vis,
      "P_orders":args.orders,"surface_theta_GL_points":args.n_angle,
      "maxima_definition":"Maximum over the selected angular GL nodes, not a certified continuous supremum",
      "Re_D":2*args.radius*args.Uinf*args.rho/args.mu_vis,
      "surface_quadrature":"dOmega=2*pi*dmu, mu=cos(theta); dS=a^2*dOmega",
      "pointwise_TKE_warning":"0.5|u|^2 is instantaneous KE, NOT TKE",
      "snapshot_TKE_warning":"Multi-snapshot temporal fluctuation variance is NOT automatically stationary turbulent kinetic energy",
      "SEM_warning":"Background SEM polynomial trace at s=a is NOT verified physical reconstruction",
      "Lamb_warning":"Lamb BC is completed analytically: zero residual is not independent coupling validation",
      "BF_time":bfmeta["time"],"BF_step":bfmeta["step"],
      "timing_warning":"BF and NP reference fields may be at different physical times",
      "stress_warning":"Gauge-free pressure and traction: each method's surface mean p removed",
      "note_on_handwritten_integral":"int dtheta dphi without sin(theta) reported separately as *_flat_angle_*; dOmega is physical solid-angle integral",
      "near_surface_radii_a":RING_RADII,
      "source_U20":"set.usr line ~15375 s35ad_axisym8_vel, ~15473 s35ad_axisym8_press, ~16414 s35ad_write_signature, ~9931 physalis_reconstruct_velocity_cage",
      "provenance":metas}
    (args.out/"Q6_validation_status.json").write_text(json.dumps(json_safe(metainfo),indent=2,allow_nan=False),encoding="utf-8")
    workbook=export_xlsx(args.out,summary,interior_rows,near_rows,bf_stats,metainfo)
    if not args.no_plots:
        plots_summary(summary,args.out)
        plot_interior(interior_rows,args.out)
    print("Outputs:",args.out.resolve(),flush=True)
    print("Excel:",workbook.resolve(),flush=True)

if __name__=="__main__":
    main()
