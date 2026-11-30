#!/usr/bin/env python3
# -*- coding: utf-8 -*-
"""
NekPhysalis U20 OFFLINE cage / interior / SEM-Lamb coupling validation.
Run from NekPhysalis_uniformmesh_U20_2D_spectral_convergence_test_REVISED.

Validated source basis (actual U20 set.usr):
  physalis_update_velocity_cage_residual      ~10591-10715
  stage35bm_build_topo_velocity              ~17154-17345
  stage37_write_cage_audit                   ~17655-17698
  stage37_write_convergence_history          ~17700-17746
  stage37_sample_common_grid                 ~17748-17882
  stage39_sample_fine_grid                   ~17884-18018
  stage38_sample_near_sphere                 ~18027-18161
  s35ad_axisym8_vel / s35ad_write_signature  ~15375 / ~16476

This is POSTPROCESSING ONLY, no solver changes, no reruns.

EXPLICIT LIMITATION: a saved final field cannot reconstruct velocity at individual
GLL nodes immediately BEFORE and AFTER pressure correction; that requires an
instrumented short diagnostic run. Do not interpret the (mathematically) zero
Lamb surface velocity as independent proof of coupling enforcement.
"""
from __future__ import annotations

import argparse
import csv
import json
import math
import re
import struct
import sys
from collections import defaultdict
from pathlib import Path

import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss

ORDERS = (3,5,6,8,10,12)
RING_RADII = (1.05,1.10,1.14,1.15,1.20,1.30,1.50)
HISTORY_COLUMNS = ("step","time","dt","Fz_legacy","coeff_resid","cage_u_res",
                   "cage_p_res","div_norm","P10_active","Phi10_active","CFL",
                   "P10_raw","Phi10_raw")
RING_COLUMNS = ("ringID","thetaID","step","time","s/a","mu","GLweight","z/a","R/a",
                "Uz","Ur","pGlobal","UzLamb","UrLamb","pLamb",
                "dUz_dz","dUz_dR","dUr_dz","dUr_dR","rc")
SAMPLE_COLUMNS = ("gid","step","time","z/a","R/a","Uz","Ur","p",
                  "dUz_dz","dUz_dR","dUr_dz","dUr_dR","rc")


def num(x):
    return float(str(x).replace("D","E").replace("d","e"))


def csv_write(path, rows, columns=None):
    path.parent.mkdir(parents=True,exist_ok=True)
    if columns is None:
        columns=list(dict.fromkeys(k for r in rows for k in r))
    with path.open("w",encoding="utf-8",newline="") as f:
        w=csv.DictWriter(f,fieldnames=columns,extrasaction="ignore")
        w.writeheader()
        for row in rows:
            def scalar(v):
                if isinstance(v,(dict,list,tuple,np.ndarray)):return json.dumps(v)
                if isinstance(v,np.generic):return v.item()
                return v
            w.writerow({k:scalar(row.get(k,"")) for k in columns})


def records(path, cols, minlen=None):
    if not path.exists(): return []
    out=[]
    minlen=minlen or len(cols)
    with path.open(errors="replace") as f:
        for lineno,line in enumerate(f,1):
            st=line.strip()
            if not st or st.startswith("#"): continue
            tok=st.split()
            if len(tok)<minlen: continue
            try: vals=[num(t) for t in tok[:len(cols)]]
            except ValueError: continue
            if not np.isfinite(vals).all(): continue
            rec=dict(zip(cols,vals))
            rec["_line"]=lineno
            out.append(rec)
    return out


def last_by_step(rows):
    d={}
    for r in rows:
        d[int(r["step"])]=r
    return [d[k] for k in sorted(d)]


def read_signature(path):
    """U20 signature rows: # step time Unorm PmfNorm P1..P8 Phi1..Phi8."""
    if not path.exists(): return []
    rows=[]
    with path.open(errors="replace") as f:
        for line in f:
            if line.lstrip().startswith("#"): continue
            t=line.split()
            if len(t)<20:continue
            try:
                step=int(t[0]); vv=np.array([num(x) for x in t[1:20]])
            except ValueError:continue
            if not np.isfinite(vv).all():continue
            rows.append({"step":step,"time":vv[0],"Unorm":vv[1],
                         "PmfNorm":vv[2],"P":vv[3:11],"Phi":vv[11:19]})
    return rows


def read_coeff8(path):
    """U20 coefficient rows: step time mode Praw Phiraw Pcommit Phicommit."""
    return records(path,("step","time","n","Praw","Phiraw","Pcommit","Phicommit"))


def case_dir(root,order):
    candidates=sorted(p for p in root.glob(f"P{order:02d}_U6400_HN3_GL048_S1S1_Q1140_*MPI") if p.is_dir())
    if len(candidates)!=1:
        raise FileNotFoundError(f"Expected exactly one P{order:02d} case in {root}, found {candidates}")
    return candidates[0]


def rank_count(case):
    m=re.search(r"_(\d+)MPI$",case.name)
    return int(m.group(1)) if m else None


def read_cage_geometry(path):
    rows=records(path,("step","q_over_a","u_count","p_count","u_min","u_max",
                       "p_min","p_max","gap","h_u_min","h_u_mean","h_p_min","h_p_mean"),minlen=13)
    status=""
    if path.exists():
        for line in path.read_text(errors="replace").splitlines():
            if line.strip().startswith("#"):continue
            if line.strip(): status=line.split()[-1]
    if not rows: return None
    out=rows[-1]
    out["source_status"]=status
    out["geometry_flag_recomputed"]="PASS" if out["gap"]>0 else "WARN"
    return out


def source_check(case):
    f=case/"set.usr"
    if not f.exists():return {"status":"MISSING_SOURCE"}
    txt=f.read_text(errors="replace")
    m=re.findall(r"^\s*stage9_cage_mode\s*=\s*(\d+)",txt,flags=re.M|re.I)
    mode=int(m[-1]) if m else None
    return {
        "status":"PRESENT",
        "configured_stage9_mode":mode,
        "has_velocity_residual_writer":"subroutine physalis_update_velocity_cage_residual" in txt.lower(),
        "has_stage38_ring_writer":"subroutine stage38_sample_near_sphere" in txt.lower(),
        "has_graph_S1_writer":"subroutine stage35bm_build_topo_velocity" in txt.lower(),
        "supported_offline_mask_rebuild":mode==1008,
    }


def read_xup_field(path):
    """Read one-file 2D Nek5000 standard XUP field; supports float32/64."""
    with path.open("rb") as f:
        header=f.read(132).decode("ascii","replace")
        a=header.split()
        if len(a)<12 or a[0]!="#std":raise ValueError("Unsupported Nek header: "+repr(header))
        wd=int(a[1]);nx,ny,nz=map(int,a[2:5]);nel,nel_file=map(int,a[5:7])
        tm=num(a[7]);step=int(a[8]);fid=int(a[9]);nfiles=int(a[10])
        var=a[11]
        if wd not in (4,8) or nx!=ny or nz!=1 or var!="XUP":
            raise ValueError(f"Unsupported field layout n={nx,ny,nz},wd={wd},vars={var}")
        if nfiles!=1 or fid!=0 or nel_file!=nel:
            raise ValueError("Multifile Nek output not supported; do NOT combine files blindly")
        flag=f.read(4)
        if math.isclose(struct.unpack("<f",flag)[0],6.54321,rel_tol=1e-5):
            endian="<"
        elif math.isclose(struct.unpack(">f",flag)[0],6.54321,rel_tol=1e-5):
            endian=">"
        else:raise ValueError("Invalid byte-order tag")
        ids=np.fromfile(f,np.dtype(endian+"i4"),count=nel)
        if ids.size!=nel or np.unique(ids).size!=nel:raise ValueError("Element map invalid")
        raw=np.fromfile(f,np.dtype(endian+("f4" if wd==4 else "f8")),
                        count=5*nel*nx*ny)
        if raw.size!=5*nel*nx*ny:raise ValueError("Field truncated")
    raw=raw.reshape((5*nel,nx*ny))
    # XUP: (X,Y,U,V,P) grouped by field across all elements.
    def group(offset):
        # element-major (element, component, n*n); then Fortran nx,ny
        out=[]
        for e in range(nel):
            out.append(np.stack([raw[offset+2*e+c].reshape(nx,ny,order="F").astype(float)
                                 for c in range(2)]))
        return np.array(out,dtype=float)
    xy=group(0)
    uv=group(2*nel)
    p=np.array([raw[4*nel+e].reshape(nx,ny,order="F").astype(float)
                for e in range(nel)])
    z,R=xy[:,0],xy[:,1]
    if R.min() < -1e-8 or z.min()>=z.max():raise ValueError("Implausible z/R field")
    return {"z":z,"R":R,"uz":uv[:,0],"ur":uv[:,1],"pressure":p,
            "step":step,"time":tm,"n":nx,"nel":nel,"ids":ids.tolist()}


def uniq_velocity(z,R,uz,ur,decimal=11):
    """Collapse element-local duplicates (C0) by same (z,R)."""
    xy=np.stack([z,R],axis=1)
    if len(xy)==0:return np.array([]),np.array([])
    _, inv=np.unique(np.round(xy,decimals=decimal),axis=0,return_inverse=True)
    cnt=np.bincount(inv)
    u=np.bincount(inv,weights=uz)/cnt
    v=np.bincount(inv,weights=ur)/cnt
    return u,v


def local_s1_mask(field,a,zc,rc):
    """Rebuild Uout-S1 from U20 stage35bm_build_topo_velocity, mode=1008.

    (1) local element GLL graph edges crossing s=a
    (2) dsop MXA propagation onto shared GLL duplicates, using rounded coords
    (3) retain exterior side only.
    """
    z,R=field["z"],field["R"]
    inside=np.hypot(z-zc,R-rc)<a
    cross=np.zeros(inside.shape,dtype=bool)
    cross[:,1:,:] |= inside[:,1:,:] != inside[:,:-1,:]
    cross[:,:-1,:] |= inside[:,1:,:] != inside[:,:-1,:]
    cross[:,:,1:] |= inside[:,:,1:] != inside[:,:,:-1]
    cross[:,:,:-1] |= inside[:,:,1:] != inside[:,:,:-1]
    own=cross & ~inside
    keys=set(zip(np.round(z[own],11),np.round(R[own],11)))
    mask=np.zeros_like(own)
    if keys:
        region=(~inside)&(np.hypot(z-zc,R-rc)<2*a)
        for e,i,j in np.argwhere(region):
            if (round(float(z[e,i,j]),11),round(float(R[e,i,j]),11)) in keys:
                mask[e,i,j]=True
    return inside,mask


def legendre_y0(n,mu):
    norm=np.sqrt((2*n+1)/(4*np.pi))
    poly=Legendre.basis(n)
    return norm*poly(mu), -norm*np.sqrt(np.maximum(0,1-mu*mu))*poly.deriv()(mu)


def lamb3(mu,r,p8,f8,a,nu):
    """Vectorized exact port of U20 s35ad_axisym8_vel (axisymmetric N=3)."""
    mu=np.asarray(mu,float)
    r=np.asarray(r,float)
    mu,r=np.broadcast_arrays(mu,r)
    st=np.sqrt(np.maximum(0,1-mu**2))
    rad=np.zeros_like(mu)
    tan=np.zeros_like(mu)
    for n in (1,2,3):
        fn=float(n)
        Y,dY=legendre_y0(n,mu)
        au1=fn*(fn+3)/(2*(2*fn+3))*r**(n+1)
        au2=.25*fn*(fn-2)*r**(-n)
        au3=-.25*fn*fn*(2*fn+1)/(2*fn+3)*r**(-(n+2))
        pr=(au1/(fn+3)+au3/(-fn))*p8[n-1]
        pt=(au1+au3)/(fn*(fn+1))*p8[n-1]
        if n==2: pr-=.25*fn*r**(-n)*p8[n-1]
        else:
            pr+=(au2/(2-fn))*p8[n-1]
            pt+=(au2/(fn*(fn+1)))*p8[n-1]
        bu1=fn*(fn+1)*r**(n-1)
        bu2=.5*fn*(fn-2)*(2*fn+1)*r**(-n)
        bu3=-.5*fn*fn*(2*fn-1)*r**(-(n+2))
        fr=(bu1/(fn+1)+bu3/(-fn))*f8[n-1]
        ft=(bu1+bu3)/(fn*(fn+1))*f8[n-1]
        if n==2: fr-=.5*fn*(2*fn+1)*r**(-n)*f8[n-1]
        else:
            fr+=(bu2/(2-fn))*f8[n-1]
            ft+=(bu2/(fn*(fn+1)))*f8[n-1]
        rad+=(nu/a)*(pr+fr)*Y
        tan+=(nu/a)*(pt+ft)*dY
    return rad*mu-tan*st,rad*st+tan*mu


def vector_metric(uz,ur,U):
    sp=np.hypot(uz,ur)
    if len(sp)==0:return {"count":0,"RMS_over_U":None,"max_over_U":None}
    return {"count":len(sp),"RMS_over_U":float(np.sqrt(np.mean(sp**2))/U),
            "max_over_U":float(np.max(sp)/U)}


def native_check(case,a,zc,rc,U,nu,coeff,output,geom,field_name="set0.f00004"):
    path=case/field_name
    if not path.exists():return {"status":"FIELD_NOT_FOUND","path":str(path)}
    field=read_xup_field(path)
    inside,cage=local_s1_mask(field,a,zc,rc)
    zi,Ri=field["z"][inside],field["R"][inside]
    ui,vi=uniq_velocity(zi,Ri,field["uz"][inside],field["ur"][inside])
    # NOTE unique points and element-local points are distinct measures.
    inter=vector_metric(ui,vi,U)
    local=vector_metric(field["uz"][inside],field["ur"][inside],U)
    cs=vector_metric(field["uz"][cage],field["ur"][cage],U)
    r=np.hypot(field["z"][cage]-zc,field["R"][cage]-rc)/a
    max_r=float(np.max(r)) if len(r) else None
    min_r=float(np.min(r)) if len(r) else None
    s1_n=int(cage.sum())
    geom_rebuild="NO_CAGE_AUDIT"
    if geom is not None:
        diff_count=abs(s1_n-geom["u_count"])
        rd=max(abs(max_r-geom["u_max"]),abs(min_r-geom["u_min"])) if len(r) else np.inf
        geom_rebuild="MATCH" if diff_count<.5 and rd<2e-5 else "MISMATCH"
    record={
        "status":"FIELD_READ","field_step":field["step"],"field_time":field["time"],
        "field_P":field["n"]-1,"total_elements":field["nel"],
        "interior_local_count":int(inside.sum()),
        "interior_unique_count":inter["count"],
        "interior_unique_RMS_over_U":inter["RMS_over_U"],
        "interior_unique_max_over_U":inter["max_over_U"],
        "interior_element_local_RMS_over_U":local["RMS_over_U"],
        "candidate_cage_count_local":s1_n,
        "candidate_cage_radius_min_over_a":min_r,
        "candidate_cage_radius_max_over_a":max_r,
        "cage_rebuild_vs_stage37_audit":geom_rebuild,
        "candidate_cage_RMS_speed_over_U":cs["RMS_over_U"],
    }
    if len(r)>0:
        qz=field["z"][cage]-zc
        qR=field["R"][cage]-rc
        mu=qz/np.hypot(qz,qR)
        if coeff is not None:
            if abs(field["time"]-coeff["time"])<=1e-7 and field["step"]==coeff["step"]:
                ulz,ulR=lamb3(mu,r,coeff["P"],coeff["Phi"],a,nu)
                err=vector_metric(field["uz"][cage]-ulz,field["ur"][cage]-ulR,U)
                record["posthoc_candidate_cage_RMS_mismatch_over_U"]=err["RMS_over_U"]
                record["posthoc_candidate_cage_max_mismatch_over_U"]=err["max_over_U"]
                record["posthoc_cage_note"]="NOT AN ENFORCEMENT PROOF: signature coefficients may have been updated after this field's cage BC was applied."
            else:
                record["posthoc_cage_note"]="MISSING_TIME_MATCHED_COEFFICIENTS"
        rows=[]
        # near-node debugging rows: ~100-500; no mesh output mutation
        loc=np.argwhere(cage)
        for e,i,j in loc:
            rows.append({"elem_local":int(e)+1,"i":int(i)+1,"j":int(j)+1,
                         "z_over_a":float((field["z"][e,i,j]-zc)/a),
                         "R_over_a":float((field["R"][e,i,j]-rc)/a),
                         "s_over_a":float(np.hypot(field["z"][e,i,j]-zc,field["R"][e,i,j]-rc)/a),
                         "Uz_over_U":float(field["uz"][e,i,j]/U),
                         "UR_over_U":float(field["ur"][e,i,j]/U)})
        csv_write(output/("P%02d_S1_candidate_nodes.csv" % (field["n"]-1)),rows)
    return record


def lagrange_weights(t,nodes,bary):
    d=t-nodes
    k=np.argmin(np.abs(d))
    if abs(d[k])<1e-12:
        l=np.zeros(len(nodes));l[k]=1
        return l
    w=bary/d
    return w/w.sum()


def surface_SEM(field,a,zc,rc,nmu=96,U=1.0):
    """Read actual SEM polynomial trace precisely s=a (a DIAGNOSTIC extension)."""
    n=field["n"]
    poly=Legendre.basis(n-1)
    nodes=np.r_[-1.,poly.deriv().roots(),1.]
    bary=np.array([1/np.prod(nodes[i]-np.delete(nodes,i)) for i in range(n)])
    zz,rr=field["z"],field["R"]
    # Only elements very near particle surface
    bounds=np.c_[zz.min((1,2)),zz.max((1,2)),rr.min((1,2)),rr.max((1,2))]
    near=np.flatnonzero((bounds[:,1]>zc-1.25*a)&(bounds[:,0]<zc+1.25*a)&
                        (bounds[:,3]>rc-1e-10)&(bounds[:,2]<rc+1.25*a))
    mu,w=leggauss(nmu)
    uz=np.full(nmu,np.nan);ur=np.full(nmu,np.nan)
    for q,m in enumerate(mu):
        tgt=np.array([zc+a*m,rc+a*np.sqrt(1-m*m)])
        cand=[e for e in near if bounds[e,0]-a*1e-4<=tgt[0]<=bounds[e,1]+a*1e-4
               and bounds[e,2]-a*1e-4<=tgt[1]<=bounds[e,3]+a*1e-4]
        cand.sort(key=lambda e:(.5*(bounds[e,0]+bounds[e,1])-tgt[0])**2+
                              (.5*(bounds[e,2]+bounds[e,3])-tgt[1])**2)
        for e in cand:
            Z=zz[e];R=rr[e]
            xi=2*(tgt[0]-bounds[e,0])/(bounds[e,1]-bounds[e,0])-1
            eta=2*(tgt[1]-bounds[e,2])/(bounds[e,3]-bounds[e,2])-1
            xi=np.clip(xi,-0.9,0.9);eta=np.clip(eta,-0.9,0.9)
            ok=False
            for _ in range(30):
                Lx=lagrange_weights(xi,nodes,bary)
                Ly=lagrange_weights(eta,nodes,bary)
                z0=float(Lx@Z@Ly);r0=float(Lx@R@Ly)
                delta=np.array([z0-tgt[0],r0-tgt[1]])
                if max(abs(delta))<1e-12:
                    ok=True;break
                h=1e-6
                Lxh=lagrange_weights(xi+h,nodes,bary)
                Lyh=lagrange_weights(eta+h,nodes,bary)
                J=np.array([[(Lxh@Z@Ly-z0)/h,(Lx@Z@Lyh-z0)/h],
                            [(Lxh@R@Ly-r0)/h,(Lx@R@Lyh-r0)/h]])
                try: d=np.linalg.solve(J,delta)
                except np.linalg.LinAlgError:break
                if not np.isfinite(d).all():break
                xi-=d[0];eta-=d[1]
                if max(abs(xi),abs(eta))>2:break
            if ok and max(abs(xi),abs(eta))<=1+1e-6:
                Lx=lagrange_weights(xi,nodes,bary)
                Ly=lagrange_weights(eta,nodes,bary)
                uz[q]=float(Lx@field["uz"][e]@Ly)
                ur[q]=float(Lx@field["ur"][e]@Ly)
                break
    ok=np.isfinite(uz)&np.isfinite(ur)
    if not all(ok):
        return {"status":"UNLOCATED","located":int(ok.sum()),"expected":len(mu)},[]
    sn=np.sqrt(1-mu**2)
    un=uz*mu+ur*sn
    ut=-uz*sn+ur*mu
    norm=2*np.pi
    mean=lambda x:float(np.dot(w,x)/2)
    out={"status":"SEM_TRACE_DIAGNOSTIC_NOT_PHYSICAL_BC",
         "located":int(ok.sum()),"expected":len(mu),
         "surface_RMS_un_over_U":float(np.sqrt(mean(un**2))/U),
         "surface_RMS_ut_over_U":float(np.sqrt(mean(ut**2))/U),
         "surface_max_abs_un_over_U":float(np.max(np.abs(un))/U),
         "surface_max_abs_ut_over_U":float(np.max(np.abs(ut))/U),
         "SEM_surface_signed_flux_over_pi_a2U":float(2*np.dot(w,un)/U),
         "SEM_surface_absolute_flux_over_pi_a2U":float(2*np.dot(w,np.abs(un))/U)}
    rows=[{"theta_degrees":float(np.degrees(np.arccos(m))),"mu":float(m),
           "GLweight":float(wi),"Un_SEM_over_U":float(x/U),
           "Ut_SEM_over_U":float(y/U)}
          for m,wi,x,y in zip(mu,w,un,ut)]
    return out,rows


def sample_expected_gids(stage):
    if stage==37:nz,nr,spacing=120,40,0.125
    elif stage==39:nz,nr,spacing=240,80,0.0625
    else:raise ValueError(stage)
    ids=set()
    for iz in range(nz):
        z=-5+(iz+.5)*spacing
        for ir in range(nr):
            R=(ir+.5)*spacing
            if math.hypot(z,R)>=1.30:ids.add(iz*nr+ir+1)
    return ids


def sample_audit(case,stage,mode):
    pat=re.compile(fr"stage{stage}_samples_r(\d{{5}})_t(\d{{6}})\.dat$")
    files=defaultdict(list)
    for p in case.glob(f"stage{stage}_samples_r*_t*.dat"):
        m=pat.match(p.name)
        if m:files[int(m.group(2))].append((int(m.group(1)),p))
    if not files:return [{"stage":stage,"step":None,"status":"NO_SAMPLE_FILES"}]
    steps=sorted(files)
    if mode=="last":steps=steps[-1:]
    elif mode=="none":return []
    target=sample_expected_gids(stage)
    out=[]
    for st in steps:
        lst=files[st]
        found=set();dupes=0;bad_rc=0;bad_ids=0;time_min=math.inf;time_max=-math.inf
        for rank,p in lst:
            with p.open(errors="replace") as f:
                for line in f:
                    if not line.strip() or line.startswith("#"): continue
                    items=line.split()
                    if len(items)<13:continue
                    try:
                        gid=int(items[0]);rc=int(items[12]);thetime=num(items[2])
                    except ValueError:continue
                    if gid in found:dupes+=1
                    found.add(gid)
                    bad_rc+=int(rc>=2)
                    bad_ids+=int(gid not in target)
                    time_min=min(time_min,thetime)
                    time_max=max(time_max,thetime)
        expected_rank=rank_count(case)
        missing=expected_rank-len(set(r for r,p in lst))
        exact=found==target and dupes==0 and bad_rc==0 and missing==0
        out.append({"stage":stage,"step":st,"status":"COMPLETE" if exact else "INCOMPLETE",
                    "ranks_found":len(lst),"expected_ranks":expected_rank,
                    "unique_points":len(found),"expected_points":len(target),
                    "missing_points":len(target-found),"unexpected_points":len(found-target),
                    "duplicate_gids":dupes,"bad_findpts_rc":bad_rc,
                    "missing_rank_files":missing,"time_min":time_min,"time_max":time_max})
    return out


def ring_audit(case,mode,U,output):
    files=defaultdict(list)
    pat=re.compile(r"stage38_rings_r(\d{5})_t(\d{6})\.dat")
    for p in case.glob("stage38_rings_r*_t*.dat"):
        m=pat.fullmatch(p.name)
        if m:files[int(m.group(2))].append((int(m.group(1)),p))
    if not files:return [],[],{"status":"NO_STAGE38_FILES"}
    steps=sorted(files)
    if mode=="last":steps=steps[-1:]
    if mode=="none":return [],[],{"status":"SKIPPED"}
    detail=[];summary=[]
    for st in steps:
        # Each checkpoint has rank shards; perform weighted metrics on the
        # actual 7*48 complete angle grid, never silently average missing nodes.
        data={}
        duplicates=0;rc_fail=0
        for rank,path in files[st]:
            for row in records(path,RING_COLUMNS):
                rid,tid=int(row["ringID"]),int(row["thetaID"])
                if (rid,tid) in data:duplicates+=1
                data[(rid,tid)]=row
                rc_fail+=int(row["rc"]>=2)
        good=(len(data)==7*48 and duplicates==0 and rc_fail==0
              and len(files[st])==rank_count(case))
        for rid,radius in enumerate(RING_RADII,1):
            arr=[data.get((rid,i)) for i in range(1,49)]
            if any(v is None for v in arr):
                summary.append({"step":st,"s_over_a":radius,
                                "status":"INCOMPLETE_RING","number_found":sum(v is not None for v in arr)})
                continue
            w=np.array([v["GLweight"] for v in arr])
            mu=np.array([v["mu"] for v in arr])
            uz=np.array([v["Uz"] for v in arr])
            ur=np.array([v["Ur"] for v in arr])
            ulz=np.array([v["UzLamb"] for v in arr])
            ulr=np.array([v["UrLamb"] for v in arr])
            p=np.array([v["pGlobal"] for v in arr])
            lp=np.array([v["pLamb"] for v in arr])
            if np.any(w<=0) or abs(w.sum()-2)>1e-5:
                summary.append({"step":st,"s_over_a":radius,
                                "status":"INVALID_GL_WEIGHTS"})
                continue
            stheta=np.sqrt(np.maximum(0,1-mu**2))
            dUz,dUr=uz-ulz,ur-ulr
            dun=dUz*mu+dUr*stheta
            dut=-dUz*stheta+dUr*mu
            dp=p-lp
            dp=dp-np.dot(w,dp)/sum(w)
            normw=sum(w)
            rms=lambda x:float(np.sqrt(np.dot(w,x*x)/normw))
            row={"step":st,"time":float(arr[0]["time"]),"s_over_a":radius,
                 "status":"COMPLETE" if good else "CHECK_RANKS_OR_POINTS",
                 "RMS_SEM_Lamb_speed_over_U":float(np.sqrt((np.dot(w,dUz*dUz+dUr*dUr)/normw))/U),
                 "RMS_SEM_Lamb_normal_over_U":rms(dun)/U,
                 "RMS_SEM_Lamb_tangent_over_U":rms(dut)/U,
                 "RMS_gauge_free_pressure_difference":rms(dp),
                 "max_SEM_Lamb_speed_over_U":float(np.max(np.hypot(dUz,dUr))/U),
                 "number_found":len(arr)}
            summary.append(row)
            for v,duz,dur,xn,xt,dpress in zip(arr,dUz,dUr,dun,dut,dp):
                detail.append({"step":st,"s_over_a":radius,
                               "theta_degrees":float(np.degrees(np.arccos(v["mu"]))),
                               "mu":v["mu"],"GLweight":v["GLweight"],
                               "Uz_SEM":v["Uz"],"Ur_SEM":v["Ur"],
                               "Uz_Lamb":v["UzLamb"],"Ur_Lamb":v["UrLamb"],
                               "delta_Uz":duz,"delta_Ur":dur,
                               "delta_Un":xn,"delta_Ut":xt,
                               "pressure_gauge_free_difference":dpress})
    return summary,detail,{"status":"PARSED","steps":steps}


def analyze_case(case,P,args,out):
    notes=[]
    source=source_check(case)
    geom=read_cage_geometry(case/"stage37_cage_audit.dat")
    H=last_by_step(records(case/"stage37_convergence_history.dat",HISTORY_COLUMNS))
    sig=read_signature(case/"stage35AD_signature.dat")
    coeff8=read_coeff8(case/"stage35AD_coeff8.dat")
    row={"P":P,"case":case.name,
         "source_mode":source.get("configured_stage9_mode"),
         "mpi":rank_count(case),
         "history_n_checkpoints":len(H),
         "signature_n_records":len(sig),
         "coeff8_n_records":len(coeff8)}
    if geom:
        row.update({"geometry_u_count":geom["u_count"],
                    "geometry_p_count":geom["p_count"],
                    "geometry_gap_q_minus_Umax":geom["gap"],
                    "geometry_status":geom["geometry_flag_recomputed"],
                    "geometry_source_status":geom["source_status"]})
    else: notes.append("stage37_cage_audit.dat missing")
    if H:
        h=H[-1]
        for k in HISTORY_COLUMNS:
            row["logged_"+k]=h[k]
        row["history_last_step"]=int(h["step"])
        row["history_last_time"]=h["time"]
    else:notes.append("stage37_convergence_history.dat missing")
    if sig:
        row["signature_last_step"]=int(sig[-1]["step"])
        row["signature_last_time"]=sig[-1]["time"]
    else:notes.append("stage35AD_signature.dat missing")
    last_coeff=None
    if coeff8 and sig:
        for c in coeff8:
            s=next((x for x in sig if x["step"]==int(c["step"])),None)
            if s is None:continue
            mode=int(c["n"])-1
            if 0<=mode<8:
                vals=(abs(c["Pcommit"]-s["P"][mode]),abs(c["Phicommit"]-s["Phi"][mode]))
                if max(vals)>1e-6: notes.append(f"coeff signature mismatch step={c['step']} mode={c['n']} diff={max(vals):.3e}")
    field_data=None
    if not args.no_native_field:
        try:
            c=sig[-1] if sig else None
            native=native_check(case,args.radius,args.center_z,args.center_R,
                                args.Uinf,args.nu,c,out,geom,args.field_name)
            row.update({"native_"+k:v for k,v in native.items()})
            if native["status"]!="FIELD_READ":notes.append(native["status"])
            if native.get("cage_rebuild_vs_stage37_audit")=="MISMATCH":
                notes.append("Rebuilt candidate cage does not reproduce U20 native geometry audit. Do not treat candidate-node target as proven.")
        except Exception as e:
            notes.append(f"native field check ERROR {type(e).__name__}: {e}")
            row["native_status"]="ERROR"
        try:
            fpath=case/args.field_name
            if fpath.exists():
                f=read_xup_field(fpath)
                s,detail=surface_SEM(f,args.radius,args.center_z,args.center_R,args.n_angle,args.Uinf)
                row.update({"surface_"+k:v for k,v in s.items()})
                if detail:csv_write(out/f"P{P:02d}_SEM_surface_trace.csv",detail)
                if s["status"]!="SEM_TRACE_DIAGNOSTIC_NOT_PHYSICAL_BC":notes.append("Surface trace points unlocated")
        except Exception as e:
            notes.append(f"surface SEM check ERROR {type(e).__name__}: {e}")
    ring_rows,ring_details,ringmeta=ring_audit(case,args.ring_checkpoints,args.Uinf,out)
    for r in ring_rows:r["P"]=P
    if ring_details:
        for r in ring_details:r["P"]=P
        csv_write(out/f"P{P:02d}_ring_profile.csv",ring_details)
    if ring_rows:
        rr=sorted(ring_rows,key=lambda x:(x["step"],x["s_over_a"]))
        for r in rr:
            if r["step"]==max(x["step"] for x in rr) and math.isclose(r["s_over_a"],1.14):
                row["stage38_RMS_SEM_Lamb_s114_over_U"]=r.get("RMS_SEM_Lamb_speed_over_U")
        if any(r["status"]!="COMPLETE" for r in ring_rows):
            notes.append("Some Stage38 ring checkpoints incomplete; see detailed ring CSV")
    else:notes.append("stage38 ring files missing")
    samples=[]
    for st in (37,39):
        samples.extend(sample_audit(case,st,args.sample_checkpoints))
    for s in samples:s["P"]=P
    if any(s.get("status")=="INCOMPLETE" for s in samples):
        notes.append("Stage37/39 sample point integrity warning")
    # Pressure mean-free lift logger
    lift=records(case/"stage35BQ_lift_diag.dat",
                 ("step","time","lift_norm","lift_applied_norm",
                  "rhs_orig_norm","rhs_after_norm","applied_to_orig",
                  "after_to_orig","lift_cosine"))
    if lift:
        row["lift_n_records"]=len(lift)
        row["lift_last_applied_to_original"]=lift[-1]["applied_to_orig"]
        row["lift_last_after_to_original"]=lift[-1]["after_to_orig"]
    # Existing stage27 projector residual diagnostics if present.
    p27=records(case/"stage27_postsolve_diag.dat",
                ("step","time","pnmax","meanPr","meanPbc","rawRes","gaugeFreeRes"))
    if p27:
        row["stage27_last_gaugefree_res"]=p27[-1]["gaugeFreeRes"]
    stages=[
        {"P":P,"check":"SOURCE_MODE1008","status":"CONFIRMED" if source.get("supported_offline_mask_rebuild") else "UNVERIFIED",
         "detail":"Uout-S1 / Pin-S1 from set.usr mode=1008"},
        {"P":P,"check":"CAGE_GEOMETRY","status":"MEASURED" if geom else "NOT_RECORDED",
         "detail":f"geometry={geom}"[:300] if geom else ""},
        {"P":P,"check":"CAGE_VELOCITY_HISTORY","status":"MEASURED" if H else "NOT_RECORDED",
         "detail":"U20 cage_u_res saved diagnostic (computed by physalis_update_velocity_cage_residual)"},
        {"P":P,"check":"PRESSURE_CAGE_HISTORY","status":"MEASURED" if H else "NOT_RECORDED",
         "detail":"cage_p_res in stage37_convergence_history.dat"},
        {"P":P,"check":"INTERIOR_GLL_FINAL","status":"MEASURED" if row.get("native_status")=="FIELD_READ" else "NOT_AVAILABLE",
         "detail":"final field inside GLL nodes; NOT proof of actual physical particle interior fluid"},
        {"P":P,"check":"SEM_LAMB_LOCAL_RINGS","status":"MEASURED" if ring_rows else "NOT_RECORDED",
         "detail":"stage38 rings from 1.05a to 1.5a; not necessarily exact cage nodes"},
        {"P":P,"check":"PRE_VS_POST_PRESSURE_CORRECTION","status":"NOT_RECORDED",
         "detail":"saved poststep field cannot recover BEFORE and AFTER correction in same step"},
        {"P":P,"check":"SURFACE_TRACE_PHYSICAL_LEAKAGE","status":"NOT_ESTABLISHED",
         "detail":"SEM polynomial trace is not necessarily the physical Lamb boundary velocity"},
        {"P":P,"check":"EXTERIOR_CONTAMINATION_CAUSALITY","status":"NOT_ESTABLISHED",
         "detail":"observational postprocessing cannot prove causal contamination; needs controlled experiment"},
    ]
    row["notes"]="; ".join(notes)
    return row,H,ring_rows,samples,stages,source


def plots(out,summary,hist,ring):
    try:
        import matplotlib
        matplotlib.use("Agg")
        import matplotlib.pyplot as plt
    except ImportError:return
    plt.rcParams.update({"font.family":"serif","font.size":14,
                         "axes.labelsize":16,"axes.titlesize":17,
                         "savefig.dpi":220})
    def make(xseries,name,ylabel,log=True):
        plt.figure(figsize=(9,5.6))
        n=0
        for x,y,label in xseries:
            if len(x)==0:continue
            x=np.asarray(x,float);y=np.asarray(y,float)
            m=np.isfinite(x)&np.isfinite(y)
            if log:m &= y>0
            if not m.any():continue
            plt.plot(x[m],y[m],marker="o",ms=4,label=label);n+=1
        if n==0:plt.close();return
        if log:plt.yscale("log")
        plt.xlabel("Polynomial order P" if name.endswith("vs_P") else
                   "Physical time" if name.endswith("history") else "s/a")
        plt.ylabel(ylabel);plt.legend(fontsize=11);plt.grid(True,which="both",alpha=.25)
        plt.tight_layout();plt.savefig(out/f"Figure_{name}.png");plt.close()

    def pplot(key,name,ylabel):
        xx=[x["P"] for x in summary if isinstance(x.get(key), (int,float,np.number))]
        yy=[x[key] for x in summary if isinstance(x.get(key), (int,float,np.number))]
        make([(xx,yy,name)],name,ylabel)

    pplot("logged_cage_u_res","U20_logged_cage_velocity_res_vs_P",
          "Logged cage velocity RMS mismatch / reference speed")
    pplot("logged_cage_p_res","U20_logged_cage_pressure_res_vs_P",
          "Logged pressure cage residual")
    pplot("native_interior_unique_RMS_over_U","U20_inside_GLL_RMS_vs_P",
          "Interior GLL numerical velocity RMS / U∞")
    pplot("native_posthoc_candidate_cage_RMS_mismatch_over_U",
          "U20_posthoc_candidate_cage_mismatch_vs_P",
          "Posthoc candidate cage mismatch / U∞ (time lag unverified)")
    pplot("surface_surface_RMS_un_over_U","U20_SEM_surface_normal_RMS_vs_P",
          "SEM surface trace normal RMS / U∞ (not physical leakage)")
    pplot("surface_surface_RMS_ut_over_U","U20_SEM_surface_tangent_RMS_vs_P",
          "SEM surface trace tangent RMS / U∞ (not physical slip)")

    make([([r["time"] for r in hist if r["P"]==P],
            [r["cage_u_res"] for r in hist if r["P"]==P],f"P{P}")
          for P in ORDERS],"U20_cage_velocity_res_history",
         "Logged cage velocity RMS mismatch / reference speed")
    if ring:
        max_step={P:max(r["step"] for r in ring if r["P"]==P)
                  for P in {r["P"] for r in ring}}
        make([([r["s_over_a"] for r in ring if r["P"]==P and r["step"]==max_step[P]],
               [r.get("RMS_SEM_Lamb_speed_over_U",np.nan) for r in ring if r["P"]==P and r["step"]==max_step[P]],f"P{P}")
             for P in sorted(max_step)],
             "U20_SEM_Lamb_ring_RMS_vs_radius",
             "RMS |uSEM - uLamb| / U∞")


def self_test():
    from tempfile import TemporaryDirectory
    with TemporaryDirectory() as td:
        root=Path(td)
        f=root/"stage37_convergence_history.dat"
        f.write_text("# step time dt Fz coeff_resid cage_u_res cage_p_res div_norm P1 Phi1 CFL Praw Phiraw\n"+
                     "1000 0.02 2e-5 1.1 0.01 0.02 0.03 0.004 1 2 0.25 1.1 2.1\n")
        h=records(f,HISTORY_COLUMNS)
        assert len(h)==1 and abs(h[0]["cage_u_res"]-.02)<1e-12
        # Analytical zero field: every shape should produce zeros for zero coefficients.
        z,rr=lamb3(np.linspace(-.97,.97,23),np.linspace(1,1.5,23),
                    np.zeros(8),np.zeros(8),.005,.0001)
        assert max(np.max(abs(z)),np.max(abs(rr)))==0
        # Independent fixture from the U20 s35ad_axisym8_vel port.
        pp=np.zeros(8);ff=np.zeros(8);pp[2]=1.234;ff[2]=-.456
        axial,radial=lamb3(np.array([.37]),np.array([1.03]),pp,ff,.005,.0001)
        assert np.allclose([radial[0],axial[0]],
                           [-1.1012176229944176e-4,5.2336412795869190e-4],
                           rtol=1e-11,atol=1e-14)
        # Fake element: four GLL lines cross unit sphere near a known point.
        field={"z":np.array([np.repeat(np.linspace(-1.5,1.5,5)[:,None],5,axis=1)]),
               "R":np.array([np.repeat(np.linspace(0,1.5,5)[None,:],5,axis=0)])}
        inside,cage=local_s1_mask(field,1,0,0)
        assert inside.sum()>0 and cage.sum()>0 and not np.any(cage&inside)
        for stage in [37,39]:
            exp=sample_expected_gids(stage)
            assert len(exp)>0 and (int(5/(0.125 if stage==37 else 0.0625))*(40 if stage==37 else 80)+1) not in exp
    print("SELF-TEST PASS: history parsing, Lamb zero fixture, Uout-S1 topology, stage37/39 grid generation")


def main():
    ap=argparse.ArgumentParser(description=__doc__,formatter_class=argparse.ArgumentDefaultsHelpFormatter)
    ap.add_argument("--root",type=Path,default=Path("."))
    ap.add_argument("--orders",type=int,nargs="+",default=list(ORDERS))
    ap.add_argument("--output",type=Path,default=None)
    ap.add_argument("--field-name",default="set0.f00004")
    ap.add_argument("--radius",type=float,default=.005,help="sphere radius in cm")
    ap.add_argument("--Uinf",type=float,default=1.,help="free-stream velocity in cm/s")
    ap.add_argument("--nu",type=float,default=.0001,help="kinematic viscosity in cm^2/s")
    ap.add_argument("--center-z",type=float,default=0.)
    ap.add_argument("--center-R",type=float,default=0.)
    ap.add_argument("--n-angle",type=int,default=96)
    ap.add_argument("--no-native-field",action="store_true",
                    help="Skip expensive binary-field and surface trace analysis")
    ap.add_argument("--ring-checkpoints",choices=("last","all","none"),default="all")
    ap.add_argument("--sample-checkpoints",choices=("last","all","none"),default="all")
    ap.add_argument("--self-test",action="store_true")
    args=ap.parse_args()
    if args.self_test:self_test();return
    if args.radius<=0 or args.Uinf<=0 or args.nu<=0:ap.error("Radius,Uinf,nu must be positive")
    root=args.root.resolve()
    if not root.is_dir():ap.error(f"Case root absent: {root}")
    out=(args.output or root/"U20_COUPLING_AUDIT_RESULTS").resolve()
    out.mkdir(parents=True,exist_ok=True)
    all_summary=[];all_history=[];all_ring=[];all_samples=[];all_stages=[];metas={}
    print(f"U20 coupling audit root: {root}",flush=True)
    for P in args.orders:
        print(f"\n[P{P}] Inspecting...",flush=True)
        try:
            case=case_dir(root,P)
            rec,H,R,S,stages,meta=analyze_case(case,P,args,out)
        except Exception as e:
            print(f"[P{P}] ERROR: {e}",file=sys.stderr,flush=True)
            rec={"P":P,"error":f"{type(e).__name__}: {e}"}
            H=[];R=[];S=[];stages=[{"P":P,"check":"CASE","status":"ERROR","detail":str(e)}]
            meta={"error":str(e)}
        for h in H:h["P"]=P
        all_summary.append(rec);all_history+=H;all_ring+=R;all_samples+=S;all_stages+=stages;metas[str(P)]=meta
        print(f"  logged cage_u_res={rec.get('logged_cage_u_res','N/A')}; "
              f"interior GLL RMS={rec.get('native_interior_unique_RMS_over_U','N/A')}; "
              f"cage geometry rebuild={rec.get('native_cage_rebuild_vs_stage37_audit','N/A')}",flush=True)
    csv_write(out/"U20_summary_vs_P.csv",all_summary)
    csv_write(out/"U20_cage_convergence_history.csv",all_history)
    csv_write(out/"U20_stage38_ring_metrics.csv",all_ring)
    csv_write(out/"U20_stage37_39_sample_integrity.csv",all_samples)
    csv_write(out/"U20_validation_status.csv",all_stages)
    manifest={
        "root":str(root),"orders":args.orders,"actual_source":"U20 set.usr (case files)",
        "not_simulation":"OFFLINE read-only",
        "methods":{
            "cage_history":"stage37_convergence_history writer uses bm1-weighted RMS SEM minus prescribed cage velocities, normalized by sm_vt",
            "S1_geometry":"U20 mode1008 graph-crossing first exterior velocity layer; dsop propagated on shared GLL points",
            "native_mismatch":"computed with final stage35AD_signature coeffs, which MAY NOT BE cage coefficients used during saved flow step",
            "stage38":"exact saved SEM and Lamb ring samples at same step; local region only",
            "interior":"unique GLL velocity statistics for s<a; does not demonstrate physical fluid in solid",
            "surface":"SEM polynomial trace at s=a; not automatically physical no-slip error",
        },
        "not_recoverable_offline":["pre-vs-post pressure correction constrained GLL values",
            "actual BC targets for each cage GLL node at each intermediate step",
            "causal proof interior numerical velocity contaminates exterior flow"],
        "per_P":metas,
    }
    (out/"U20_validation_manifest.json").write_text(json.dumps(manifest,indent=2,default=str))
    plots(out,all_summary,all_history,all_ring)
    print(f"\nOutputs: {out}")
    print("IMPORTANT: 'NOT_RECORDED' or 'NOT_ESTABLISHED' is NOT a PASS. No CFD rerun was performed.")


if __name__=="__main__":
    main()
