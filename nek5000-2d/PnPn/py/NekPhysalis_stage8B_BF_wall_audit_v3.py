#!/usr/bin/env python3
"""Read-only BF wall comparison, N13 Stage8A archive. Requires numpy, pymech.
Uses output-grid GLL interpolation, not native pressure DOFs. No CFD.
"""
import argparse, csv, hashlib, io, json, tarfile
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import Legendre, leggauss, legvander
A=.005
NU=1e-4
RHO=1.
def lamb(zr,c,a,nu,rho):
    z,r=np.moveaxis(np.asarray(zr),-1,0)
    s=np.hypot(z,r)/a
    if np.any(s<=1e-12): raise ValueError("singular Lamb continuation")
    x=z/(a*s); st=r/(a*s)
    un=np.zeros_like(s); ut=un.copy(); p=un.copy()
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
        un+=nu/a*(pr*P+fr*F)*Y
        ut+=nu/a*(pt*P+ft*F)*dY
        p+=rho*nu**2/a**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P-n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    return np.stack([un*x-ut*st,un*st+ut*x,p],axis=-1)


def archive_read(path):
    with tarfile.open(path) as t:
        def get(name):
            ms=[m for m in t.getmembers() if m.isfile() and Path(m.name).name==name]
            if len(ms)!=1: raise ValueError("missing/duplicate "+name)
            return t.extractfile(ms[0]).read()
        c=np.loadtxt(io.BytesIO(get("N13_D72_frozen_Lamb_coeff.dat")))
        h=np.loadtxt(io.BytesIO(get("ne_coeff_history.dat")))
        audit=json.loads(get("N13_ORIGINAL_PHYSALIS_FORCE_AUDIT.json"))
    if c.shape!=(3,2) or h.shape!=(120003,8) or not np.isfinite(h).all():
        raise ValueError("invalid coefficient history")
    if not np.array_equal(h[:,0],np.repeat(np.arange(40001),3)) or not np.array_equal(h[:,1],np.tile([1,2,3],40001)):
        raise ValueError("history coverage")
    if not np.array_equal(c,h[-3:,6:8]): raise ValueError("coefficient mismatch")
    if max(audit["lamb_wall_force"][k] for k in ["ring_crosscheck_max_velocity_rms","ring_crosscheck_max_gauge_free_pressure_rms"])>1e-7:
        raise ValueError("Lamb phase check failed")
    return c,h,audit

def basis(x,n):
    g=np.r_[-1.,Legendre.basis(n-1).deriv().roots(),1.]
    inv=np.linalg.inv(legvander(g,n-1))
    return legvander(x,n-1)@inv, np.column_stack([Legendre.basis(k).deriv()(x) for k in range(n)])@inv

def face_eval(arr,face,q):
    # arr indexed [eta,xi,component]; derivatives columns xi,eta
    n=arr.shape[0]
    x,y=(np.full_like(q,face[1]),q) if face[0]==0 else (q,np.full_like(q,face[1]))
    bx,dx=basis(x,n); by,dy=basis(y,n)
    f=lambda a,b:np.einsum("qi,qj,ijc->qc",a,b,arr,optimize=True)
    return f(by,bx),np.stack([f(by,dx),f(dy,bx)],axis=-1)

def wall_samples(elements,order,tol,mode="stored"):
    expected={(1+8*i,0,-1 if i<11 else 1) for i in range(12)}
    poles={(1,0,-1),(89,0,1)}
    q,w=leggauss(order)
    allrows=[]; intervals=[]; faces=[]
    for eid,arr in elements:
        if arr.ndim!=3 or arr.shape[0]!=arr.shape[1] or arr.shape[2]!=5 or not np.isfinite(arr).all(): raise ValueError("bad element")
        for face in [(0,-1),(0,1),(1,-1),(1,1)]:
            edge=arr[:,0 if face[1]==-1 else -1,:2] if face[0]==0 else arr[0 if face[1]==-1 else -1,:,:2]
            key=(int(eid),*face)
            defect=float(np.max(abs(np.linalg.norm(edge,axis=1)/A-1)))
            if key not in expected:
                if defect<=tol: raise ValueError("unexpected spherical face "+str(key))
                continue
            limit=6e-4 if key in poles else tol
            if defect>limit: raise ValueError("wall nodal radius defect "+str(key))
            if np.max(abs(np.linalg.norm(edge[[0,-1]],axis=1)/A-1))>tol:
                raise ValueError("wall endpoints "+str(key))
            v,d=face_eval(arr,face,q)
            xy=v[:,:2]; r=np.linalg.norm(xy,axis=1); normal=xy/r[:,None]
            if np.any(xy[:,1]<=0) or np.max(abs(r/A-1))>limit: raise ValueError("invalid wall geometry")
            jac=d[:,:2,:]
            if np.any(np.linalg.det(jac)<=1e-18): raise ValueError("singular wall Jacobian")
            grad=d[:,2:4,:]@np.linalg.inv(jac)
            tangent=np.c_[-normal[:,1],normal[:,0]]
            curve=jac[:,:,1-face[0]]
            ds=2*np.pi*xy[:,1]*np.linalg.norm(curve,axis=1)*w
            stress=NU*(grad+grad.transpose(0,2,1))
            
            # use common ideal sphere normal; audit mismatch to actual curved face
            tangent_geo=curve/np.linalg.norm(curve,axis=1)[:,None]
            normal_defect=abs(np.sum(tangent_geo*normal,axis=1))
            theta=np.arctan2(normal[:,1],normal[:,0])
            geo=np.c_[tangent_geo[:,1],-tangent_geo[:,0]]
            geo*=np.where(np.sum(geo*normal,axis=1)>=0,1.,-1.)[:,None]
            if mode=="stored":
                nforce=geo
            else:
                nforce=normal
                ds=2*np.pi*A*A*np.sin(theta)*abs(
                    (xy[:,0]*curve[:,1]-xy[:,1]*curve[:,0])/r**2)*w
            tr=np.einsum("nij,nj->ni",stress,nforce)
            # Store actual axial viscous traction via projections onto ideal n,t.
            # Pressure axial component is tracked separately.

            if not (np.all(np.diff(theta)>0) or np.all(np.diff(theta)<0)): raise ValueError("nonmonotone wall face")
            ends=np.arctan2(edge[[0,-1],1],edge[[0,-1],0])
            intervals.append(sorted(ends.tolist()))
            faces.append([int(eid),int(face[0]),int(face[1])])
            allrows.append(np.c_[theta,ds,r/A-1,v[:,2:4],v[:,4],np.sum(tr*tangent,axis=1),np.sum(tr*normal,axis=1),normal_defect,nforce[:,0],nforce[:,1]])
    if set(map(tuple,faces))!=expected or len(faces)!=12: raise ValueError("expected 12 audited faces")
    if not allrows: raise ValueError("no spherical faces detected; check coordinate units/mesh")
    iv=np.array(sorted(intervals))
    gap=max(abs(iv[0,0]),abs(iv[-1,1]-np.pi),np.max(abs(iv[1:,0]-iv[:-1,1])) if len(iv)>1 else 0)
    if gap>1e-5: raise ValueError("wall faces do not cover sphere exactly: "+str(gap))
    d=np.vstack(allrows); d=d[np.argsort(d[:,0])]
    if abs(d[:,1].sum()/(4*np.pi*A*A)-1)>(2e-4 if mode=="stored" else 1e-8): raise ValueError("wall area mismatch")
    return d,faces,float(gap)

def geometry_audit(elements,root,idx,tol):
    rows=[]
    q,_=leggauss(64)
    for eid,arr in elements:
        for face in [(0,-1),(0,1),(1,-1),(1,1)]:
            edge=arr[:,0 if face[1]==-1 else -1,:2] if face[0]==0 else arr[0 if face[1]==-1 else -1,:,:2]
            radii=np.linalg.norm(edge,axis=1)/A
            ends=np.arctan2(edge[[0,-1],1],edge[[0,-1],0])*180/np.pi
            err=float(np.max(abs(radii-1)))
            row=dict(eid=int(eid),axis=face[0],side=face[1],theta_start_deg=float(ends[0]),theta_end_deg=float(ends[1]),
                min_radius_a=float(radii.min()),max_radius_a=float(radii.max()),max_radius_defect_a=err,
                endpoint_defect_a=float(np.max(abs(radii[[0,-1]]-1))),min_R_a=float(edge[:,1].min()/A),
                accepted=bool(err<=tol),quadrature_radius_defect_a=None)
            if err<=0.05 or row["endpoint_defect_a"]<=0.05:
                v,_=face_eval(arr,face,q)
                row["quadrature_radius_defect_a"]=float(np.max(abs(np.linalg.norm(v[:,:2],axis=1)/A-1)))
            rows.append(row)
    with (root/("geometry_faces_%02d.csv"%idx)).open("w",newline="") as f:
        writer=csv.DictWriter(f,fieldnames=list(rows[0]))
        writer.writeheader(); writer.writerows(rows)
    sweeps=[]
    for t in sorted(set([tol,1e-7,1e-6,1e-5,1e-4,1e-3,1e-2,0.05])):
        accepted=[r for r in rows if r["max_radius_defect_a"]<=t]
        iv=sorted((min(r["theta_start_deg"],r["theta_end_deg"]),max(r["theta_start_deg"],r["theta_end_deg"]),r["eid"],r["axis"],r["side"]) for r in accepted)
        gaps=[]
        if iv:
            end=0.; prev=None
            for lo,hi,eid,axis,side in iv:
                if abs(lo-end)>1e-3:
                    gaps.append(dict(from_deg=end,to_deg=lo,signed_difference_deg=lo-end,previous=prev,next=[eid,axis,side]))
                end=max(end,hi); prev=[eid,axis,side]
            if abs(180-end)>1e-3: gaps.append(dict(from_deg=end,to_deg=180.,signed_difference_deg=180-end,previous=prev,next=None))
        else: gaps=[dict(from_deg=0.,to_deg=180.,signed_difference_deg=180.)]
        sweeps.append(dict(tolerance=t,count=len(iv),intervals=iv,gaps_or_overlaps=gaps))
    report=dict(scope="geometry diagnostic only; tolerance sweep does not authorize force integration",
        tolerance=tol,all_faces=len(rows),sweeps=sweeps,
        nearest_rejected=sorted([r for r in rows if not r["accepted"]],key=lambda r:r["max_radius_defect_a"])[:24])
    (root/("geometry_audit_%02d.json"%idx)).write_text(json.dumps(report,indent=2,allow_nan=False))
    return report

def compare(d,c,mode):
    theta,w=d[:,0],d[:,1]; n=np.c_[np.cos(theta),np.sin(theta)]; tang=np.c_[-n[:,1],n[:,0]]
    mean=lambda x:np.dot(w,x)/w.sum()
    rms=lambda x:float(np.sqrt(mean(x*x)))
    L=lamb(A*n,c,A,NU,RHO)
    dh=5e-5
    a=np.array([lamb(A*(1+i*dh)*n,c,A,NU,RHO) for i in range(5)])
    dr=np.einsum("i,ijk->jk",np.array([-25,48,-36,16,-3])/12,a[:,:,:2])/(A*dh)
    ls=NU*np.sum(dr*tang,axis=1); ln=2*NU*np.sum(dr*n,axis=1)
    p=d[:,5]-mean(d[:,5]); lp=L[:,2]-mean(L[:,2])
    sh=d[:,6]; vn=d[:,7]
    scale=.5*RHO*np.pi*A*A
    def force(p,s,v,nz):
        fp=np.dot(w,-p*nz); fv=np.dot(w,s*tang[:,0]+v*n[:,0])
        return dict(pressure_N=float(fp),viscous_N=float(fv),Cd_pressure=float(fp/scale),Cd_viscous=float(fv/scale),Cd=float((fp+fv)/scale))
    f=force(p,sh,vn,d[:,9]); l=force(lp,ls,ln,n[:,0])
    report=dict(mode=mode,traction_scope="projections on ideal sphere directions; stored mode uses actual geometry normal and area; ideal mode uses ideal normal and sphere area but BF fields sampled on stored face",area_m2=float(w.sum()),max_wall_radius_error_a=float(np.max(abs(d[:,2]))),max_normal_geometry_defect=float(np.max(d[:,8])),
      BF_wall_normal_rms=rms(np.sum(d[:,3:5]*n,axis=1)),BF_wall_tangent_rms=rms(np.sum(d[:,3:5]*tang,axis=1)),
      pressure_difference_rms_Pa=rms(p-lp),BF_pressure_rms_Pa=rms(p),shear_difference_rms_Pa=rms(sh-ls),BF_shear_rms_Pa=rms(sh),
      normal_traction_difference_rms_Pa=rms((-p+vn)-(-lp+ln)),
      BF=f,Lamb_on_BF_quadrature=l,pressure_constant_force_N=float(-np.dot(w,d[:,9])*mean(d[:,5])),Cd_relative_difference=float((l["Cd"]-f["Cd"])/max(abs(f["Cd"]),1e-30)))
    return report,np.c_[theta*180/np.pi,w,p,lp,sh,ls,-p+vn,-lp+ln,d[:,3:5]]

def read_elements(path,mesh=None):
    from pymech.neksuite import readnek
    f=readnek(str(path))
    if isinstance(f,int): raise ValueError("readnek failed")
    if int(f.ndim)!=2 or len(f.elem)!=int(f.nel): raise ValueError("expected complete 2D field")
    if len(f.var)<3 or f.var[1]<2 or f.var[2]<1: raise ValueError("velocity/pressure missing")
    geom=f if f.var[0]>=2 else (readnek(str(mesh)) if mesh else None)
    if geom is None or isinstance(geom,int) or geom.var[0]<2 or geom.nel!=f.nel or tuple(geom.lr1)!=tuple(f.lr1): raise ValueError("matching geometry required; provide --mesh")
    ids=np.asarray(f.elmap,dtype=int)
    if not np.array_equal(np.sort(ids),np.arange(1,f.nel+1)): raise ValueError("incomplete element map")
    if not np.array_equal(np.sort(np.asarray(geom.elmap,dtype=int)),np.arange(1,f.nel+1)): raise ValueError("incomplete geometry map")
    def items():
        for i in range(f.nel):
            e=f.elem[i]; g=geom.elem[i]
            yield i+1,np.concatenate([g.pos[:2,0],e.vel[:2,0],e.pres[:1,0]],axis=0).transpose(1,2,0)
    return f,items

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("--archive",required=True)
    p.add_argument("--bf",required=True,nargs="+",help="BF checkpoint files, earlier then final")
    p.add_argument("--mesh",help="matching BF geometry checkpoint if coordinates absent")
    p.add_argument("--out",required=True)
    p.add_argument("--geometry-only",action="store_true")
    p.add_argument("--geometry-tol",type=float,default=2e-6)
    args=p.parse_args()
    root=Path(args.out); root.mkdir(exist_ok=False)
    if args.geometry_tol != 2e-6: raise ValueError("retain audited nonpole tolerance 2e-6")
    c,h,audit=archive_read(args.archive)
    result={"scope":"offline output-grid BF comparison; matched coefficient times and final snapshots; not native traction or CFD validation",
      "N13_step":40000,"N13_time":audit["time"],"N13_analytic_force":audit["lamb_wall_force"],"checkpoints":[]}
    for i,path in enumerate(args.bf):
        f,items=read_elements(path,args.mesh)
        if tuple(f.lr1)!=(25,25,1) or f.nel!=714: raise ValueError("expected BF P24 / 714 elements")
        geometry_audit(items(),root,i,args.geometry_tol)
        if args.geometry_only: continue
        step=int(round(float(f.time)/2e-5))
        if step<0 or step>40000 or abs(step*2e-5-f.time)>1e-8:
            raise ValueError("no matched N13 coefficient time")
        cm=h[3*step:3*step+3,6:8]
        item=dict(path=str(path),time=float(f.time),step=int(f.istep),
                  N13_matched_step=step,modes={})
        for mode in ("stored","ideal"):
            reports={}
            for order in (32,48,64):
                d,faces,gap=wall_samples(items(),order,args.geometry_tol,mode)
                rep,final=compare(d,c,mode)
                matched,matched_csv=compare(d,cm,mode)
                rep.update(faces=faces,max_angular_gap_rad=gap,matched_time=matched)
                reports[str(order)]=rep
            item["modes"][mode]=reports
            for tag,data in (("finalN13",final),("matchedN13",matched_csv)):
                np.savetxt(root/("wall_%02d_%s_%s.csv"%(i,mode,tag)),data,delimiter=",",
                    header="theta_deg,area_weight_m2,p_BF_gf,p_Lamb_gf,shear_BF,shear_Lamb,normal_traction_BF,normal_traction_Lamb,uz_BF,ur_BF",comments="")
        result["checkpoints"].append(item)
    if args.geometry_only:
        print(root); return
    if len(result["checkpoints"])>=2:
        x,y=result["checkpoints"][-2:]
        result["BF_final_two_Cd_change"]=y["modes"]["stored"]["64"]["BF"]["Cd"]-x["modes"]["stored"]["64"]["BF"]["Cd"]
    result["ready_for_time_stepping"]=False
    (root/"BF_wall_audit.json").write_text(json.dumps(result,indent=2,allow_nan=False))
    print(root/"BF_wall_audit.json")
if __name__=="__main__": main()
