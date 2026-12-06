#!/usr/bin/env python3
"""Stage 8F: native quadrature convergence on the frozen N13 restart.
No enriched operators, no CFD time steps, no changes to the source cases.
Requires numpy; prepare reuses the verified D72 zero-step build environment.
"""
import argparse, hashlib, json, csv, shutil, subprocess, re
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


FORTRAN = "\n      subroutine userchk\n      include 'SIZE'\n      include 'TOTAL'\n      integer qf_i,qf_j,qf_e,qf_k,qf_total\n      real qf_a,qf_b,qf_c,qf_d,qf_min,qf_max,qf_s\n      real qf_x(48),qf_w(48),qf_u(48),qf_v(48),qf_p(48)\n      character*80 qf_name\n      logical qf_done\n      save qf_done\n      data qf_done /.false./\n      if (qf_done) return\n      qf_done=.true.\n      if (lx1.ne.7.or.ly1.ne.7.or.lz1.ne.1.or.lx2.ne.5\n     $ .or.ly2.ne.5.or..not.ifaxis.or.ifsplit.or.ifstrs)\n     $ call exitt\n      if (abs(time-0.8d0).gt.1.d-9.or.np.ne.8\n     $ .or.nsteps.ne.0) call exitt\n      ifield=1\n      qf_s=0.005d0*1.14d0\nc Independent direct evaluation using the existing N13 sampler.\n      open(990,file='qf_gl48.in',status='old')\n      do qf_k=1,48\n         read(990,*) qf_x(qf_k),qf_w(qf_k)\n      enddo\n      close(990)\n      call es_native_extract(48,qf_x,qf_s,qf_u,qf_v,qf_p)\n      if (nid.eq.0) then\n         open(990,file='qf_direct48.dat',status='new')\n         do qf_k=1,48\n            write(990,'(5es26.17)') qf_x(qf_k),qf_w(qf_k),\n     $         qf_u(qf_k),qf_v(qf_k),qf_p(qf_k)\n         enddo\n         close(990)\n      endif\nc All element bounds; native node values for every element intersected\nc by the extraction circle. No mapped output-grid pressure.\n      write(qf_name,'(a,i5.5,a)') 'qf_bounds_r',nid,'.dat'\n      open(991,file=qf_name,status='new')\n      write(qf_name,'(a,i5.5,a)') 'qf_nodes_r',nid,'.dat'\n      open(992,file=qf_name,status='new')\n      do qf_e=1,nelv\n         qf_a=xm1(1,1,1,qf_e)\n         qf_b=xm1(lx1,1,1,qf_e)\n         qf_c=ym1(1,1,1,qf_e)\n         qf_d=ym1(1,ly1,1,qf_e)\n         if (qf_b.le.qf_a.or.qf_d.le.qf_c) call exitt\n         write(991,'(i9,4es26.17)') lglel(qf_e),\n     $     qf_a,qf_b,qf_c,qf_d\n         qf_min=sqrt(max(qf_a,-qf_b,0.d0)**2\n     $              +max(qf_c,-qf_d,0.d0)**2)\n         qf_max=sqrt(max(abs(qf_a),abs(qf_b))**2\n     $              +max(abs(qf_c),abs(qf_d))**2)\n         if (qf_min.gt.qf_s+1.d-12.or.\n     $       qf_max.lt.qf_s-1.d-12) cycle\n         do qf_j=1,ly1\n         do qf_i=1,lx1\n            write(992,'(4i9,5es26.17)') lglel(qf_e),1,\n     $        qf_i,qf_j,xm1(qf_i,qf_j,1,qf_e),\n     $        ym1(qf_i,qf_j,1,qf_e),vx(qf_i,qf_j,1,qf_e),\n     $        vy(qf_i,qf_j,1,qf_e),0.d0\n         enddo\n         enddo\n         do qf_j=1,ly2\n         do qf_i=1,lx2\n            write(992,'(4i9,5es26.17)') lglel(qf_e),2,\n     $        qf_i,qf_j,xm2(qf_i,qf_j,1,qf_e),\n     $        ym2(qf_i,qf_j,1,qf_e),0.d0,0.d0,\n     $        pr(qf_i,qf_j,1,qf_e)\n         enddo\n         enddo\n      enddo\n      close(991)\n      close(992)\n      qf_total=iglsum(nelv,1)\n      if (qf_total.ne.6400) call exitt\n      if (nid.eq.0) then\n         open(990,file='QF_COMPLETE',status='new')\n         write(990,*) time,istep,nsteps,np,qf_total\n         close(990)\n      endif\n      return\n      end\n"

D72_MANIFEST_SHA = "a75609f29b6139bbc20c8e0099b60057e09eec6f94794be033cd398a101e3e16"
D72_USR_SHA = "583154e1dbc1d861111688be8e10316ab56b39cb72e371d25e6187f0c5bafbc2"
DEFAULT_N13=Path("NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P")
DEFAULT_CASE=Path("NATIVE_QUADRATURE_8F")

def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

def prepare(src,n13,out):
    src=src.resolve(); n13=n13.resolve(); out=out.resolve()
    if out.exists() or src in out.parents or n13 in out.parents:
        raise ValueError("Use a new sibling directory, not an existing source")
    if sha(n13/"set.usr")!=SHA: raise ValueError("N13 source SHA mismatch")
    mf=src/"GS_INPUT_SHA256.txt"
    if sha(mf)!=D72_MANIFEST_SHA: raise ValueError("D72 manifest differs from archived D72")
    entries=dict((n,d) for d,n in (l.split(maxsplit=1) for l in mf.read_text().splitlines()))
    names=["set.usr","set.par","set.slurm","SIZE","set.re2","set.ma2",
           "audit_snapshot.fld","makenek","README_Q6_Diagnostic.md"]
    names+=sorted(n for n in entries if n.startswith("ACTIVE_CORE_BK/core/"))
    for n in names:
        if sha(src/n)!=entries[n]: raise ValueError("D72 input changed: "+n)
    if sha(src/"set.usr")!=D72_USR_SHA: raise ValueError("D72 source mismatch")
    if sha(n13/"set0.f00004")!=entries["audit_snapshot.fld"]:
        raise ValueError("D72 snapshot is not byte-identical to current N13 final field")
    old=(src/"set.usr").read_text()
    anchor="      subroutine userchk\n"
    if old.count(anchor)!=1: raise ValueError("D72 userchk anchor")
    prefix=old.split(anchor)[0]
    native=(n13/"set.usr").read_text().split("      subroutine es_native_extract",1)[1]
    if ("      subroutine es_native_extract"+native).strip() not in prefix:
        raise ValueError("Native N13 sampler is not identical in the D72 source")
    par=(src/"set.par").read_text()
    if not re.search(r"(?im)^numSteps\s*=\s*0\s*$",par): raise ValueError("not zero-step")
    if not re.search(r"(?im)^startFrom\s*=\s*audit_snapshot\.fld\s*$",par):
        raise ValueError("unexpected startFrom")
    sl=(src/"set.slurm").read_text()
    for x,y in [("GS_QR_READY","QF_READY"),("GS_INPUT_SHA256.txt","QF_INPUT_SHA256.txt"),
                ("GS_COMPLETE","QF_COMPLETE"),
                ("GSQ: stable QR recovery, zero CFD steps","QF: native sampling, zero CFD steps")]:
        if sl.count(x)!=1: raise ValueError("Slurm anchor mismatch: "+x)
        sl=sl.replace(x,y)
    for x in ("#SBATCH --account=ccmt","#SBATCH --qos=ccmt","#SBATCH --ntasks=8",
              "#SBATCH --ntasks-per-node=8"):
        if sl.count(x)!=1: raise ValueError("allocation mismatch: "+x)
    if re.search(r"(?m)^#SBATCH\s+--partition",sl): raise ValueError("unexpected partition")
    # Resolve user INCLUDE dependencies before creating any case directory.
    # D72 carried STAGE12 as an unmanifested helper; preserve exact bytes.
    pending=[prefix+FORTRAN,(src/"SIZE").read_text()]
    seen=set()
    extra={}
    while pending:
        text=pending.pop()
        for inc in re.findall(r"(?im)^\s*include\s*['\"]([^'\"]+)['\"]",text):
            if inc in seen: continue
            seen.add(inc)
            if Path(inc).name != inc:
                raise ValueError("Unsupported include path: "+inc)
            if inc=="SIZE": continue
            core=src/"ACTIVE_CORE_BK/core"/inc
            if core.is_file():
                if "ACTIVE_CORE_BK/core/"+inc not in names:
                    raise ValueError("Core include not in verified manifest: "+inc)
                continue
            candidates=[p for p in (src/inc,n13/inc) if p.is_file()]
            if not candidates:
                raise FileNotFoundError("Missing INCLUDE "+inc+" in D72/N13/core")
            if len(candidates)==2 and sha(candidates[0])!=sha(candidates[1]):
                raise ValueError("Conflicting user INCLUDE: "+inc)
            extra[inc]=candidates[0]
            pending.append(candidates[0].read_text())
    out.mkdir()
    for n in names:
        dst=out/n;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/n,dst)
    for n,p in extra.items():
        shutil.copy2(p,out/n)
        names.append(n)
    (out/"set.usr").write_text(prefix+FORTRAN)
    (out/"set.slurm").write_text(sl)
    x,w=leggauss(48);np.savetxt(out/"qf_gl48.in",np.c_[x,w],fmt="%.17e")
    (out/"QF_READY").write_text("Native read-only diagnostic; no enriched operator\n")
    provenance={"D72_manifest_sha256":D72_MANIFEST_SHA,"N13_source_sha256":SHA,
        "N13_final_field_sha256":entries["audit_snapshot.fld"],"N13_directory":str(n13),
        "source":str(src),"steps":0,"MPI":8,
        "warning":"restart pressure is reconstructed, not guaranteed original native runtime pressure"}
    (out/"qf_provenance.json").write_text(json.dumps(provenance,indent=2))
    names+=["qf_gl48.in","QF_READY","qf_provenance.json"]
    (out/"QF_INPUT_SHA256.txt").write_text("".join(f"{sha(out/n)}  {n}\n" for n in sorted(names)))
    subprocess.run(["bash","-n",str(out/"set.slurm")],check=True)
    print("READY",out)

def read_table(p,n):
    if p.stat().st_size==0:return np.empty((0,n))
    d=np.loadtxt(p,ndmin=2)
    if d.shape[1]!=n or not np.isfinite(d).all(): raise ValueError("bad table "+str(p))
    return d

def lag(nodes,v):
    a=np.asarray(nodes)
    if len(np.unique(a))!=len(a): raise ValueError("repeated native nodes")
    return np.array([np.prod((v-np.delete(a,i))/(a[i]-np.delete(a,i))) for i in range(len(a))])

def load_elements(case):
    meta=np.loadtxt(case/"QF_COMPLETE",ndmin=1)
    if meta.shape!=(5,) or abs(meta[0]-.8)>1e-9 or meta[2]!=0 or meta[3]!=8 or meta[4]!=6400:
        raise ValueError("wrong time, CFD step count, MPI or element count")
    bounds=np.vstack([read_table(case/f"qf_bounds_r{i:05d}.dat",5) for i in range(8)])
    nodes=np.vstack([read_table(case/f"qf_nodes_r{i:05d}.dat",9) for i in range(8)])
    if len(bounds)!=6400 or not np.array_equal(np.sort(bounds[:,0]),np.arange(1,6401)):
        raise ValueError("incomplete or duplicated global elements")
    if not np.all(nodes[:,:4]==np.round(nodes[:,:4])) or not np.isin(nodes[:,1],[1,2]).all():
        raise ValueError("bad native node indices")
    if not np.all(bounds[:,2]>bounds[:,1]) or not np.all(bounds[:,4]>bounds[:,3]):
        raise ValueError("non-positive affine bounds")
    q=A*Q
    x0,x1,y0,y1=bounds[:,1:].T
    rrmin=np.hypot(np.maximum.reduce([x0,-x1,np.zeros_like(x0)]),
                   np.maximum.reduce([y0,-y1,np.zeros_like(y0)]))
    rrmax=np.hypot(np.maximum(abs(x0),abs(x1)),np.maximum(abs(y0),abs(y1)))
    b=bounds[(rrmin<=q+1e-12)&(rrmax>=q-1e-12)]
    if set(nodes[:,0])!=set(b[:,0]): raise ValueError("native dump element coverage mismatch")
    elements={}
    for row in b:
        eid=int(row[0]); el=[]
        for g,n in [(1,7),(2,5)]:
            d=nodes[(nodes[:,0]==eid)&(nodes[:,1]==g)]
            d=d[np.lexsort((d[:,2],d[:,3]))]
            ii,jj=np.meshgrid(np.arange(1,n+1),np.arange(1,n+1))
            if d.shape!=(n*n,9) or not np.array_equal(d[:,2:4],np.c_[ii.ravel(),jj.ravel()]):
                raise ValueError("native node coverage "+str(eid))
            v=d[:,4:].reshape(n,n,5);xx=v[0,:,0];yy=v[:,0,1]
            if max(np.max(abs(v[:,:,0]-xx[None,:])),np.max(abs(v[:,:,1]-yy[:,None])))>1e-10:
                raise ValueError("non-tensor geometry "+str(eid))
            if np.any(np.diff(xx)<=0) or np.any(np.diff(yy)<=0):
                raise ValueError("nonmonotone grid")
            if g==1 and not np.allclose([xx[0],xx[-1],yy[0],yy[-1]],row[1:],rtol=0,atol=1e-10):
                raise ValueError("velocity endpoint/bounds mismatch")
            if min(xx[0]-row[1],row[2]-xx[-1],yy[0]-row[3],row[4]-yy[-1]) < -1e-10:
                raise ValueError("node outside element")
            el.append((xx,yy,v[:,:,2:]))
        elements[eid]=el
    return b,elements,meta.tolist()

def owner(b,x,q):
    z=q*x;r=q*np.sqrt(max(0.,1-x*x))
    k=b[(z>b[:,1]+1e-13)&(z<b[:,2]-1e-13)&(r>b[:,3]+1e-13)&(r<b[:,4]-1e-13)]
    if len(k)!=1: raise ValueError(f"point on interface or ambiguous owner: mu={x}, owners={k[:,0]}")
    return int(k[0,0])

def sample(b,el,x,q):
    f=[];ids=[]
    for mu in x:
        eid=owner(b,mu,q);ids.append(eid)
        z=q*mu;r=q*np.sqrt(1-mu*mu)
        v=[]
        for j,(xx,yy,data) in enumerate(el[eid]):
            val=np.einsum("i,j,jik->k",lag(xx,z),lag(yy,r),data)
            v.extend(val[:2] if j==0 else val[2:])
        f.append(v)
    return np.asarray(f),ids

def split_intervals(b,q):
    cuts=[-1.,1.]
    for row in b:
        for z in row[1:3]:
            if abs(z)<q:
                r=np.sqrt(q*q-z*z)
                if row[3]-1e-12<=r<=row[4]+1e-12: cuts.append(z/q)
        for r in row[3:5]:
            if 0<r<q:
                for z in (-np.sqrt(q*q-r*r),np.sqrt(q*q-r*r)):
                    if row[1]-1e-12<=z<=row[2]+1e-12:cuts.append(z/q)
    cuts=sorted(cuts);unique=[cuts[0]]
    for v in cuts[1:]:
        if v-unique[-1]>1e-11:unique.append(v)
    unique[-1]=1.
    seg=[]
    for l,r in zip(unique[:-1],unique[1:]):
        eid=owner(b,(l+r)/2,q)
        if seg and seg[-1][2]==eid: seg[-1]=(seg[-1][0],r,eid)
        else:seg.append((l,r,eid))
    return seg

def rule(n,segments=None):
    x,w=leggauss(n)
    if segments is None:return x,w
    return (np.concatenate([(r+l)/2+(r-l)/2*x for l,r,_ in segments]),
            np.concatenate([(r-l)/2*w for l,r,_ in segments]))

def coeff(x,w,f):
    return np.array([np.linalg.solve(mat(n,Q)[:2],moments(x,w,*f.T,n)[:2]) for n in range(1,4)])

def wall(c):
    x,w=leggauss(128);st=np.sqrt(1-x*x);area=2*np.pi*A*A*w
    p=field(x,c,1.)[:,2];p-=np.average(p,weights=w)
    dh=5e-5
    v=sum(k*field(x,c,1+i*dh)[:,:2] for i,k in enumerate([-25,48,-36,16,-3]))/(12*dh*A)
    tau=MU*(-st*v[:,0]+x*v[:,1]);normal=2*MU*(x*v[:,0]+st*v[:,1])
    den=.5*np.pi*A*A
    cp=float(np.dot(area,-p*x)/den);cv=float(np.dot(area,normal*x-tau*st)/den)
    return p,tau,{"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}

def rel(a,b):
    return float(np.linalg.norm(a-b)/max(np.linalg.norm(b),1e-30))

def analyze(case,n13):
    if (case/"qf_audit.json").exists():raise FileExistsError("qf_audit.json already exists")
    if sha(n13/"set.usr")!=SHA:raise ValueError("N13 source mismatch")
    b,el,meta=load_elements(case)
    seg=split_intervals(b,A*Q)
    records={};fields={};cs={}
    for label,n,split in [("Q48",48,False),("Q96",96,False),("Q192",192,False),
                          ("QE8",8,True),("QE16",16,True),("QE32",32,True),("QE64",64,True)]:
        x,w=rule(n,seg if split else None)
        if abs(sum(w)-2)>1e-12:raise ValueError("quadrature weight sum")
        f,ids=sample(b,el,x,A*Q)
        c=coeff(x,w,f);cs[label]=c;fields[label]=wall(c)
        records[label]={"points":len(x),"coefficients":c.tolist(),"force":fields[label][2],
           "matching":metrics(x,w,f,field(x,c,Q)),
           "radial_moment_residuals":[float((mat(j,Q)@c[j-1])[2]-moments(x,w,*f.T,j)[2]) for j in (1,2,3)]}
        if label=="Q48": f48=f;x48=x;w48=w
        if split and ids!=[e for _,_,e in seg for _ in range(n)]:
            raise ValueError("split quadrature owner mismatch")
    direct=read_table(case/"qf_direct48.dat",5)
    if direct.shape!=(48,5) or not np.allclose(direct[:,:2],np.c_[x48,w48],rtol=0,atol=1e-13):
        raise ValueError("direct Q48 nodes mismatch")
    same_state=metrics(x48,w48,f48,direct[:,2:])
    direct_abs=float(np.max(abs(f48-direct[:,2:])))
    orig=read_table(n13/"ne_samples.dat",11)
    orig=orig[orig[:,0]==40000];orig=orig[orig[:,1].argsort()]
    if orig.shape!=(48,11) or not np.array_equal(orig[:,1],np.arange(1,49)) or not np.allclose(orig[:,3:5],np.c_[x48,w48],rtol=0,atol=1e-12) or max(abs(orig[:,2]-.8))>1e-10:
        raise ValueError("original runtime GL48 block mismatch")
    orig_c=coeff(x48,w48,orig[:,8:11])
    bridge=metrics(x48,w48,f48,orig[:,8:11])
    original_agrees=max(bridge.values())<=1e-7 and rel(cs["Q48"],orig_c)<=1e-6
    _,w=leggauss(128);rp,rt,rf=fields["QE64"]
    for label,rec in records.items():
        p,t,f=fields[label]
        rec["relative_vs_QE64"]={"coeff":rel(cs[label],cs["QE64"]),
          "wall_pressure":rms(w,p-rp)/max(rms(w,rp),1e-30),
          "wall_shear":rms(w,t-rt)/max(rms(w,rt),1e-30),
          "Cd_pressure":abs(f["Cd_pressure"]-rf["Cd_pressure"])/max(abs(rf["Cd_pressure"]),1e-30),
          "Cd_viscous":abs(f["Cd_viscous"]-rf["Cd_viscous"])/max(abs(rf["Cd_viscous"]),1e-30)}
        rec["quadrature_goal_met"]=all(v<=(1e-4 if k=="coeff" else 1e-3) for k,v in rec["relative_vs_QE64"].items())
    independent_ok=direct_abs<=1e-9
    converged=records["QE32"]["quadrature_goal_met"]
    report={"scope":"quadrature convergence on the reconstructed native restart, no CFD or feedback",
      "metadata":meta,"q_over_a":Q,"HN":3,"intersecting_elements":sorted(el),
      "segments":[list(x) for x in seg],"direct_Q48_python_vs_Fortran":same_state,
      "direct_Q48_max_abs":direct_abs,"same_state_interpolation_pass":independent_ok,
      "original_runtime_vs_restart_Q48":bridge,"original_runtime_Q48_coeff":orig_c.tolist(),
      "original_runtime_Q48_coeff_relative":rel(cs["Q48"],orig_c),
      "original_runtime_control_agrees":bool(original_agrees),"QE32_vs_QE64_converged":bool(converged),
      "can_attribute_to_original_runtime":False,
      "note":"Agreement at Q48 is necessary but not sufficient to establish identity of all original native DOFs. Exact native runtime export is needed if the bridge fails.",
      "results":records,"ready_for_production":False}
    (case/"qf_audit.json").write_text(json.dumps(report,indent=2,allow_nan=False))
    with (case/"qf_summary.csv").open("w",newline="") as fp:
        wr=csv.writer(fp);keys=list(records["Q48"]["relative_vs_QE64"])
        wr.writerow(["rule","points","Cd","Cd_pressure","Cd_viscous",*["rel_"+k for k in keys],"quadrature_goal_met"])
        for name,r in records.items():
            f=r["force"];wr.writerow([name,r["points"],f["Cd"],f["Cd_pressure"],f["Cd_viscous"],*[r["relative_vs_QE64"][k] for k in keys],r["quadrature_goal_met"]])
    print("Same-state interpolation:",independent_ok,"original runtime bridge:",original_agrees,"QE convergence:",converged)
    return 0 if independent_ok and converged and original_agrees else 2

def test():
    # Discontinuous piecewise pressure on two rectangles; exact integral
    # over mu in [-1,1] = 3.5. Split rule must resolve the interface.
    q=A*Q; b=np.array([[1,-q*1.1,q*.25,0,q*1.1],[2,q*.25,q*1.1,0,q*1.1]])
    el={}
    for e,l,r,c,d in b:
        rows=[]
        for n in (7,5):
            xx=np.linspace(l,r,n);yy=np.linspace(c,d,n)
            z,y=np.meshgrid(xx,yy);vals=np.stack([2*z,3*y,np.full_like(z,1 if e==1 else 3)],axis=-1)
            rows.append((xx,yy,vals))
        el[int(e)]=rows
    seg=split_intervals(b,q)
    x,w=rule(8,seg);f,ids=sample(b,el,x,q)
    exact=1*1.25+3*.75
    err=abs(np.dot(w,f[:,2])-exact)
    vel=max(np.max(abs(f[:,0]-2*q*x)),np.max(abs(f[:,1]-3*q*np.sqrt(1-x*x))))
    assert len(seg)==2 and err<1e-12 and vel<1e-12
    return {"split_integral_error":float(err),"tensor_interpolation_error":float(vel),
            "segments":seg,"lamb_selftest":selftest()}

def main():
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["prepare","analyze","selftest"])
    p.add_argument("--source",type=Path,default=Path("ENRICHED_PRESSURE_QR_D72"))
    p.add_argument("--n13",type=Path,default=DEFAULT_N13)
    p.add_argument("--out",type=Path,default=DEFAULT_CASE)
    a=p.parse_args()
    if a.action=="prepare":prepare(a.source,a.n13,a.out)
    elif a.action=="analyze":return analyze(a.out,a.n13)
    else: print(json.dumps(test(),indent=2))
    return 0

if __name__=="__main__":raise SystemExit(main())
