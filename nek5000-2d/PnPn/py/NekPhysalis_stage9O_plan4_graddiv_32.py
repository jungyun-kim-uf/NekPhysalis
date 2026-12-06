#!/usr/bin/env python3
"""Stage9O: experimental PLAN4 pressure RHS grad-div consistency test, two 32-rank full runs from immutable 9N HARMONIC."""
import argparse, hashlib, json, os, re, shutil, tarfile
from pathlib import Path

BASE_MANIFEST="d07ae2f6162251f737f374d4427e3d14495e1aa8b2f1091192ccf0ba5f7fb512"
CASES={"P8_PNPN_FREE":0,"P8_PNPN_PIN":1,"P8_PNPN_PIN_CORE":2}
def require(ok,msg):
    if not ok: raise RuntimeError(msg)
def sha(p): return hashlib.sha256(p.read_bytes()).hexdigest()
def dump(p,v): p.write_text(json.dumps(v,indent=2,allow_nan=False)+"\n")
def readmanifest(p):
    rows=[]
    for line in p.read_text().splitlines():
        h,s=line.split("  ",1)
        q=Path(s)
        require(not q.is_absolute() and ".." not in q.parts,"unsafe path "+s)
        rows.append((h,s))
    require(len({s for h,s in rows})==len(rows),"duplicate input")
    return rows
def verify(d):
    rows=readmanifest(d/"QH_INPUT_SHA256.txt")
    for h,s in rows:
        require((d/s).is_file() and sha(d/s)==h,"input hash mismatch: "+str(d/s))
    return rows
def once(s,a,b):
    require(s.count(a)==1,"expected one match: "+a[:100])
    return s.replace(a,b,1)
def patchfile(p,a,b):
    p.write_text(once(p.read_text(),a,b))

BASE9N="b29f3a0704f5477b8c2cf110fa34780b06fb4faf9dc7b95b3acccb2b022baccf"
CASES={"P8_HARMONIC_GD_LOCAL":2,"P8_HARMONIC_GD_ASSEMBLED":2}
F90="\nc-----------------------------------------------------------------------\n      subroutine so_prepare_graddiv(so_u,so_v)\nc     Explicit extrapolated velocity, same state as PLAN4 curl-curl.\nc     No change to velocity, QTL, masks, or coefficient extraction.\n      include 'SIZE'\n      include 'TOTAL'\n      integer so_cap\n      parameter(so_cap=lx1*ly1*lz1*lelv)\n      real so_d(so_cap),so_r(so_cap),so_gz(so_cap),so_gr(so_cap)\n      real so_u(so_cap),so_v(so_cap)\n      common /so_grad_work/ so_d,so_r,so_gz,so_gr\n      integer so_n,so_e,so_i,so_j,so_k,so_h\n      real so_rad,so_qmax\n      so_n=lx1*ly1*lz1*nelv\n      if (.not.ifaxis.or..not.ifsplit.or.ifstrs.or.if3d\n     $    .or.lx1.ne.lx2.or.ly1.ne.ly2) call exitt\n      so_qmax=glamax(qtl,so_n)\n      if (so_qmax.gt.1.d-12) then\n         if (nid.eq.0) write(6,*) 'SO FATAL nonzero QTL',so_qmax\n         call exitt\n      endif\n      call dudxyz(so_d,so_u,rxm1,sxm1,txm1,jacm1,1,1)\n      call dudxyz(so_r,so_v,rym1,sym1,tym1,jacm1,1,2)\n      call add2(so_d,so_r,so_n)\n      so_h=0\n      do so_e=1,nelv\n      do so_k=1,lz1\n      do so_j=1,ly1\n      do so_i=1,lx1\n         so_h=so_h+1\n         so_rad=ym1(so_i,so_j,so_k,so_e)\n         if (abs(so_rad).lt.1.d-14) then\n            so_d(so_h)=so_d(so_h)+so_r(so_h)\n         else\n            so_d(so_h)=so_d(so_h)\n     $        +so_v(so_h)/so_rad\n         endif\n      enddo\n      enddo\n      enddo\n      enddo\nc     Optional mass-weighted assembly of scalar divergence before\nc     differentiation; local mode retains each element's derivatives.\n__ASSEMBLE__\n      call dudxyz(so_gz,so_d,rxm1,sxm1,txm1,jacm1,1,1)\n      call dudxyz(so_gr,so_d,rym1,sym1,tym1,jacm1,1,2)\n      call col2(so_gz,bm1,so_n)\n      call col2(so_gr,bm1,so_n)\n      call col2(so_gr,omask,so_n)\n      return\n      end\nc-----------------------------------------------------------------------\n      subroutine so_apply_graddiv(cz,cr)\n      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite\n      include 'SIZE'\n      include 'TOTAL'\n      integer so_cap\n      parameter(so_cap=lx1*ly1*lz1*lelv)\n      real so_d(so_cap),so_r(so_cap),so_gz(so_cap),so_gr(so_cap)\n      common /so_grad_work/ so_d,so_r,so_gz,so_gr\n      real cz(so_cap),cr(so_cap),so_dn,so_cn,so_gn\n      integer so_n,so_h,so_fu\n      so_n=lx1*ly1*lz1*nelv\nc     Both vectors are local mass-weighted accelerations before\nc     viscosity/density scaling in crespsp.\n      if (istep.le.10.or.mod(istep,100).eq.0) then\n         so_dn=0.0\n         so_cn=0.0\n         so_gn=0.0\n         do so_h=1,so_n\n            so_dn=so_dn+so_d(so_h)**2\n            so_cn=so_cn+cz(so_h)**2+cr(so_h)**2\n            so_gn=so_gn+so_gz(so_h)**2+so_gr(so_h)**2\n         enddo\n         so_dn=sqrt(glsum(so_dn,1))\n         so_cn=sqrt(glsum(so_cn,1))\n         so_gn=sqrt(glsum(so_gn,1))\n         if (.not.ieee_is_finite(so_dn).or.\n     $       .not.ieee_is_finite(so_cn).or.\n     $       .not.ieee_is_finite(so_gn)) call exitt\n         if (nid.eq.0) then\n            open(newunit=so_fu,file='sm_graddiv_history.dat',\n     $           status='unknown',position='append')\n            write(so_fu,'(I10,1p4e24.15)') istep,time,\n     $             so_dn,so_cn,so_gn\n            close(so_fu)\n         endif\n      endif\nc     wa stores positive curl-curl. Subtract grad(div u) here.\nc     Existing bfx/vtrans - wa then yields +nu*Laplacian(u).\n      call sub2(cz,so_gz,so_n)\n      call sub2(cr,so_gr,so_n)\n      return\n      end\n"
def patch_plan(plan,name):
    start=plan.index("      subroutine crespsp (respr)")
    end=plan.index("      subroutine cresvsp (",start)
    sub=plan[start:end]
    sub=once(sub,"c     -mu*curl(curl(v))",
             "      call so_prepare_graddiv(vx_e,vy_e)\n\n"
             "c     -mu*curl(curl(v))")
    sub=once(sub,"      call opcolv   (wa1,wa2,wa3,bm1)",
             "      call opcolv   (wa1,wa2,wa3,bm1)\n"
             "      call so_apply_graddiv(wa1,wa2)")
    ext=F90.replace("__ASSEMBLE__",(
       "      call col2(so_d,bm1,so_n)\n"
       "      call dssum(so_d,lx1,ly1,lz1)\n"
       "      call col2(so_d,binvm1,so_n)"
       if name.endswith("ASSEMBLED") else "c     No scalar assembly in local variant."))
    for line in ext.splitlines():
        if line and line[0].lower() not in ("c","*","!"):
            require(len(line)<=72,"fixed form line too long: "+line)
    return plan[:start]+sub+plan[end:],ext

def prepare(args):
    import subprocess
    src=args.previous/"P8_CORE_HARMONIC"
    require(sha(src/"QH_INPUT_SHA256.txt")==BASE9N,"not exact 9N32 HARMONIC manifest")
    require((src/"QH_COMPLETE").read_text().strip()=="40000 32","9N incomplete")
    rows=verify(src)
    require(len(rows)==165,"unexpected input count")
    require(not args.out.exists(),"out exists; never overwrite")
    for h,s in readmanifest(args.previous/"SM_REFERENCE_SHA256.txt"):
        require(sha(args.previous/s)==h,"reference hash mismatch")
    args.out.mkdir(parents=True)
    configs={}
    for name in CASES:
        d=args.out/name; d.mkdir()
        for h,s in rows:
            dst=d/s; dst.parent.mkdir(parents=True,exist_ok=True)
            shutil.copy2(src/s,dst)
        core=d/"ACTIVE_CORE_BK/core/plan4.f"
        plan,ext=patch_plan(core.read_text(),name)
        core.write_text(plan)
        usr=d/"set.usr"
        usr.write_text(usr.read_text()+"\n"+ext)
        require(r"\n" not in ext,"literal newline in new Fortran")
        sl=(d/"set.slurm").read_text()
        sl=once(sl,"#SBATCH --job-name=SN9N32_HARMONIC",
                "#SBATCH --job-name=SN9O_"+name.split("_")[-1])
        sl=once(sl,'echo "SN9N P8_CORE_HARMONIC cold-start, ranks=32"',
                'echo "SN9O '+name+' cold-start, ranks=32"')
        sl=once(sl,'test -s sm_core_history.dat || fail "missing core check"',
                'test -s sm_core_history.dat || fail "missing core check"\n'
                'test -s sm_graddiv_history.dat || fail "missing graddiv check"')
        (d/"set.slurm").write_text(sl)
        subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
        cfg=json.loads((d/"sf_config.json").read_text())
        cfg.update(source_case="9N32 P8_CORE_HARMONIC",
                   stage9o_variant=name, status="experimental_unvalidated_MPI",
                   pressure_rhs="curl-curl minus grad-div, explicit extrapolated velocity",
                   divergence_assembly=name.endswith("ASSEMBLED"))
        dump(d/"sf_config.json",cfg)
        (d/"QH_READY").write_text("Stage9O pressure RHS consistency test; no trace projector\n")
        (d/"QH_INPUT_SHA256.txt").write_text("".join(sha(d/s)+"  "+s+"\n" for h,s in rows))
        configs[name]=cfg
    dump(args.out/"QH_PAIR.json",configs)
    for h,s in readmanifest(args.previous/"SM_REFERENCE_SHA256.txt"):
        shutil.copy2(args.previous/s,args.out/s)
    shutil.copy2(args.previous/"SM_REFERENCE_SHA256.txt",args.out/"SM_REFERENCE_SHA256.txt")
    native_reference(args.previous,args.out)
    (args.out/"QH_PAIR_READY").write_text(sha(args.out/"QH_PAIR.json")+"\n")
    check(args.out)

def check(root):
    require(sha(root/"QH_PAIR.json")== (root/"QH_PAIR_READY").read_text().strip(),"pair checksum")
    for h,s in readmanifest(root/"SM_REFERENCE_SHA256.txt"):
        require(sha(root/s)==h,"reference sample checksum")
    for h,s in readmanifest(root/"SM_NATIVE_REFERENCE_SHA256.txt"):
        require(sha(root/s)==h,"native reference hash mismatch")
    configs=json.loads((root/"QH_PAIR.json").read_text())
    require(set(configs)==set(CASES),"wrong cases")
    for name in CASES:
        verify(root/name)
        require(configs[name]["ranks"]==32,"not a 32-rank case")
        print(name,"CHECKSUM PASS")
    return configs
A=0.005
NU=1e-4
def lamb(z,r,c,pressure=False):
    """Direct translation of verified s35ad_axisym8_vel/press.
       z,r dimensionless by a. Never evaluate singular solution at center."""
    import numpy as np
    from numpy.polynomial.legendre import Legendre
    z,r=np.broadcast_arrays(np.asarray(z,float),np.asarray(r,float))
    s=np.hypot(z,r)
    require(np.all(s>1e-12),"singular Lamb evaluation")
    mu=z/s; st=r/s
    ur=np.zeros_like(s); ut=ur.copy(); pr=ur.copy()
    for n,(P,F) in enumerate(np.asarray(c).reshape(3,2),1):
        L=Legendre.basis(n)
        norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(mu); dY=-norm*st*L.deriv()(mu)
        a1=n*(n+3)/(2*(2*n+3))*s**(n+1)
        a2=.25*n*(n-2)*s**(-n)
        a3=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
        b1=n*(n+1)*s**(n-1)
        b2=.5*n*(n-2)*(2*n+1)*s**(-n)
        b3=-.5*n*n*(2*n-1)*s**(-n-2)
        ar=a1/(n+3)-a3/n-.25*n*s**(-n)
        br=b1/(n+1)-b3/n-.5*n*(2*n+1)*s**(-n)
        at=(a1+a2+a3)/(n*(n+1))
        bt=(b1+b2+b3)/(n*(n+1))
        ur+=NU/A*(ar*P+br*F)*Y
        ut+=NU/A*(at*P+bt*F)*dY
        pr+=NU**2/A**2*((s**n-.5*n*(2*n-1)/(n+1)*s**(-n-1))*P
                    -n*(2*n-1)*(2*n+1)/(n+1)*s**(-n-1)*F)*Y
    out=np.stack((ur*mu-ut*st,ur*st+ut*mu),axis=-1)
    return np.concatenate((out,pr[...,None]),axis=-1) if pressure else out

def drag(c):
    import numpy as np
    from numpy.polynomial.legendre import leggauss
    q,w=leggauss(128); r=np.sqrt(1-q*q)
    p=lamb(q,r,c,True)[:,2]
    p-=np.average(p,weights=w)
    h=5e-5
    grad=sum(k*lamb(q*(1+i*h),r*(1+i*h),c)
        for i,k in enumerate([-25,48,-36,16,-3]))/(12*h*A)
    tau=NU*(-r*grad[:,0]+q*grad[:,1])
    normal=2*NU*(q*grad[:,0]+r*grad[:,1])
    cp=float(4*np.dot(w,-p*q)); cv=float(4*np.dot(w,normal*q-tau*r))
    return {"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}



BASE_BINARY_SHA={20000: '85391836c37e4c3f2aac4e9f5eb0df46b02fba827a3be8214bd97275192f3b3e', 40000: '42e46f127150f658befc84a356ba3dbe6f12c3f629d2902780b90184738d27cb'}
def field_read(path):
    """Strict single-file FP64 XUP P8/P8 reader for this fixed affine mesh."""
    import numpy as np
    import struct
    b=path.read_bytes()
    h=b[:132].decode("ascii").split()
    require(h[:7]==["#std","8","9","9","1","6400","6400"],
            "unsupported checkpoint header: "+str(path))
    require(h[9:12]==["0","1","XUP"],"expected one XUP file")
    step=int(h[8]); tm=float(h[7])
    require(abs(tm-step*2.e-5)<1.e-9,"checkpoint time")
    require(len(b)==136+6400*4+6400*81*5*8,"checkpoint byte count")
    ends=[e for e in ("<",">") if abs(struct.unpack(e+"f",b[132:136])[0]-6.54321)<1.e-4]
    require(len(ends)==1,"checkpoint endian marker")
    e=ends[0]
    ids=np.frombuffer(b,dtype=e+"i4",count=6400,offset=136)
    require(np.array_equal(np.sort(ids),np.arange(1,6401)),"element IDs")
    a=np.frombuffer(b,dtype=e+"f8",offset=136+6400*4)
    X=a[:6400*162].reshape(6400,2,9,9).transpose(0,1,3,2)
    V=a[6400*162:6400*324].reshape(6400,2,9,9).transpose(0,1,3,2)
    P=a[6400*324:].reshape(6400,9,9).transpose(0,2,1)
    require(np.isfinite(a).all(),"nonfinite checkpoint")
    return step,tm,ids,X,V,P

def field_sample(path,grid,wall=False):
    import numpy as np
    from scipy.special import roots_jacobi
    from scipy.interpolate import BarycentricInterpolator
    from scipy.spatial import cKDTree
    from numpy.polynomial.legendre import leggauss
    step,tm,ids,X,V,P=field_read(path)
    x=np.r_[-1.,roots_jacobi(7,1,1)[0],1.]
    centers=X[:,:,4,4]
    require(np.max(abs(X[:,0]-centers[:,0,None,None]-A/2*x[None,:,None]))<1.e-10
        and np.max(abs(X[:,1]-centers[:,1,None,None]-A/2*x[None,None,:]))<1.e-10,
        "not the verified uniform affine GLL output mesh")
    xyz=A*grid[:,1:3]
    require(np.all(xyz[:,1]>0),"off-axis exterior quadrature only")
    _,idx=cKDTree(centers).query(xyz)
    q=2*(xyz-centers[idx])/A
    require(np.max(abs(q))<1.0+1.e-9,"sample outside chosen element")
    B=BarycentricInterpolator(x,np.eye(9),axis=0)
    wz,wr=B(q[:,0]),B(q[:,1])
    dz,dr=2/A*B.derivative(q[:,0]),2/A*B.derivative(q[:,1])
    vv=V[idx]
    val=np.einsum("qi,qj,qcij->qc",wz,wr,vv)
    v_z=np.einsum("qi,qj,qcij->qc",dz,wr,vv)
    v_r=np.einsum("qi,qj,qcij->qc",wz,dr,vv)
    div=v_z[:,0]+v_r[:,1]+val[:,1]/xyz[:,1]
    pp=np.einsum("qi,qj,qij->q",wz,wr,P[idx])
    data=np.c_[grid,val,pp,div]
    result={}
    if wall:
        t,w=leggauss(512); mu=np.r_[(t-1)/2,(t+1)/2]; w=np.tile(w/4,2)
        st=np.sqrt(1-mu*mu)
        vv=[]; dd=[]; pwall=[]; tt=[]; nn=[]
        for side,e,m,r in [(-1,72,mu[:512],st[:512]),(1,73,mu[512:],st[512:])]:
            k=int(np.flatnonzero(ids==e)[0])
            require(abs(centers[k,0]-side*A/2)<1.e-12
                and abs(centers[k,1]-A/2)<1.e-12,"wrong cut element")
            bz=BarycentricInterpolator((x+side)/2,np.eye(9),axis=0)
            br=BarycentricInterpolator((x+1)/2,np.eye(9),axis=0)
            v=np.einsum("qi,qj,cij->qc",bz(m),br(r),V[k])
            zz=np.einsum("qi,qj,cij->qc",bz.derivative(m),br(r),V[k])/A
            rr=np.einsum("qi,qj,cij->qc",bz(m),br.derivative(r),V[k])/A
            vv.append(np.c_[v[:,0]*m+v[:,1]*r,-v[:,0]*r+v[:,1]*m])
            dd.append(zz[:,0]+rr[:,1]+v[:,1]/(A*r))
            pwall.append(np.einsum("qi,qj,ij->q",bz(m),br(r),P[k]))
            szz=2*NU*zz[:,0]; srr=2*NU*rr[:,1]
            szr=NU*(rr[:,0]+zz[:,1])
            tt.append(-r*(szz*m+szr*r)+m*(szr*m+srr*r))
            nn.append(m*(szz*m+szr*r)+r*(szr*m+srr*r))
        vv=np.vstack(vv); dd=np.concatenate(dd); pwall=np.concatenate(pwall)
        tt=np.concatenate(tt); nn=np.concatenate(nn)
        cp=float(8*w@(-(pwall-w@pwall)*mu))
        cv=float(8*w@(nn*mu-tt*st))
        result=dict(Un_rms=float(np.sqrt(w@vv[:,0]**2)),
                    Ut_rms=float(np.sqrt(w@vv[:,1]**2)),
                    div_rms=float(np.sqrt(w@dd**2)),
                    shear_rms=float(np.sqrt(w@tt**2)),
                    Cd_pressure=cp,Cd_viscous=cv,Cd=cp+cv)
        # wall arrays only for independent analytical comparison below
        result["_wall_arrays"]=(mu,w,pwall,tt)
    return step,data,result

def native_reference(previous,out):
    import numpy as np
    grid=np.loadtxt(previous/"sm_reference_t040000.dat",ndmin=2)[:,[0,3,4]]
    require(grid.shape==(4634,3) and np.all(np.hypot(grid[:,1],grid[:,2])>=1.3),
            "legacy grid geometry")
    lines=[]
    for step,h in BASE_BINARY_SHA.items():
        path=previous/"P8_CORE_HARMONIC"/f"set0.f{step//10000:05d}"
        require(sha(path)==h,"9N32 binary changed: "+str(path))
        k,data,_=field_sample(path,grid)
        require(k==step,"9N32 reference step")
        f=out/f"sm_native_9N_t{step:06d}.dat"
        np.savetxt(f,data,fmt="%.17e",header="gid z/a r/a uz ur p div")
        lines.append(sha(f)+"  "+f.name+"\n")
    (out/"SM_NATIVE_REFERENCE_SHA256.txt").write_text("".join(lines))

def native_audit(d,root,complete):
    import numpy as np
    ref=np.loadtxt(root/"sm_native_9N_t040000.dat",ndmin=2)
    grid=ref[:,:3]; w=grid[:,2]
    result={}; vel={}
    coeff=np.loadtxt(d/"ne_coeff_history.dat",ndmin=2)
    for f in sorted(d.glob("set0.f*")):
        if not f.name[6:].isdigit(): continue
        k,data,wall=field_sample(f,grid,wall=True)
        require(k not in vel,"duplicate native step")
        vel[k]=data[:,3:5]
        mu,ww,p,tau=wall.pop("_wall_arrays")
        c=coeff[coeff[:,0]==k]
        if c.shape==(3,8):
            cv=c[:,6:8]; r=np.sqrt(1-mu*mu)
            pL=lamb(mu,r,cv,True)[:,2]
            dp=p-pL; dp-=ww@dp
            h=1.e-4
            grad=sum(a*lamb(mu*(1+i*h),r*(1+i*h),cv)
                     for i,a in enumerate([-25,48,-36,16,-3]))/(12*h*A)
            tauL=NU*(-r*grad[:,0]+mu*grad[:,1])
            wall["pressure_mismatch_rms"]=float(np.sqrt(ww@(dp**2)))
            wall["shear_mismatch_rms"]=float(np.sqrt(ww@((tau-tauL)**2)))
        row={"wall":wall,"exterior_div_rms":float(np.sqrt(w@(data[:,6]**2)/w.sum()))}
        refpath=root/f"sm_native_9N_t{k:06d}.dat"
        if refpath.exists():
            b=np.loadtxt(refpath,ndmin=2)
            require(np.array_equal(b[:,:3],grid),"native reference grid")
            du=data[:,3:5]-b[:,3:5]
            row["vector_rms_vs_9N_native"]=float(np.sqrt(np.sum(w[:,None]*du**2)/w.sum()))
            row["reference_div_rms"]=float(np.sqrt(w@(b[:,6]**2)/w.sum()))
        files=sorted(d.glob(f"stage37_samples_r*_t{k:06d}.dat"))
        if files:
            a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>200])
            a=a[a[:,0].argsort()]
            require(np.max(abs(a[:,[0,3,4]]-grid))<1.e-10,"legacy coordinate grid")
            du=data[:,3:5]-a[:,5:7]
            row["legacy_vs_native_vector_rms"]=float(np.sqrt(np.sum(w[:,None]*du**2)/w.sum()))
            row["legacy_vs_native_max"]=float(np.max(abs(du)))
        result[str(k)]=row
        np.savetxt(d/f"sm_native_binary_t{k:06d}.dat",data,fmt="%.17e",
                   header="gid z/a r/a uz ur p div")
    if complete:
        require(set(vel)=={10000,20000,30000,40000},"binary milestone coverage")
    if 30000 in vel and 40000 in vel:
        result["tail_relative_velocity"]=float(np.sqrt(
            np.sum(w[:,None]*(vel[40000]-vel[30000])**2)/np.sum(w[:,None]*vel[40000]**2)))
    return result


def project_lamb(q,w,z,r,p):
    import numpy as np
    from numpy.polynomial.legendre import Legendre
    ut=-z*np.sqrt(np.maximum(0,1-q*q))+r*q
    p=p-np.average(p,weights=w)
    cc=[]; R=1.14; ia=1/R
    for n in (1,2,3):
        L=Legendre.basis(n); norm=np.sqrt((2*n+1)/(4*np.pi))
        Y=norm*L(q); dY=-norm*np.sqrt(np.maximum(0,1-q*q))*L.deriv()(q)
        ap=(1-.5*n*(2*n-1)/(n+1)*ia**(2*n+1))*R**n
        bp=-n*(2*n-1)*(2*n+1)/(n+1)*ia**(n+1)
        au=.25*n*(2*(n+3)/(2*n+3)+(n-2-n*(2*n+1)/(2*n+3)*ia*ia)*ia**(2*n+1))*R**(n+1)
        bu=n*(n+1+.5*((n-2)*(2*n+1)*R*R-n*(2*n-1))*ia**(2*n+1))*R**(n-1)
        cc.extend(np.linalg.solve([[ap,bp],[au,bu]],2*np.pi*np.array(
            [A*A/NU**2*np.dot(w*Y,p),A/NU*np.dot(w*dY,ut)])))
    return np.asarray(cc)

def coupling_audit(d):
    import numpy as np
    hist=np.loadtxt(d/"ne_coeff_history.dat",ndmin=2)
    require(hist.shape==(120003,8) and np.isfinite(hist).all(),"coeff history")
    require(np.array_equal(hist[:,0],np.repeat(np.arange(40001),3))
       and np.array_equal(hist[:,1],np.tile([1,2,3],40001)),"coeff coverage")
    require(np.max(abs(hist[:,3]-.01))<1.e-13,"coeff beta")
    raw=hist[:,4:6].reshape(-1,6); com=hist[:,6:8].reshape(-1,6)
    prev=np.vstack([np.zeros((1,6)),com[:-1]])
    rec=float(np.max(np.linalg.norm(com-.99*prev-.01*raw,axis=1)/np.maximum(1,np.linalg.norm(com,axis=1))))
    b=np.loadtxt(d/"ne_samples_qe16.dat",ndmin=2)
    require(b.shape==(411*96,11) and np.isfinite(b).all(),"extraction history")
    steps=sorted(set(range(11))|set(range(100,40001,100)))
    worst=0.
    for k,bb in zip(steps,b.reshape(-1,96,11)):
        bb=bb[bb[:,1].argsort()]
        require(np.all(bb[:,0]==k) and np.array_equal(bb[:,1],np.arange(1,97)),"extraction step")
        c=project_lamb(*bb[:,[3,4,8,9,10]].T)
        worst=max(worst,float(np.linalg.norm(c-raw[k])/max(1,np.linalg.norm(raw[k]))))
    require(rec<1.e-10 and worst<1.e-10,"coefficient replay")
    qq={}
    for n in (8,16,32,64):
        b=np.loadtxt(d/f"sp_quad_QE{n}_t040000.dat",ndmin=2)
        require(b.shape==(6*n,7) and np.isfinite(b).all(),"quadrature sample")
        qq[n]=project_lamb(*b[:,2:7].T)
    log=(d/"qh_runtime.log").read_text(errors="replace")
    m=re.findall(r"^\s*(\d+)\s+PRES gmres\s+(\d+)",log,re.M)
    require(len(m)==40000 and np.array_equal(np.asarray(m,int)[:,0],np.arange(1,40001)),"GMRES step coverage")
    it=np.asarray(m,int)[:,1]
    stats={"coefficient_recurrence_rel":rec,"extraction_checkpoints":len(steps),
           "extraction_replay_rel":worst,
           "QE_relative_to_64":{str(n):float(np.linalg.norm(c-qq[64])/max(1,np.linalg.norm(qq[64]))) for n,c in qq.items()},
           "GMRES_median_p95_max":np.percentile(it,[50,95,100]).tolist()}
    for name,ncol in [("sm_pressure_history.dat",7),("sm_pressure_cage_history.dat",7),
                      ("sm_velocity_history.dat",3),("sm_core_history.dat",5)]:
        b=np.loadtxt(d/name,ndmin=2)
        require(b.shape==(40000,ncol) and np.isfinite(b).all()
            and np.array_equal(b[:,0],np.arange(1,40001)),name+" coverage")
    b=np.loadtxt(d/"sm_pressure_history.dat",ndmin=2)
    require(np.all(b[:,3]<=b[:,6]) and np.max(b[:,5])<=1.e-9,"true pressure residual")
    return stats

def analyze(root):
    import numpy as np
    cfg=check(root); result={}
    for name,mode in CASES.items():
        d=root/name; r={"mode":mode,"ranks":32,"completed":(d/"QH_COMPLETE").is_file() and (d/"QH_COMPLETE").read_text().strip()=="40000 32"}
        try:
            f=d/"es_surface_history.dat"
            rows=[l.split() for l in f.read_text().splitlines() if l.startswith("FINAL ")] if f.exists() else []
            if rows:
                x=rows[-1];r.update(step=int(x[1]),time=float(x[2]),Un_rms=float(x[3]),Ut_rms=float(x[4]),Un_max=float(x[5]),Ut_max=float(x[6]),mean_Un=float(x[7]))
                r["surface_vector_rms"]=(r["Un_rms"]**2+r["Ut_rms"]**2)**.5
            for k,fname in [("pressure","sm_pressure_history.dat"),("pressure_cage","sm_pressure_cage_history.dat"),("velocity","sm_velocity_history.dat"),("core","sm_core_history.dat")]:
                f=d/fname
                if f.exists():
                    a=np.loadtxt(f,ndmin=2)
                    r[k+"_last"]=a[-1].tolist()
                    r[k+"_max_abs_cols"]=np.max(abs(a),axis=0).tolist()
            for step in (20000,40000):
                files=sorted(d.glob(f"es_native_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>150])
                    a=a[np.argsort(a[:,1])];w=a[:,3]/2
                    require(len(a)==131 and np.isclose(w.sum(),1),"wall quadrature")
                    dp=a[:,8]-a[:,9];dp-=np.dot(w,dp)
                    mu=a[:,2]; st=np.sqrt(np.maximum(0,1-mu*mu))
                    pwall=a[:,8]-np.dot(w,a[:,8])
                    cp=float(8*np.dot(w,-pwall*mu))
                    cv=float(8*np.dot(w,(a[:,11]+a[:,8])*mu-a[:,10]*st))
                    r[f"wall_{step}"]={"div_rms":float(np.sqrt(w@(a[:,12]**2))),
                        "pressure_mismatch_rms":float(np.sqrt(w@(dp**2))),
                        "shear_rms":float(np.sqrt(w@(a[:,10]**2))),
                        "SEM_surface_stress_diagnostic":{"Cd_pressure":cp,"Cd_viscous":cv,"Cd":cp+cv}}
                files=sorted(d.glob(f"stage37_samples_r*_t{step:06d}.dat"))
                if files:
                    a=np.vstack([np.loadtxt(f,ndmin=2) for f in files if f.stat().st_size>200])
                    a=a[np.argsort(a[:,0])]
                    b=np.loadtxt(root/f"sm_reference_t{step:06d}.dat",ndmin=2)
                    require(a.shape==b.shape and np.max(abs(a[:,:5]-b[:,:5]))<1e-8,"reference coordinates mismatch")
                    # stage37 format gid step time z/a R/a Uz Ur ...
                    mask=np.hypot(a[:,3],a[:,4])>=1.3
                    w=a[mask,4];du=a[mask,5:7]-b[mask,5:7]
                    rms=np.sqrt(np.sum(w[:,None]*du**2,axis=0)/w.sum())
                    div=a[mask,8]+a[mask,11]+a[mask,6]/(A*a[mask,4])
                    db=b[mask,8]+b[mask,11]+b[mask,6]/(A*b[mask,4])
                    r[f"exterior_difference_vs_9F_{step}"]={"count":int(mask.sum()),
                        "axial_rms":float(rms[0]),"radial_rms":float(rms[1]),
                        "vector_rms":float(np.linalg.norm(rms)),
                        "candidate_div_rms":float(np.sqrt(np.dot(w,div**2)/w.sum())),
                        "reference_9F_div_rms":float(np.sqrt(np.dot(w,db**2)/w.sum())),
                        "scope":"sample grid, not exact volume quadrature; 9F is not BF"}
            f=d/"sm_graddiv_history.dat"
            if f.exists():
                gd=np.loadtxt(f,ndmin=2)
                expected=np.r_[np.arange(1,11),np.arange(100,40001,100)]
                require(gd.shape[1]==5 and np.isfinite(gd).all(),"graddiv diagnostic")
                if r["completed"]:
                    require(np.array_equal(gd[:,0],expected),"graddiv step coverage")
                r["graddiv_last"]=gd[-1].tolist()
                r["graddiv_max_abs_cols"]=np.max(abs(gd),axis=0).tolist()
                r["graddiv_final_to_curl_ratio"]=float(gd[-1,4]/max(gd[-1,3],1e-30))
            # Actual committed active Lamb coefficients; force formula
            # follows Stage9F's axisymmetric mode-1 convention.
            f=d/"ne_coeff_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                r["coefficient_last_rows"]=a[-3:].tolist()
                for step in (20000,40000):
                    c=a[a[:,0]==step]
                    if c.shape==(3,8) and np.array_equal(c[:,1],[1,2,3]):
                        cd=drag(c[:,6:8])
                        r[f"Lamb_drag_{step}"]=cd
                        if step==20000:
                            bf={"Cd_pressure":0.5119577047717532,
                                "Cd_viscous":0.5766151366409902,
                                "Cd":1.0885728414127434}
                            r["BF_P24_t0p4_Cd_reference"]=bf
                            r["BF_Cd_relative_errors_t0p4"]={k:(cd[k]-v)/v for k,v in bf.items()}
            if rows:
                r["no_slip_screen"]=bool(r["Un_rms"]<=1e-4 and r["Ut_rms"]<=1e-4
                                         and r["Un_max"]<=1e-3 and r["Ut_max"]<=1e-3)
            f=d/"stage37_convergence_history.dat"
            if f.exists():
                a=np.loadtxt(f,ndmin=2)
                if a.shape[1]==13:
                    r["CFL_max"]=float(np.max(a[:,10]))
            f=d/"qh_runtime.log"
            if f.exists():
                r["last_runtime_lines"]=f.read_text(errors="replace").splitlines()[-30:]
            if list(d.glob("set0.f*")):
                r["native_binary_audit"]=native_audit(d,root,r["completed"])
            if r["completed"]:
                r["coupling_replay_audit"]=coupling_audit(d)
        except Exception as e: r["analysis_error"]=str(e)
        r["physical_improvement_proven"]=False
        result[name]=r
        print(name,r.get("step"),r.get("surface_vector_rms"),r.get("analysis_error",""))
    dump(root/"sm_audit.json",result)
def collect(root,archive):
    check(root);require(not archive.exists(),"archive exists")
    with tarfile.open(archive,"w:gz",compresslevel=3) as t:
        t.add(Path(__file__),arcname=Path(__file__).name)
        for f in root.iterdir():
            if f.is_file(): t.add(f,arcname=str(Path(root.name)/f.name))
        for name in CASES:
            d=root/name
            for f in d.iterdir():
                if f.is_file() and (f.name.startswith(("sm_","sf_","sp_","sn_","es_","ne_","stage37_","stage38_","stage39_","stage35AD_","stage23_","stage27_","stage33c_","stage19_","stage24_","qh_","slurm_","QH_","set0.f")) or f.name in ("SIZE","STAGE12","set.usr","set.par","set.slurm")):
                    t.add(f,arcname=str(Path(root.name)/name/f.name))
            for f in ("drive2.f","plan4.f","gmres.f"):
                t.add(d/"ACTIVE_CORE_BK/core"/f,arcname=str(Path(root.name)/name/"ACTIVE_CORE_BK/core"/f))
    print(archive,archive.stat().st_size)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    s=p.add_subparsers(dest="action",required=True)
    q=s.add_parser("prepare");q.add_argument("--previous",type=Path,required=True);q.add_argument("--out",type=Path,required=True)
    for act in ("check","analyze","collect"):
        q=s.add_parser(act);q.add_argument("--out",type=Path,required=True)
        if act=="collect":q.add_argument("--archive",type=Path,required=True)
    a=p.parse_args()
    if a.action=="prepare":prepare(a)
    elif a.action=="check":check(a.out)
    elif a.action=="analyze":analyze(a.out)
    else:collect(a.out,a.archive)
if __name__=="__main__":main()
