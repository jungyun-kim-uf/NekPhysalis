#!/usr/bin/env python3
"""A03 stationary sphere, snapshot-only native Nek audit. No evolution.
prepare/collect require stdlib; analyze requires numpy.
Run in Stage1 parent. Never modifies A03. No moving particle or forcing.
"""
import argparse, hashlib, json, re, shutil, subprocess, tarfile, csv
from pathlib import Path
SRC=Path("STAGE1_FULL_RUNS/A03_CONSISTENT")
ROOT=Path("NATIVE_OPERATOR_AUDIT")
HASHES={'set.usr': '3a569dd3f5bbd88b741c0d7b8d369ec4aa45a7ed0cd9b472ca9da37fb860385d', 'set.par': 'baadc83c0821444e55ed4e47201ba3396be4f6d0ed47ef8d39effd101b6193f2', 'SIZE': '3cde0d681f9f6b7ac926fd3feba048cd8ed4293e482928c4cd602351bd767e29', 'ACTIVE_CORE_BK/core/navier1.f': '2f662c6e61649ae274748b5895416e9db91e1da93c0f1bea9f199393d653d401', 'ACTIVE_CORE_BK/core/induct.f': '3dace10cb6d0def73083dc29dfd5376e7359a606b727b031110822612a17c273', 'ACTIVE_CORE_BK/core/bdry.f': '83cbf6339be2d251f12bf5074dd9bd3387a54bb5a0f89c6b943c1d18f2efc729', 'ACTIVE_CORE_BK/core/planx.f': '597ad11e679807933cf7b399987467f69e645bddbd1e048634a8a71bb4f9e677'}
FIELD_HASH="85387a251d728f745bed147a831ee82d7d8b6ffd8d57859c89c6798580b80a4e"
def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(2**20),b""): h.update(b)
    return h.hexdigest()
def once(s,a,b):
    if s.count(a)!=1: raise ValueError("anchor mismatch: "+a)
    return s.replace(a,b,1)
def patch(usr):
    # Retain original routines; only change diagnostic entry point.
    usr=once(usr,"      subroutine userchk\n","      subroutine na_legacy_userchk\n")
    beg=usr.index("      subroutine stage38_sample_near_sphere\n")
    end=usr.index("\n      end\n",beg)+len("\n      end\n")
    ring=usr[beg:end].replace("stage38_sample_near_sphere","na_rings")
    ring=once(ring,"parameter(nr=7,nt=48,ns=nr*nt)","parameter(nr=8,nt=48,ns=nr*nt)")
    ring=once(ring,"      ra(7)=1.50d0","      ra(7)=1.50d0\n      ra(8)=1.00d0")
    ring=ring.replace("stage38_rings_r","na_rings_r")
    return usr+"\n"+ring+"\n"+FORTRAN
FORTRAN=r"""
      subroutine userchk
      include 'SIZE'
      include 'TOTAL'
      logical done
      save done
      data done /.false./
      if (done) return
      done=.true.
      if (abs(time-0.8d0).gt.1.0d-9) then
         write(6,*) 'NA FATAL snapshot time mismatch ',time,istep
         call exitt
      endif
      call na_snapshot
      return
      end

      subroutine na_snapshot
      include 'SIZE'
      include 'TOTAL'
      real phys_xp,phys_yp,phys_zp,phys_up,phys_vp,phys_wp
      real phys_ox,phys_oy,phys_oz,phys_a,phys_rhop
      common /physalis_particle/ phys_xp,phys_yp,phys_zp,
     $ phys_up,phys_vp,phys_wp,phys_ox,phys_oy,phys_oz,
     $ phys_a,phys_rhop
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      logical intp_phys_rdy
      common /phys_intp_rdy/ intp_phys_rdy
      integer i,ios,na_count
      phys_xp=0.0d0
      phys_yp=0.0d0
      phys_zp=0.0d0
      phys_a=0.005d0
      phys_up=0.0d0
      phys_vp=0.0d0
      phys_wp=0.0d0
      phys_ox=0.0d0
      phys_oy=0.0d0
      phys_oz=0.0d0
      phys_rhop=1.0d0
      call rzero(s35p8,8)
      call rzero(s35f8,8)
      call rzero(s35pr8,8)
      call rzero(s35fr8,8)
      open(981,file='NA_COEFF.dat',status='old',iostat=ios)
      if (ios.ne.0) call exitt
      do i=1,3
         read(981,*,iostat=ios) s35p8(i),s35f8(i)
         if (ios.ne.0) call exitt
      enddo
      close(981)
      intp_phys_rdy=.false.
      ifield=1
      call na_dump
      call na_rings
      na_count=iglsum(1,1)
      if (na_count.ne.16) call exitt
      if (nid.eq.0) then
         open(981,file='NA_COMPLETE',status='replace')
         write(981,*) time,istep
         close(981)
      endif
      return
      end

      subroutine na_dump
      include 'SIZE'
      include 'TOTAL'
      integer n1,n2
      parameter(n1=lx1*ly1*lz1*lelv)
      parameter(n2=lx2*ly2*lz2*lelv)
      real gz(n1),gr(n1),rz(n1),rr(n1),dum(n1)
      real pm(n1),pa(n1),pb(n1),dv(n2)
      real pgz(n1),pgr(n1),pgw(n1)
      real hz(n1),hr(n1),hw(n1),h1(n1),h2(n1)
      real az(n1),ar(n1),aw(n1),ap(n2)
      real agz(n1),agr(n1),arz(n1),arr(n1),ad(n2)
      real ahz(n1),ahr(n1),ahw(n1),apgz(n1),apgr(n1)
      real apgw(n1),x,zr,rad,sw,nu,rs,na_a,na_dt,na_h,na_zero
      integer e,i,j,k,l,m,nt1,nt2,ig,mode
      character*80 fn
      save gz,gr,rz,rr,dum,pm,pa,pb,dv,pgz,pgr,pgw
      save hz,hr,hw,h1,h2,az,ar,aw,ap,agz,agr,arz,arr
      save ad,ahz,ahr,ahw,apgz,apgr,apgw
      nt1=lx1*ly1*lz1*nelv
      nt2=lx2*ly2*lz2*nelv
      call mappr(pm,pr,pa,pb)
      call gradm1(gz,gr,dum,vx)
      call gradm1(rz,rr,dum,vy)
      call opdiv(dv,vx,vy,vz)
      call opgradt(pgz,pgr,pgw,pr)
c     Reference Helmholtz action: constant mu and rho/dt.
c     Not the original BDF2 history-dependent assembled solve.
      na_zero=0.0d0
      na_a=0.005d0
      na_dt=2.0d-5
      na_h=abs(param(1))/na_dt
      call cfill(h1,abs(param(2)),nt1)
      call cfill(h2,na_h,nt1)
      call rzero(hw,nt1)
      call ophx(hz,hr,hw,vx,vy,vz,h1,h2)
c     Manufactured nodal field: zero solid + original Lamb outside.
c     Localize far away to avoid evaluating growing far-field modes.
c     All near elements (s <= 3a) see unmodified exterior Lamb.
      call rzero(az,nt1)
      call rzero(ar,nt1)
      call rzero(aw,nt1)
      call rzero(ap,nt2)
      nu=abs(param(2))/max(abs(param(1)),1.0d-30)
      do e=1,nelv
      do j=1,ly1
      do i=1,lx1
         l=i+lx1*(j-1)+lx1*ly1*(e-1)
         x=xm1(i,j,1,e)
         zr=ym1(i,j,1,e)
         rad=sqrt(x*x+zr*zr)
         rs=rad/0.005d0
         if (rs.ge.1.0d0.and.rs.le.4.0d0) then
            call s35ad_axisym8_vel(zr,na_zero,x,rad,
     $       na_a,nu,ar(l),sw,az(l))
         endif
      enddo
      enddo
      do j=1,ly2
      do i=1,lx2
         m=i+lx2*(j-1)+lx2*ly2*(e-1)
         x=xm2(i,j,1,e)
         zr=ym2(i,j,1,e)
         rad=sqrt(x*x+zr*zr)
         rs=rad/0.005d0
         if (rs.ge.1.0d0.and.rs.le.4.0d0) then
            call s35ad_axisym8_press(zr,na_zero,x,rad,
     $       na_a,ap(m))
         endif
      enddo
      enddo
      enddo
      call gradm1(agz,agr,dum,az)
      call gradm1(arz,arr,dum,ar)
      call opdiv(ad,az,ar,aw)
      call opgradt(apgz,apgr,apgw,ap)
      call rzero(ahw,nt1)
      call ophx(ahz,ahr,ahw,az,ar,aw,h1,h2)
      write(fn,'("na_vel_r",I5.5,".dat")') nid
      open(982,file=fn,status='replace')
      write(982,'(A)') '# eg i j z R uz ur pm bm1 '//
     $ 'uz_z uz_R ur_z ur_R pgz pgr hz hr '//
     $ 'Lz Lr Lz_z Lz_R Lr_z Lr_R Lpgz Lpgr Lhz Lhr'
      write(6,*) 'NA native velocity dump rank ',nid
      do e=1,nelv
c        Export all nodes of elements within bounding box +/- 3a.
         if (abs(xm1(1,1,1,e)).gt.0.015000001d0) cycle
         if (ym1(1,1,1,e).gt.0.015000001d0) cycle
         ig=lglel(e)
         do j=1,ly1
         do i=1,lx1
            l=i+lx1*(j-1)+lx1*ly1*(e-1)
            write(982,'(3I9,1x,1p24e25.16)')
     $       ig,i,j,xm1(i,j,1,e),ym1(i,j,1,e),
     $       vx(i,j,1,e),vy(i,j,1,e),pm(l),bm1(i,j,1,e),
     $       gz(l),gr(l),rz(l),rr(l),pgz(l),pgr(l),
     $       hz(l),hr(l),az(l),ar(l),agz(l),agr(l),
     $       arz(l),arr(l),apgz(l),apgr(l),ahz(l),ahr(l)
         enddo
         enddo
      enddo
      close(982)
      write(fn,'("na_pres_r",I5.5,".dat")') nid
      open(983,file=fn,status='replace')
      write(983,'(A)') '# eg i j z R p weakdiv Lp Lweakdiv'
      do e=1,nelv
         if (abs(xm1(1,1,1,e)).gt.0.015000001d0) cycle
         if (ym1(1,1,1,e).gt.0.015000001d0) cycle
         ig=lglel(e)
         do j=1,ly2
         do i=1,lx2
            m=i+lx2*(j-1)+lx2*ly2*(e-1)
            write(983,'(3I9,1x,1p6e25.16)')
     $       ig,i,j,xm2(i,j,1,e),ym2(i,j,1,e),
     $       pr(i,j,1,e),dv(m),ap(m),ad(m)
         enddo
         enddo
      enddo
      close(983)
      return
      end
"""
def prepare(src,root):
    src=src.resolve(); root=root.resolve()
    if root.exists(): raise FileExistsError(root)
    if any(c.isspace() for c in str(root)): raise ValueError("Whitespace in Nek path")
    for f,h in HASHES.items():
        if sha(src/f)!=h: raise ValueError("A03 source mismatch: "+f)
    fld=src/"set0.f00004"
    if sha(fld)!=FIELD_HASH: raise ValueError("A03 final snapshot hash mismatch")
    rows=[l.split() for l in (src/"stage35AD_coeff8.dat").read_text().splitlines() if l.split() and l.split()[0]=="40000"]
    if len(rows)!=3 or sorted(int(float(r[2])) for r in rows)!=[1,2,3]: raise ValueError("missing final coefficients")
    rows.sort(key=lambda r:float(r[2]))
    for r in rows:
        if abs(float(r[1])-.8)>1e-9 or len(r)!=7: raise ValueError("coefficient record mismatch")
    for f in ["set.slurm","makenek","set.re2","set.ma2"]:
        if not (src/f).is_file(): raise FileNotFoundError(src/f)
    usr=patch((src/"set.usr").read_text())
    par=once((src/"set.par").read_text(),"numSteps = 40000","numSteps = 0")
    par=once(par,"[GENERAL]","[GENERAL]\nstartFrom = audit_snapshot.fld")
    sl=(src/"set.slurm").read_text()
    # Reuse actual build environment, bypass cold-start mesh generator and full-run checks.
    sl=sl[:sl.index('test -f drag.dat ||')]
    sl=once(sl,'[[ -f "$case_dir/README_Q6_Diagnostic.md" ]] || {\n  echo "Run cd <diagnostic_case> before sbatch set.slurm" >&2\n  exit 2\n}','test -s "$case_dir/audit_snapshot.fld" || fail "missing snapshot"')
    sl=once(sl,'bash ./prepare_mesh.sh','test -s set.re2 && test -s set.ma2')
    sl=once(sl,"numSteps[[:space:]]*=[[:space:]]*40000","numSteps[[:space:]]*=[[:space:]]*0")
    sl=sl.replace('echo "Q6D: cold start P6, 16 MPI, steps=40000, dt=2e-5"','echo "NA: snapshot only, no time advancement"')
    sl=once(sl,'echo N | bash ./makenek set','( flock -x 9; echo N | bash ./makenek set ) 9>"$NEK_BASE/.nekphysalis_build.lock"')
    sl+='\ntest -s NA_COMPLETE || fail "native snapshot audit incomplete"\n'
    sl+='for kind in vel pres; do\n  [[ $(find . -maxdepth 1 -name "na_${kind}_r*.dat" | wc -l) -eq 16 ]] || fail "missing rank dumps"\ndone\n'
    root.mkdir(parents=True)
    d=root/"N00_A03_SNAPSHOT"; d.mkdir()
    for f in src.iterdir():
        if f.is_file() and (f.name in {"SIZE","STAGE12","makenek","makefile"} or f.suffix in {".sh",".py",".box",".re2",".ma2",".map",".rea",".usr",".par",".slurm",".h",".inc",".md",".cfg",".txt"}):
            shutil.copy2(f,d/f.name)
    shutil.copytree(src/"ACTIVE_CORE_BK/core",d/"ACTIVE_CORE_BK/core")
    shutil.copy2(fld,d/"audit_snapshot.fld")
    (d/"set.usr").write_text(usr); (d/"set.par").write_text(par)
    (d/"set.slurm").write_text(sl)
    (d/"NA_COEFF.dat").write_text("".join(f"{r[5]} {r[6]}\n" for r in rows))
    ref=root/"reference";ref.mkdir()
    for p in src.glob("stage38_rings_r*_t040000.dat"): shutil.copy2(p,ref/p.name)
    zones={}
    for p in src.glob("Q6diag_vel_rank*.csv"):
        with p.open() as ff:
            for q in csv.DictReader(ff):
                if q["phase"]!="POST_COEFF_UPDATE" or q["step"]!="40000": continue
                key=tuple(int(q[k]) for k in ("global_element","i","j"))
                zone="C" if int(q["cage_u"]) else ("S" if int(q["inside_u"]) else "F")
                if key in zones and zones[key]!=zone: raise ValueError("conflicting archived masks")
                zones[key]=zone
    with (ref/"NA_ZONE.csv").open("w") as ff:
        wr=csv.writer(ff);wr.writerow(["eg","i","j","zone"])
        for key,val in sorted(zones.items()): wr.writerow([*key,val])
    (root/"manifest.json").write_text(json.dumps(dict(source=str(src),snapshot_sha=FIELD_HASH,source_hashes=HASHES,coefficients=[[float(r[5]),float(r[6])] for r in rows],scope="snapshot read only; reference Helmholtz local action; no Schur probe",steps=0,ranks=16),indent=2))
    subprocess.run(["bash","-n",str(d/"set.slurm")],check=True)
    print("READY",d)
def analyze(root):
    import numpy as np
    d=root/"N00_A03_SNAPSHOT"
    if not (d/"NA_COMPLETE").exists(): raise ValueError("audit not complete")
    def load(paths):
        rows=[]
        for p in sorted(paths):
            lines=[l for l in p.read_text().splitlines() if l.strip() and not l.startswith("#")]
            if lines: rows.extend([[float(x) for x in l.split()] for l in lines])
        a=np.asarray(rows)
        if not len(a) or not np.isfinite(a).all(): raise ValueError("empty or nonfinite dump")
        return a
    v=load(d.glob("na_vel_r*.dat")); p=load(d.glob("na_pres_r*.dat"))
    r=load(d.glob("na_rings_r*.dat"))
    if v.shape[1]!=27 or p.shape[1]!=9 or r.shape[1]!=20: raise ValueError(f"unexpected shapes {v.shape} {p.shape} {r.shape}")
    if len(r)!=384 or len(set(map(tuple,r[:,:2])))!=384 or np.any(r[:,-1]>=2): raise ValueError("ring completeness/findpts")
    def groups(a,n):
        g={}
        for eid in np.unique(a[:,0]):
            b=a[a[:,0]==eid]; b=b[np.lexsort((b[:,1],b[:,2]))]
            if len(b)!=n*n: raise ValueError("incomplete element")
            b=b.reshape(n,n,-1);g[int(eid)]=b
        return g
    vg=groups(v,7); pg=groups(p,5)
    def weights(nodes,x):
        return np.array([np.prod([(x-nodes[j])/(nodes[i]-nodes[j]) for j in range(len(nodes)) if j!=i]) for i in range(len(nodes))])
    def interp(b,x,y):
        xx=b[0,:,3]; yy=b[:,0,4]
        if np.max(abs(b[:,:,3]-xx[None,:]))>1e-12 or np.max(abs(b[:,:,4]-yy[:,None]))>1e-12: raise ValueError("nonseparable native geometry")
        return np.einsum("i,j,ijc->c",weights(yy,y),weights(xx,x),b)
    # Read exact archived field; compare output polynomial against native restart.
    raw=(d/"audit_snapshot.fld").read_bytes()
    hdr=raw[:132].decode("ascii").split()
    if hdr[:4]!=["#std","8","7","7"] or hdr[11]!="XUP": raise ValueError("snapshot layout mismatch")
    nel=int(hdr[5]); count=nel*49
    endian=next((e for e in ("<",">") if abs(np.frombuffer(raw[132:136],dtype=e+"f4")[0]-6.54321)<1e-4),None)
    if endian is None: raise ValueError("invalid snapshot endian")
    ids=np.frombuffer(raw,dtype=endian+"i4",count=nel,offset=136)
    vals=np.frombuffer(raw,dtype=endian+"f8",offset=136+4*nel)
    if len(vals)!=5*count: raise ValueError("snapshot length mismatch")
    pos=vals[:2*count].reshape(nel,2,7,7)
    vel=vals[2*count:4*count].reshape(nel,2,7,7)
    pres=vals[4*count:].reshape(nel,7,7)
    io={int(k):i for i,k in enumerate(ids)}
    zones={}
    with (root/"reference"/"NA_ZONE.csv").open() as ff:
        for q in csv.DictReader(ff): zones[tuple(int(q[k]) for k in ("eg","i","j"))]=q["zone"]
    result=[]
    support=[]
    stored=[]
    for row in r:
        x,y=row[7:9]*.005
        candidates=[e for e,b in vg.items() if b[:,:,3].min()-1e-12<=x<=b[:,:,3].max()+1e-12 and b[:,:,4].min()-1e-12<=y<=b[:,:,4].max()+1e-12]
        if not candidates: raise ValueError("point outside exported elements")
        # GL points usually unique; ties choose deterministic lowest global id.
        e=min(candidates); q=interp(vg[e],x,y); pp=interp(pg[e],x,y)
        # Output uses GLL values after axis remapping; x is affine/separable.
        k=io[e]; xy=pos[k]; wx=weights(xy[0,0,:],x); wy=weights(xy[1,:,0],y)
        uv=np.einsum("i,j,cij->c",wy,wx,vel[k])
        ppout=float(np.einsum("i,j,ij",wy,wx,pres[k]))
        stored.append([int(row[0]),int(row[1]),*uv,ppout,q[5],q[6],q[7],pp[5]])
        b=vg[e]; ww=np.outer(weights(b[:,0,4],y),weights(b[0,:,3],x))
        sums={z:0.0 for z in ("S","C","F","UNKNOWN")}
        for j in range(7):
            for i in range(7):
                # Q6 archive omits free nodes beyond 1.5a by design.
                rad=np.hypot(b[j,i,3],b[j,i,4])/.005
                zone=zones.get((e,i+1,j+1),"F" if zones and rad>1.500000001 else "UNKNOWN")
                sums[zone]+=abs(ww[j,i])
        support.append([int(row[0]),int(row[1]),e,*[sums[z]/sum(sums.values()) for z in ("S","C","F","UNKNOWN")]])
        mu=row[5]; st=np.sqrt(max(0,1-mu*mu))
        result.append([int(row[0]),int(row[1]),row[4],mu,row[6],e,len(candidates),*row[9:12],q[5],q[6],q[7],pp[5],q[5]*mu+q[6]*st,-q[5]*st+q[6]*mu,*row[15:19],*q[9:13]])
    a=np.asarray(result)
    header="ring theta s_a mu weight eg candidates fg_uz fg_ur fg_p native_uz native_ur mapped_p native_GL_p un ut fg_uz_z fg_uz_R fg_ur_z fg_ur_R native_uz_z native_uz_R native_ur_z native_ur_R".split()
    np.savetxt(root/"native_ring_comparison.csv",a,delimiter=",",header=",".join(header),comments="")
    stored=np.asarray(stored)
    np.savetxt(root/"native_vs_stored.csv",stored,delimiter=",",header="ring,theta,stored_uz,stored_ur,stored_p,native_uz,native_ur,mapped_p,native_GL_p",comments="")
    np.savetxt(root/"native_extraction_support.csv",support,delimiter=",",header="ring,theta,eg,solid,cage,free,unknown",comments="")
    # Actual native operator actions, not strong pointwise residuals.
    ops=[]
    for e,b in vg.items():
        bp=pg[e]
        ops.append(dict(eg=e,actual_weakdiv_l2=float(np.linalg.norm(bp[:,:,6])),manufactured_weakdiv_l2=float(np.linalg.norm(bp[:,:,8])),
            actual_pressure_gradient_l2=float(np.linalg.norm(b[:,:,13:15])),manufactured_pressure_gradient_l2=float(np.linalg.norm(b[:,:,23:25])),
            actual_helmholtz_l2=float(np.linalg.norm(b[:,:,15:17])),manufactured_helmholtz_l2=float(np.linalg.norm(b[:,:,25:27])),
            mass_sum=float(np.sum(b[:,:,8]))))
    with (root/"native_element_operator_metrics.csv").open("w") as ff:
        wr=csv.DictWriter(ff,fieldnames=list(ops[0]));wr.writeheader();wr.writerows(ops)
    metrics=[]
    def rms(x,w): return float(np.sqrt(np.sum(w*x*x)/np.sum(w)))
    for rid in sorted(set(a[:,0])):
        b=a[a[:,0]==rid]; w=b[:,4]
        pd=b[:,9]-b[:,12]; pd-=np.average(pd,weights=w)
        gd=b[:,9]-b[:,13]; gd-=np.average(gd,weights=w)
        ss=stored[stored[:,0]==rid]
        pdout=ss[:,4]-ss[:,7]; pdout-=np.average(pdout,weights=w)
        metrics.append(dict(stored_native_velocity_max=float(np.max(abs(ss[:,2:4]-ss[:,5:7]))),stored_native_mapped_pressure_gf_max=float(np.max(abs(pdout))),s_a=float(b[0,2]),native_un_rms=rms(b[:,14],w),native_ut_rms=rms(b[:,15],w),fg_native_velocity_max=float(np.max(abs(b[:,7:9]-b[:,10:12]))),fg_mapped_pressure_gf_max=float(np.max(abs(pd))),fg_GL_pressure_gf_max=float(np.max(abs(gd))),gradient_max=float(np.max(abs(b[:,16:20]-b[:,20:24])))))
    with (root/"native_ring_metrics.csv").open("w") as f:
        wr=csv.DictWriter(f,fieldnames=list(metrics[0]));wr.writeheader();wr.writerows(metrics)
    ref=list((root/"reference").glob("*.dat")); summary={"ring_metrics":metrics,"note":"native GL pressure is from restart, not original pre-output DOFs; weakdiv/pressure gradient/Helmholtz actions are not pointwise quantities"}
    if ref:
        old=load(ref); idx={(int(b[0]),int(b[1])):b for b in old}
        pairs=[(b,idx[(int(b[0]),int(b[1]))]) for b in r if (int(b[0]),int(b[1])) in idx and b[0]<=7]
        if pairs:
            new,old=map(np.asarray,zip(*pairs))
            summary["archived_ring_count"]=len(new)
            summary["archive_fg_velocity_max"]=float(np.max(abs(new[:,9:11]-old[:,9:11])))
            summary["archive_lamb_max"]=float(np.max(abs(new[:,12:15]-old[:,12:15])))
            summary["archive_pressure_gf_max_by_ring"]={str(int(k)):float(np.max(abs((q:=new[new[:,0]==k,11]-old[new[:,0]==k,11])-q.mean()))) for k in np.unique(new[:,0])}
    (root/"native_audit.json").write_text(json.dumps(summary,indent=2))
    print(json.dumps(summary,indent=2))
def collect(root,archive):
    with tarfile.open(archive,"w:gz") as t:
        for p in list(root.glob("*"))+list((root/"reference").glob("*"))+list((root/"N00_A03_SNAPSHOT").glob("*")):
            if p.is_file() and (p.name.startswith(("na_","NA_","native_","slurm_","stage38_rings")) or p.name in {"manifest.json","set.usr","set.par","SIZE","set.slurm","build.log"}):
                t.add(p,arcname=str(p.relative_to(root.parent)))
    print(archive)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument("action",choices=["prepare","analyze","collect"])
    p.add_argument("--source",type=Path,default=SRC)
    p.add_argument("--root",type=Path,default=ROOT)
    p.add_argument("--archive",type=Path,default=Path("NATIVE_OPERATOR_AUDIT_RESULTS.tar.gz"))
    a=p.parse_args()
    if a.action=="prepare": prepare(a.source,a.root)
    elif a.action=="analyze": analyze(a.root)
    else: collect(a.root,a.archive)
if __name__=="__main__": main()
