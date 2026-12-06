#!/usr/bin/env python3
"""Stage 8G: live Fortran Q48/QE8/QE16 coefficient-update bridge.
Standalone; reuses successful Stage8F frozen restart only. No CFD steps.
Generates an isolated candidate N13 .usr, not a production case.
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


def sha(p):
    h=hashlib.sha256()
    with p.open("rb") as f:
        for b in iter(lambda:f.read(1<<20),b""): h.update(b)
    return h.hexdigest()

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


QF_MANIFEST_SHA='847dd6c00b810fd9986ec5522bee057e97235a23f61a7fcd465132401bf1170f'
QF_AUDIT_SHA='dee0db0c56f0312dca55ff4ed69cdc481138c4d4220e66d23682ea9a3878f99e'
QF_RAW_SHA={'qf_bounds_r00000.dat': '3704d5856d2a9b9ff563837616efa1fec7a9b2e1e953f613e1a955684f87c3c9', 'qf_bounds_r00001.dat': '9e58e9cc88074e400fc7004c67c11c5ceb37330680932c0de70a9152ece063db', 'qf_bounds_r00002.dat': '1659265ebc58e145fbcad3346297715a899dde0d3334f3616ca1eb7614d75ebb', 'qf_bounds_r00003.dat': 'e6628a4d34ac8358855a7949f684826f0527622d3f188bf4274e37fb3b69459d', 'qf_bounds_r00004.dat': '94178d7d6a758914841b0004ca7c284ac59e9d7b56c3de0ce1e3b3e157d90885', 'qf_bounds_r00005.dat': '9ad1d76347261de1ae7d995ed7d649ccbc25f024a7605d537b8147bc51dd562a', 'qf_bounds_r00006.dat': '853746feefb0db6141b451e5c50b7c64341353a5efc76a1d3a50077c9b683081', 'qf_bounds_r00007.dat': 'cab537a04327a9df5a58354d1e12c7a2c8f122e16aeba0345b1085f1a93468b2', 'qf_nodes_r00000.dat': 'a24167f2e56919f6f00848041ca03573e993c2bf999a0daa7ce69ccedc5a8a9a', 'qf_nodes_r00001.dat': 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'qf_nodes_r00002.dat': 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'qf_nodes_r00003.dat': 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'qf_nodes_r00004.dat': 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'qf_nodes_r00005.dat': 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'qf_nodes_r00006.dat': 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'qf_nodes_r00007.dat': 'e3b0c44298fc1c149afbf4c8996fb92427ae41e4649b934ca495991b7852b855', 'QF_COMPLETE': '2058b3ac995fa4e63edce1091a5568cfb9d09bd207dfdeac420a1edb957a0556'}
HISTORY_SHA='f5baf0a89f35c2d6660d6c7bc2d39b6c5deb1103b6880dafa2f85513a57999bd'
UPDATE_SHA='69c2aec03bce8174aaa2c4cfbdabcffd6196a106cc4545df247e60736bdeee5c'

def fixed_real(v):
    return f"{float(v):.17e}".replace("e","d")

def subroutine(text,name):
    pattern=r"(?m)^      subroutine "+re.escape(name)+r"(?:\s*\(|\s*$)"
    m=re.search(pattern,text)
    if not m: raise ValueError("missing subroutine "+name)
    e=re.search(r"(?m)^      end\s*$",text[m.start():])
    if not e: raise ValueError("missing end "+name)
    return text[m.start():m.start()+e.end()].rstrip()+"\n"

def update_block(text):
    a="      subroutine s35ad_axisym8_update\n"
    b="      subroutine s35ad_axisym8_vel"
    if text.count(a)!=1 or text.count(b)!=1:raise ValueError("update anchor")
    u=text[text.index(a):text.index(b)]
    if hashlib.sha256(u.encode()).hexdigest()!=UPDATE_SHA:raise ValueError("update changed")
    return u

def replace_once(s,a,b):
    if s.count(a)!=1:raise ValueError("anchor not unique: "+a)
    return s.replace(a,b,1)

def initializer(order,x,w,bounds):
    n=len(x)
    if n!=6*order or bounds.shape!=(6,5):raise ValueError("six segments required")
    name="qg_rule"+str(order)
    lines=[f"      subroutine {name}(qg_g,qg_w,qg_a,qg_q,qg_zp)",
           "      include 'SIZE'","      include 'TOTAL'",
           f"      real qg_g({n}),qg_w({n}),qg_a,qg_q,qg_zp",
           "      integer qg_count,qg_e,qg_k,qg_j,qg_bad,qg_hits",
           "      integer qg_ids(6),qg_seen(6)",
           "      real qg_bnd(4,6),qg_box(4),qg_lo,qg_hi,qg_rs",
           "      logical qg_first",
           "      save qg_first","      data qg_first /.true./",
           "      if (abs(qg_a-0.005d0).gt.1.d-13.or.",
           "     $ abs(qg_q-1.14d0).gt.1.d-12.or.abs(qg_zp).gt.1.d-13)",
           "     $ call exitt",
           "      if (lx1.ne.7.or.ly1.ne.7.or.lx2.ne.5",
           "     $ .or.ly2.ne.5.or..not.ifaxis.or.ifsplit.or.ifstrs)",
           "     $ call exitt",
           "      if (qg_first) then",
           "         qg_count=iglsum(nelv,1)",
           "         if (qg_count.ne.6400) call exitt",
           "         qg_rs=qg_a*qg_q",
           "         call izero(qg_seen,6)",
           "         qg_bad=0",
           "         qg_hits=0"]
    for i,row in enumerate(bounds,1):
        lines.append(f"         qg_ids({i})={int(row[0])}")
        for j,v in enumerate(row[1:],1):
            lines.append(f"         qg_bnd({j},{i})={fixed_real(v)}")
    lines+=["         do qg_e=1,nelv",
            "            qg_box(1)=xm1(1,1,1,qg_e)",
            "            qg_box(2)=xm1(lx1,1,1,qg_e)",
            "            qg_box(3)=ym1(1,1,1,qg_e)",
            "            qg_box(4)=ym1(1,ly1,1,qg_e)",
            "            if (qg_box(2).le.qg_box(1).or.",
            "     $          qg_box(4).le.qg_box(3)) qg_bad=qg_bad+1",
            "            qg_lo=sqrt(max(qg_box(1),-qg_box(2),0.d0)**2",
            "     $                 +max(qg_box(3),-qg_box(4),0.d0)**2)",
            "            qg_hi=sqrt(max(abs(qg_box(1)),abs(qg_box(2)))**2",
            "     $                 +max(abs(qg_box(3)),abs(qg_box(4)))**2)",
            "            if (qg_lo.gt.qg_rs+1.d-12.or.",
            "     $          qg_hi.lt.qg_rs-1.d-12) cycle",
            "            qg_hits=qg_hits+1",
            "            qg_j=0",
            "            do qg_k=1,6",
            "               if (lglel(qg_e).eq.qg_ids(qg_k)) qg_j=qg_k",
            "            enddo",
            "            if (qg_j.eq.0) then",
            "               qg_bad=qg_bad+1",
            "            else",
            "               qg_seen(qg_j)=qg_seen(qg_j)+1",
            "               do qg_k=1,4",
            "                  if (abs(qg_box(qg_k)-qg_bnd(qg_k,qg_j))",
            "     $                .gt.1.d-12) qg_bad=qg_bad+1",
            "               enddo",
            "            endif",
            "         enddo",
            "         qg_hits=iglsum(qg_hits,1)",
            "         if (qg_hits.ne.6) call exitt",
            "         do qg_k=1,6",
            "            qg_count=iglsum(qg_seen(qg_k),1)",
            "            if (qg_count.ne.1) call exitt",
            "         enddo",
            "         qg_bad=iglsum(qg_bad,1)",
            "         if (qg_bad.ne.0) call exitt",
            f"         if (nid.eq.0) write(6,*) 'QG RULE QE{order}',{n}",
            "         qg_first=.false.","      endif"]
    for i,(xx,ww) in enumerate(zip(x,w),1):
        lines.extend([f"      qg_g({i})={fixed_real(xx)}",f"      qg_w({i})={fixed_real(ww)}"])
    lines+=["      return","      end",""]
    return "\n".join(lines)

def modify_update(u,order,clone=False):
    rule=f"qg_rule{order}"
    u=replace_once(u,"      call s35ar_gl_init(s35gx,s35gw)",
                   f"      call {rule}(s35gx,s35gw,phys_a,\n     $     r_sample_over_a,phys_zp)")
    # Label only the sampled data, keeping the live coefficient-history schema.
    u=replace_once(u,"file='ne_samples.dat'",f"file='ne_samples_qe{order}.dat'")
    if clone:
        u=replace_once(u,"      subroutine s35ad_axisym8_update",f"      subroutine qg_update{order}")
        u=replace_once(u,"call es_native_extract(",f"call qg_extract{order}(")
        u=replace_once(u,"file='ne_coeff_history.dat'",f"file='qg_history{order}.dat'")
        # Two appearances in separate open branches.
        if u.count("file='stage35AD_coeff8.dat'")!=2:raise ValueError("history anchors")
        u=u.replace("file='stage35AD_coeff8.dat'",f"file='qg_coeff{order}.dat'")
    if order!=8:
        u=replace_once(u,"parameter(s35ng=48)",f"parameter(s35ng={6*order})")
    return u

def clone_sampler(text,order):
    u=subroutine(text,"es_native_extract")
    u=replace_once(u,"subroutine es_native_extract(",f"subroutine qg_extract{order}(")
    if order!=8:
        u=re.sub(r"\b48\b",str(6*order),u)
    return u

def diagnostic_userchk(committed):
    # Seed each independent update with same final committed coefficients.
    # Field arrays are copied to detect unintended changes by mappr etc.
    out=[
"      subroutine userchk",
"      include 'SIZE'",
"      include 'TOTAL'",
"      integer qg_i,qg_nv,qg_np,qg_count",
"      real qg_vx(lx1*ly1*lz1*lelt)",
"      real qg_vy(lx1*ly1*lz1*lelt)",
"      real qg_pr(lx2*ly2*lz2*lelt)",
"      real qg_err,qg_global",
"      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)",
"      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8",
"      logical qg_done",
"      save qg_done",
"      data qg_done /.false./",
"      if (qg_done) return",
"      qg_done=.true.",
"      if (nsteps.ne.0.or.np.ne.8.or.abs(time-0.8d0).gt.1.d-9)",
"     $ call exitt",
"      ifield=1",
"      call physalis_update_particle_state",
"      call s35ad_init_once",
"      qg_nv=lx1*ly1*lz1*nelv",
"      qg_np=lx2*ly2*lz2*nelv",
"      call copy(qg_vx,vx,qg_nv)",
"      call copy(qg_vy,vy,qg_nv)",
"      call copy(qg_pr,pr,qg_np)"]
    for call in ("s35ad_axisym8_update","qg_update8","qg_update16"):
        for name in ("s35p8","s35f8","s35pr8","s35fr8"):
            out.append(f"      call rzero({name},8)")
        for i,(p,f) in enumerate(committed,1):
            out.extend([f"      s35p8({i})={fixed_real(p)}",f"      s35f8({i})={fixed_real(f)}"])
        out.append("      call "+call)
        # Check no change after every update, not just at end.
        out.extend([
"      call qg_field_guard(qg_vx,qg_vy,qg_pr,qg_global)",
"      if (nid.eq.0) write(6,*) 'QG FIELD CHANGE',qg_global",
"      if (qg_global.gt.1.d-14) call exitt"])
    # Restore coefficient state (no cage/force/feedback operation).
    for name in ("s35p8","s35f8","s35pr8","s35fr8"):
        out.append(f"      call rzero({name},8)")
    for i,(p,f) in enumerate(committed,1):
        out.extend([f"      s35p8({i})={fixed_real(p)}",f"      s35f8({i})={fixed_real(f)}"])
    out.extend([
"      qg_count=iglsum(nelv,1)",
"      if (qg_count.ne.6400) call exitt",
"      if (nid.eq.0) then",
"         open(990,file='QG_COMPLETE',status='new')",
"         write(990,*) time,istep,nsteps,np,qg_count,qg_global",
"         close(990)",
"      endif",
"      return",
"      end",
"",
"      subroutine qg_field_guard(qg_u,qg_v,qg_p,qg_e)",
"      include 'SIZE'",
"      include 'TOTAL'",
"      real qg_u(*),qg_v(*),qg_p(*),qg_e,qg_d",
"      integer qg_i,qg_j,qg_k,qg_l,qg_m",
"      qg_d=0.d0",
"      qg_m=0",
"      do qg_l=1,nelv",
"      do qg_k=1,lz1",
"      do qg_j=1,ly1",
"      do qg_i=1,lx1",
"         qg_m=qg_m+1",
"         qg_d=max(qg_d,abs(vx(qg_i,qg_j,qg_k,qg_l)-qg_u(qg_m)))",
"         qg_d=max(qg_d,abs(vy(qg_i,qg_j,qg_k,qg_l)-qg_v(qg_m)))",
"      enddo",
"      enddo",
"      enddo",
"      enddo",
"      qg_m=0",
"      do qg_l=1,nelv",
"      do qg_k=1,lz2",
"      do qg_j=1,ly2",
"      do qg_i=1,lx2",
"         qg_m=qg_m+1",
"         qg_d=max(qg_d,abs(pr(qg_i,qg_j,qg_k,qg_l)-qg_p(qg_m)))",
"      enddo",
"      enddo",
"      enddo",
"      enddo",
"      qg_e=glmax(qg_d,1)",
"      return",
"      end",
""])
    return "\n".join(out)

def build_sources(qf_source,n13_source,seg,committed,bounds):
    u=update_block(n13_source)
    if update_block(qf_source)!=u:raise ValueError("QF vs N13 update mismatch")
    oldnative=subroutine(n13_source,"es_native_extract")
    if subroutine(qf_source,"es_native_extract")!=oldnative:raise ValueError("native sampler mismatch")
    anchor="      subroutine userchk\n"
    if qf_source.count(anchor)!=1:raise ValueError("QF userchk anchor")
    prefix=qf_source.split(anchor)[0]
    if "subroutine qf_" in prefix:raise ValueError("unexpected QF routines")
    ini={o:initializer(o,*rule(o,seg),bounds) for o in (8,16)}
    add=diagnostic_userchk(committed)
    for o in (8,16):
        add+="\n"+modify_update(u,o,True)+"\n"+clone_sampler(n13_source,o)+"\n"+ini[o]
    candidate=replace_once(n13_source,u,modify_update(u,8))+"\n"+ini[8]
    for line in (add+modify_update(u,8)).splitlines():
        if line and line[0] not in "cC*!" and len(line)>72:
            raise ValueError("fixed-form line exceeds 72: "+line)
    return prefix+add,candidate

def prepare_g(src,n13,out):
    src=src.resolve();n13=n13.resolve();out=out.resolve()
    if out.exists() or any(p in out.parents or out in p.parents or p==out for p in (src,n13)):
        raise ValueError("Use a fresh separate diagnostic directory")
    mf=src/"QF_INPUT_SHA256.txt"
    if sha(mf)!=QF_MANIFEST_SHA:raise ValueError("not the archived successful 8F input manifest")
    if sha(src/"qf_audit.json")!=QF_AUDIT_SHA:raise ValueError("not archived 8F audit")
    for n,h in QF_RAW_SHA.items():
        if sha(src/n)!=h:raise ValueError("QF raw data changed: "+n)
    if sha(n13/"set.usr")!=SHA:raise ValueError("N13 source changed")
    if sha(n13/"ne_coeff_history.dat")!=HISTORY_SHA:raise ValueError("N13 history changed")
    entries={}
    for line in mf.read_text().splitlines():
        digest,n=line.split(maxsplit=1)
        p=Path(n)
        if p.is_absolute() or ".." in p.parts or n in entries:raise ValueError("unsafe manifest")
        if sha(src/n)!=digest:raise ValueError("QF input changed: "+n)
        entries[n]=digest
    if sha(n13/"set0.f00004")!=entries["audit_snapshot.fld"]:raise ValueError("N13 snapshot changed")
    report=json.loads((src/"qf_audit.json").read_text())
    if not all(report[k] for k in ("same_state_interpolation_pass","original_runtime_control_agrees","QE32_vs_QE64_converged")):
        raise ValueError("QF diagnostics not passed")
    b,el,meta=load_elements(src);seg=split_intervals(b,A*Q)
    if [e for _,_,e in seg]!=[71,72,232,233,73,74]:raise ValueError("unexpected segments")
    if not np.allclose(seg,report["segments"],rtol=0,atol=1e-13):raise ValueError("segment mismatch")
    h=read_table(n13/"ne_coeff_history.dat",8)
    h=h[h[:,0]==40000];h=h[h[:,1].argsort()]
    if h.shape!=(3,8) or not np.array_equal(h[:,1],[1,2,3]) or max(abs(h[:,3]-.01))>1e-14:
        raise ValueError("unexpected final coefficient state")
    committed=h[:,6:8]
    source,candidate=build_sources((src/"set.usr").read_text(),(n13/"set.usr").read_text(),seg,committed,b)
    sl=(src/"set.slurm").read_text()
    for a,z in (("QF_READY","QG_READY"),("QF_INPUT_SHA256.txt","QG_INPUT_SHA256.txt"),
                ("QF_COMPLETE","QG_COMPLETE"),("QF: native sampling, zero CFD steps","QG: live coefficient update, zero CFD steps")):
        sl=replace_once(sl,a,z)
    out.mkdir()
    for n in entries:
        if n=="QF_READY":continue
        dst=out/n;dst.parent.mkdir(parents=True,exist_ok=True);shutil.copy2(src/n,dst)
    (out/"set.usr").write_text(source)
    (out/"set.slurm").write_text(sl)
    (out/"CANDIDATE_N13_QE8.usr").write_text(candidate)
    import difflib
    (out/"CANDIDATE_N13_QE8.diff").write_text("".join(difflib.unified_diff(
        (n13/"set.usr").read_text().splitlines(True),candidate.splitlines(True),
        fromfile="N13/set.usr",tofile="CANDIDATE_N13_QE8.usr")))
    expect={"segments":seg,"committed_seed":committed.tolist(),"beta":.01,
            "source_QF_manifest":QF_MANIFEST_SHA,"source_N13_sha":SHA,
            "scope":"frozen restart; no cage reconstruction, feedback or CFD",
            "candidate_scope":"same fixed affine N13 mesh, stationary sphere, q/a=1.14, HN3 only",
            "candidate_ready_for_coupled_run":False,"rules":{}}
    names=[n for n in entries if n!="QF_READY"]
    for label,o,split in (("Q48",48,False),("QE8",8,True),("QE16",16,True)):
        x,w=rule(o,seg if split else None)
        f,ids=sample(b,el,x,A*Q)
        c=coeff(x,w,f)
        if rel(c,np.array(report["results"][label]["coefficients"]))>1e-12:raise ValueError("offline coefficient replay")
        if split and ids!=[e for _,_,e in seg for _ in range(o)]:raise ValueError("wrong owner")
        file=f"qg_expected_{label}.dat";np.savetxt(out/file,np.c_[x,w,f],fmt="%.17e");names.append(file)
        expect["rules"][label]={"raw":c.tolist(),"next_committed":(.99*committed+.01*c).tolist(),
                              "points":len(x),"force":wall(c)[2]}
    (out/"qg_expected.json").write_text(json.dumps(expect,indent=2))
    (out/"QG_READY").write_text("QG frozen-state live coefficient verification; no CFD\n")
    names+=["QG_READY","qg_expected.json","CANDIDATE_N13_QE8.usr","CANDIDATE_N13_QE8.diff"]
    (out/"QG_INPUT_SHA256.txt").write_text("".join(f"{sha(out/n)}  {n}\n" for n in sorted(names)))
    subprocess.run(["bash","-n",str(out/"set.slurm")],check=True)
    print("READY",out)

def analyze_g(out):
    target=out/"qg_audit.json"
    if target.exists():raise FileExistsError(target)
    meta=read_table(out/"QG_COMPLETE",6)
    if meta.shape!=(1,6) or not np.allclose(meta[0,:5],[.8,0,0,8,6400],atol=1e-9,rtol=0) or meta[0,5]>1e-14:
        raise ValueError("unexpected run metadata")
    for line in (out/"QG_INPUT_SHA256.txt").read_text().splitlines():
        digest,n=line.split(maxsplit=1)
        if sha(out/n)!=digest:raise ValueError("diagnostic input changed: "+n)
    expect=json.loads((out/"qg_expected.json").read_text())
    data={}
    for label,sf,hf in (("Q48","ne_samples.dat","ne_coeff_history.dat"),
                        ("QE8","ne_samples_qe8.dat","qg_history8.dat"),
                        ("QE16","ne_samples_qe16.dat","qg_history16.dat")):
        e=expect["rules"][label]
        d=read_table(out/sf,11);d=d[d[:,1].argsort()]
        c=read_table(out/hf,8);c=c[c[:,1].argsort()]
        x=read_table(out/f"qg_expected_{label}.dat",5)
        if d.shape!=(e["points"],11) or not np.array_equal(d[:,1],np.arange(1,e["points"]+1)):
            raise ValueError("unexpected sample coverage: "+label)
        if c.shape!=(3,8) or not np.array_equal(c[:,1],[1,2,3]):raise ValueError("unexpected coefficient coverage")
        if np.any(d[:,0]!=0) or np.any(c[:,0]!=0) or max(abs(d[:,2]-.8))>1e-9 or max(abs(c[:,2]-.8))>1e-9:
            raise ValueError("wrong phase")
        if max(abs(c[:,3]-expect["beta"]))>1e-14:raise ValueError("beta changed")
        err={"nodes_weights_max_abs":float(np.max(abs(d[:,3:5]-x[:,:2]))),
             "native_samples_max_abs":float(np.max(abs(d[:,8:11]-x[:,2:]))),
             "raw_relative":rel(c[:,4:6],np.array(e["raw"])),
             "committed_relative":rel(c[:,6:8],np.array(e["next_committed"])),
             "independent_replay_relative":rel(c[:,4:6],coeff(d[:,3],d[:,4],d[:,8:11]))}
        ok=err["nodes_weights_max_abs"]<=1e-13 and err["native_samples_max_abs"]<=1e-10 and all(err[k]<=1e-10 for k in ("raw_relative","committed_relative","independent_replay_relative"))
        data[label]={"errors":err,"pass":bool(ok),"raw":c[:,4:6].tolist(),"committed":c[:,6:8].tolist(),"raw_force":wall(c[:,4:6])[2]}
    ok=all(d["pass"] for d in data.values())
    result={"metadata":meta[0].tolist(),"rules":data,"live_update_pass":ok,
        "candidate_source_sha256":sha(out/"CANDIDATE_N13_QE8.usr"),
        "can_start_short_run_design":ok,"ready_for_production":False,
        "note":"No cage feedback, pressure projection or time advancement tested. Candidate must be integrated into verified N13 core and restart protocol before coupled runs."}
    target.write_text(json.dumps(result,indent=2,allow_nan=False))
    print(json.dumps(result,indent=2))
    return 0 if ok else 2

def main():
    p=argparse.ArgumentParser()
    p.add_argument("action",choices=["prepare","analyze","selftest"])
    p.add_argument("--source",type=Path,default=Path("NATIVE_QUADRATURE_8F_V2"))
    p.add_argument("--n13",type=Path,default=Path("NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P"))
    p.add_argument("--out",type=Path,default=Path("NATIVE_QUADRATURE_8G"))
    a=p.parse_args()
    if a.action=="prepare":prepare_g(a.source,a.n13,a.out)
    elif a.action=="analyze":return analyze_g(a.out)
    else:
        print(json.dumps(test(),indent=2))
    return 0

if __name__=="__main__":raise SystemExit(main())
