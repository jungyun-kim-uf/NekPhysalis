#!/usr/bin/env python3
"""Stage 2C-7a: Native MPI operator bridge; no solver replacement or time stepping."""
import argparse,json
from pathlib import Path
import numpy as np
from scipy.linalg import eigh,svd,null_space
from numpy.polynomial.legendre import leggauss,legvander,Legendre
from NekPhysalis_original_lamb_enrichment_study import Field,native_arrays,glj,coeff,lamb

def export_blocks(args):
    f=Field(args.case/'set0.f00004'); a=.005; nu=.0001
    c=coeff(args.case,40000)
    if f.step!=40000 or f.n!=7 or abs(f.time-.8)>1e-9: raise ValueError("Require N13 P6 final snapshot")
    lo=f.lo/a; hi=f.hi/a
    if np.max(abs(hi-lo-1))>1e-8: raise ValueError("Require uniform affine mesh")
    xy,uv,axis=native_arrays(f,a)
    patch=np.flatnonzero(np.linalg.norm(np.maximum(np.maximum(lo,0),-hi),axis=1)<2-1e-9)
    if len(patch)!=8: raise ValueError("Unexpected patch topology")
    keys={}; coords=[]; vals=[]; ids={}
    for e in patch:
        ids[e]=[]
        for pt,v in zip(xy[e].reshape(-1,2)/a,uv[e].reshape(-1,2)):
            k=tuple(np.round(pt,9))
            if k not in keys: keys[k]=len(coords);coords.append(pt);vals.append(v)
            elif np.max(abs(vals[keys[k]]-v))>1e-8: raise ValueError("Discontinuous snapshot")
            ids[e].append(keys[k])
        ids[e]=np.array(ids[e])
    coords=np.array(coords); vals=np.array(vals); N=len(coords); nv=2*N; npres=25*len(patch)
    fixed=np.zeros((2,N),bool)
    edge=(abs(coords[:,0])>2-1e-9)|(coords[:,1]>2-1e-9)
    fixed[:,edge]=True;fixed[1,abs(coords[:,1])<1e-9]=True
    free=np.flatnonzero(~fixed.ravel()); lock=np.flatnonzero(fixed.ravel())
    invj=np.linalg.inv(legvander(glj(7),6))
    def L(x):
        return lamb(x*a,c,a,nu,1)/np.array([1,1,nu/a])
    def switch(s):
        t=np.clip((s-1.05)/.75,0,1)
        return t**3*(10-15*t+6*t*t),30*t*t*(1-t)**2/.75
    def lift(x,localized):
        u=L(x)[:,:2]
        if not localized:return u
        z,r=x.T;s=np.hypot(z,r);b,db=switch(s)
        k=np.zeros(len(x))
        for n,(P,F) in enumerate(c,1):
            A=n*(n+3)/(2*(2*n+3))*s**(n+1)
            C=-.25*n*n*(2*n+1)/(2*n+3)*s**(-n-2)
            H=n*(n+1)*s**(n-1);K=-.5*n*n*(2*n-1)*s**(-n-2)
            pr=A/(n+3)-C/n-.25*n*s**(-n)
            fr=H/(n+1)-K/n-.5*n*(2*n+1)*s**(-n)
            k+=nu/a*(pr*P+fr*F)*np.sqrt((2*n+1)/(4*np.pi))*Legendre.basis(n).deriv()(z/s)/(n*(n+1))
        return (1-b[:,None])*u+np.column_stack([-db*r*r/s*k,db*z*r/s*k])
    def strain_l(x,localized):
        u=lift(x,localized); h=2e-5
        dz,dr=[(lift(x-2*d,localized)-8*lift(x-d,localized)+8*lift(x+d,localized)-lift(x+2*d,localized))/(12*h) for d in np.eye(2)*h]
        return np.column_stack([dz[:,0],dr[:,1],u[:,1]/x[:,1],(dr[:,0]+dz[:,1])/np.sqrt(2)]),dz[:,0]+dr[:,1]+u[:,1]/x[:,1]
    def quad(e,n):
        gx,gw=leggauss(n); zl,rl=lo[e];zh,rh=hi[e]
        breaks=[zl,zh]
        # split at sphere intersection and localization radii where feasible
        for rad in (1.,1.05,1.8):
            for r in (rl,rh):
                if r<=rad:
                    for z in (-np.sqrt(rad*rad-r*r),np.sqrt(rad*rad-r*r)):
                        if zl<z<zh:breaks.append(z)
        pts=[];ws=[]
        for l,h in zip(sorted(set(breaks))[:-1],sorted(set(breaks))[1:]):
            for z,w in zip((l+h)/2+(h-l)/2*gx,gw*(h-l)/2):
                r0=max(rl,np.sqrt(max(0,1-z*z)))
                if r0>=rh:continue
                rb=[r0,rh]
                for rad in (1.05,1.8):
                    rr=np.sqrt(max(0,rad*rad-z*z))
                    if r0<rr<rh:rb.append(rr)
                rb.sort()
                for l2,h2 in zip(rb[:-1],rb[1:]):
                    r=(h2+l2)/2+(h2-l2)/2*gx
                    pts.extend(np.column_stack([np.full(n,z),r]))
                    ws.extend(w*gw*(h2-l2)/2*2*np.pi*r)
        return np.asarray(pts),np.asarray(ws)
    def basis(e,x):
        q=2*(x-lo[e])-1
        def b(t,inv):
            v=legvander(t,6)
            dv=np.column_stack([Legendre.basis(i).deriv()(t) for i in range(7)])
            return v@inv,2*dv@inv
        X,Xz=b(q[:,0],f.inv);Y,Yr=b(q[:,1],invj if axis[e] else f.inv)
        prod=lambda a,b:np.einsum('ni,nj->nij',a,b).reshape(len(x),49)
        B=prod(Y,X);Z=prod(Y,Xz);R=prod(Yr,X)
        s=np.linalg.norm(x,axis=1); g=s*s-1; b,db=switch(s)
        fac=(1-b)*g+b
        df=2*s*(1-b)+db*(1-g)
        Z=fac[:,None]*Z+(df*x[:,0]/s)[:,None]*B
        R=fac[:,None]*R+(df*x[:,1]/s)[:,None]*B
        B=fac[:,None]*B
        P=prod5(q)
        return B,Z,R,P
    def prod5(q):
        return np.einsum('ni,nj->nij',legvander(q[:,1],4),legvander(q[:,0],4)).reshape(len(q),25)
    def arrays(e,x):
        B,Z,R,P=basis(e,x);m=len(x)
        V=np.zeros((m,2,98)); E=np.zeros((m,4,98))
        V[:,0,:49]=B;V[:,1,49:]=B
        E[:,0,:49]=Z;E[:,1,49:]=R;E[:,2,49:]=B/x[:,1,None]
        E[:,3,:49]=R/np.sqrt(2);E[:,3,49:]=Z/np.sqrt(2)
        return V,E,E[:,0]+E[:,1]+E[:,2],P


    out=args.out
    out.mkdir(parents=True,exist_ok=False)
    # Modal pressure test vectors: native pressure conversion is audited separately.
    expected={}
    accum={}
    for e in patch:
        x,w=quad(e,args.order); V,E,B,P=arrays(e,x)
        vw=V*np.sqrt(w[:,None,None]); ew=E*np.sqrt(w[:,None,None])
        M=vw.reshape(-1,98).T@vw.reshape(-1,98)
        K=2*ew.reshape(-1,98).T@ew.reshape(-1,98)
        D=P.T@(w[:,None]*B)
        W=P.T@(w[:,None]*P)
        U=lift(x,True); EL,DL=strain_l(x,True)
        PL=L(x)[:,2]*(1-switch(np.linalg.norm(x,axis=1))[0])
        lm=np.einsum('qci,qc,q->i',V,U,w)
        lk=2*np.einsum('qci,qc,q->i',E,EL,w)
        lp=B.T@(w*PL); ld=P.T@(w*DL)
        nodes=xy[e].reshape(49,2)/a
        z,r=nodes.T
        v=np.r_[1+.13*z+.07*r*r, .2*r+.03*z*r]
        q=np.cos(np.arange(1,26)*.37)
        m=M@v; k=K@v; d=D@v; g=D.T@q
        h=375*m+.02*k
        # File format: Fortran reads columns one at a time, one record per column.
        with (out/f'EB_{e+1:06d}.dat').open('w') as fp:
            fp.write(f'{e+1} 98 25\n')
            for row in nodes: fp.write(' '.join(f'{v:.17e}' for v in row)+'\n')
            for mat in (M,K,D,W):
                np.savetxt(fp,mat.T,fmt='%.17e')
            for vec in (lm,lk,lp,ld,q): np.savetxt(fp,vec[None,:],fmt='%.17e')
        for i,pt in enumerate(nodes):
            key=tuple(np.round(pt,9))
            val=np.array([m[i],m[i+49],k[i],k[i+49],g[i],g[i+49],h[i],h[i+49]])
            accum[key]=accum.get(key,np.zeros(8))+val
        expected[int(e+1)]=dict(nodes=nodes.tolist(),local=np.column_stack([m[:49],m[49:],k[:49],k[49:],g[:49],g[49:],h[:49],h[49:]]).tolist(),div=d.tolist(),adjoint=float(q@d-v@g),lift_norms=[float(np.linalg.norm(x)) for x in (lm,lk,lp,ld)])
    for e,obj in expected.items():
        obj['assembled']=[accum[tuple(np.round(pt,9))].tolist() for pt in obj['nodes']]
    (out/'expected.json').write_text(json.dumps(dict(elements=expected,order=args.order,scope='Dimensionless local block action and MPI patch-only DSS assembly. Not global NS solve. Pressure modal Q4; no rank truncation.',dt_star=.004,nu_star=.02),indent=2))
    print('Exported',len(expected),'element blocks to',out)

FORTRAN='\n      subroutine userchk\n      include \'SIZE\'\n      include \'TOTAL\'\n      integer eb_e,eb_i,eb_j,eb_k,eb_l,eb_id,eb_nv,eb_np\n      integer eb_n,eb_ios,eb_total,eb_count,eb_c\n      integer eb_ids(8)\n      logical eb_done\n      real eb_mat(98,98),eb_st(98,98),eb_d(25,98)\n      real eb_w(25,25),eb_x(2,49),eb_v(98),eb_p(25)\n      real eb_m(98),eb_kv(98),eb_g(98),eb_h(98),eb_div(25)\n      real eb_lm(98),eb_lk(98),eb_lp(98),eb_ld(25)\n      real eb_a(lx1,ly1,lz1,lelv,8)\n      real eb_err,eb_z,eb_r,eb_adj\n      character*80 eb_fn\n      save eb_done,eb_a\n      data eb_done /.false./\n      data eb_ids /71,72,73,74,231,232,233,234/\n      if (eb_done) return\n      eb_done=.true.\n      if (lx1.ne.7.or.ly1.ne.7.or.lz1.ne.1.or.\n     $    lx2.ne.5.or.ly2.ne.5.or..not.ifaxis.or.ifsplit)\n     $    call exitt\n      if (abs(time-0.8d0).gt.1.0d-9) call exitt\n      eb_n=lx1*ly1*lz1*nelv\n      do eb_c=1,8\n         call rzero(eb_a(1,1,1,1,eb_c),eb_n)\n      enddo\n      write(eb_fn,\'("eb_local_r",i5.5,".dat")\') nid\n      open(971,file=eb_fn,status=\'replace\')\n      write(eb_fn,\'("eb_pressure_r",i5.5,".dat")\') nid\n      open(972,file=eb_fn,status=\'replace\')\n      eb_count=0\n      eb_err=0.0d0\n      do eb_e=1,nelv\n         eb_id=lglel(eb_e)\n         if (.not.any(eb_ids.eq.eb_id)) cycle\n         eb_count=eb_count+1\n         write(eb_fn,\'("EB_",i6.6,".dat")\') eb_id\n         open(973,file=eb_fn,status=\'old\',iostat=eb_ios)\n         if (eb_ios.ne.0) call exitt\n         read(973,*) eb_l,eb_nv,eb_np\n         if (eb_l.ne.eb_id.or.eb_nv.ne.98.or.eb_np.ne.25)\n     $       call exitt\n         do eb_i=1,49\n            read(973,*) eb_x(:,eb_i)\n         enddo\n         do eb_i=1,98\n            read(973,*) eb_mat(:,eb_i)\n         enddo\n         do eb_i=1,98\n            read(973,*) eb_st(:,eb_i)\n         enddo\n         do eb_i=1,98\n            read(973,*) eb_d(:,eb_i)\n         enddo\n         do eb_i=1,25\n            read(973,*) eb_w(:,eb_i)\n         enddo\n         read(973,*) eb_lm\n         read(973,*) eb_lk\n         read(973,*) eb_lp\n         read(973,*) eb_ld\n         read(973,*) eb_p\n         close(973)\n         do eb_j=1,7\n         do eb_i=1,7\n            eb_l=eb_i+7*(eb_j-1)\n            eb_z=xm1(eb_i,eb_j,1,eb_e)/0.005d0\n            eb_r=ym1(eb_i,eb_j,1,eb_e)/0.005d0\n            eb_err=max(eb_err,abs(eb_z-eb_x(1,eb_l)),\n     $                        abs(eb_r-eb_x(2,eb_l)))\n            eb_v(eb_l)=1.0d0+0.13d0*eb_z+0.07d0*eb_r**2\n            eb_v(eb_l+49)=0.2d0*eb_r+0.03d0*eb_z*eb_r\n         enddo\n         enddo\n         call eb_action(eb_mat,eb_st,eb_d,eb_v,eb_p,\n     $        eb_m,eb_kv,eb_div,eb_g,eb_h)\n         eb_adj=dot_product(eb_p,eb_div)\n     $         -dot_product(eb_v,eb_g)\n         write(972,\'(I8,1x,30ES26.16)\')\n     $       eb_id,eb_adj,eb_div,sqrt(sum(eb_lm**2)),\n     $       sqrt(sum(eb_lk**2)),sqrt(sum(eb_lp**2)),\n     $       sqrt(sum(eb_ld**2))\n         do eb_j=1,7\n         do eb_i=1,7\n            eb_l=eb_i+7*(eb_j-1)\n            eb_a(eb_i,eb_j,1,eb_e,1)=eb_m(eb_l)\n            eb_a(eb_i,eb_j,1,eb_e,2)=eb_m(eb_l+49)\n            eb_a(eb_i,eb_j,1,eb_e,3)=eb_kv(eb_l)\n            eb_a(eb_i,eb_j,1,eb_e,4)=eb_kv(eb_l+49)\n            eb_a(eb_i,eb_j,1,eb_e,5)=eb_g(eb_l)\n            eb_a(eb_i,eb_j,1,eb_e,6)=eb_g(eb_l+49)\n            eb_a(eb_i,eb_j,1,eb_e,7)=eb_h(eb_l)\n            eb_a(eb_i,eb_j,1,eb_e,8)=eb_h(eb_l+49)\n            write(971,\'(2I8,1x,8ES26.16)\') eb_id,eb_l,\n     $         (eb_a(eb_i,eb_j,1,eb_e,eb_c),eb_c=1,8)\n         enddo\n         enddo\n      enddo\n      close(971)\n      close(972)\n      eb_total=iglsum(eb_count,1)\n      eb_err=glmax(eb_err,1)\n      if (eb_total.ne.8.or.eb_err.gt.1.0d-8) call exitt\nc     Actual Nek gather-scatter across MPI ranks. Patch contribution\nc     only; exterior contribution is not assembled by this experiment.\n      do eb_c=1,8\n         call dssum(eb_a(1,1,1,1,eb_c),lx1,ly1,lz1)\n      enddo\n      write(eb_fn,\'("eb_assembled_r",i5.5,".dat")\') nid\n      open(974,file=eb_fn,status=\'replace\')\n      do eb_e=1,nelv\n         eb_id=lglel(eb_e)\n         if (.not.any(eb_ids.eq.eb_id)) cycle\n         do eb_j=1,7\n         do eb_i=1,7\n            eb_l=eb_i+7*(eb_j-1)\n            write(974,\'(2I8,1x,8ES26.16)\') eb_id,eb_l,\n     $         (eb_a(eb_i,eb_j,1,eb_e,eb_c),eb_c=1,8)\n         enddo\n         enddo\n      enddo\n      close(974)\n      if (nid.eq.0) then\n         open(975,file=\'EB_COMPLETE\',status=\'replace\')\n         write(975,*) time,eb_total,eb_err\n         close(975)\n      endif\n      return\n      end\n\n      subroutine eb_action(em,ek,ed,ev,ep,emv,ekv,edv,eg,eh)\nc     Dimensionless local actions; modal pressure test basis.\nc     Not the production Nek pressure correction or viscous operator.\n      real em(98,98),ek(98,98),ed(25,98),ev(98),ep(25)\n      real emv(98),ekv(98),edv(25),eg(98),eh(98)\n      emv=matmul(em,ev)\n      ekv=matmul(ek,ev)\n      edv=matmul(ed,ev)\n      eg=matmul(transpose(ed),ep)\n      eh=375.0d0*emv+0.02d0*ekv\n      return\n      end\n'

def sha(path):
    import hashlib
    h=hashlib.sha256()
    with path.open('rb') as f:
        for b in iter(lambda:f.read(2**20),b''):h.update(b)
    return h.hexdigest()

def prepare(args):
    import shutil,subprocess
    src=args.case.resolve(); root=args.out.resolve()
    if root.exists():raise FileExistsError(root)
    for f in ('set.usr','set.par','set.slurm','SIZE','set.re2','set.ma2','makenek','set0.f00004','stage35AD_coeff8.dat','ACTIVE_CORE_BK/core/navier1.f','ACTIVE_CORE_BK/core/induct.f'):
        if not (src/f).is_file():raise FileNotFoundError(src/f)
    usr=(src/'set.usr').read_text()
    anchor='      subroutine userchk\n'
    if usr.count(anchor)!=1:raise ValueError('userchk anchor mismatch')
    usr=usr.replace(anchor,'      subroutine eb_original_userchk\n',1)+FORTRAN
    par=(src/'set.par').read_text()
    if par.count('numSteps = 40000')!=1 or 'startFrom' in par:raise ValueError('unexpected par')
    par=par.replace('numSteps = 40000','numSteps = 0').replace('[GENERAL]','[GENERAL]\nstartFrom = audit_snapshot.fld',1)
    sl=(src/'set.slurm').read_text()
    sl=sl[:sl.index('test -s es_surface_history.dat')]
    sl=sl.replace('bash ./prepare_mesh.sh','test -s set.re2 && test -s set.ma2')
    sl=sl.replace('sha256sum -c NE_INPUT_SHA256.txt || fail "source changed"','sha256sum -c EB_INPUT_SHA256.txt || fail "source changed"')
    sl=sl.replace('numSteps[[:space:]]*=[[:space:]]*40000','numSteps[[:space:]]*=[[:space:]]*0')
    sl=sl.replace('Q6D: cold start P6, 16 MPI, steps=40000, dt=2e-5','EB: native operator bridge, zero CFD steps')
    sl+='\ntest -s EB_COMPLETE || fail "bridge incomplete"\n'
    # Create a fresh independent directory only; never touch N13.
    export_blocks(args)
    for f in src.iterdir():
        if f.is_file() and (f.name in {'SIZE','STAGE12','makenek','makefile'} or f.suffix in {'.sh','.py','.box','.re2','.ma2','.map','.rea','.usr','.par','.slurm','.h','.inc','.md','.cfg','.txt'}):
            shutil.copy2(f,root/f.name)
    shutil.copytree(src/'ACTIVE_CORE_BK/core',root/'ACTIVE_CORE_BK/core')
    shutil.copy2(src/'set0.f00004',root/'audit_snapshot.fld')
    (root/'set.usr').write_text(usr);(root/'set.par').write_text(par);(root/'set.slurm').write_text(sl)
    files=[root/'set.usr',root/'set.par',root/'SIZE',root/'audit_snapshot.fld',*sorted(root.glob('EB_*.dat'))]
    (root/'EB_INPUT_SHA256.txt').write_text(''.join(f'{sha(f)}  {f.name}\n' for f in files))
    (root/'source_hashes.json').write_text(json.dumps({str(f):sha(src/f) for f in ('set.usr','set.par','set0.f00004','ACTIVE_CORE_BK/core/navier1.f','ACTIVE_CORE_BK/core/induct.f')},indent=2))
    subprocess.run(['bash','-n',str(root/'set.slurm')],check=True)
    print('READY',root)

def analyze(args):
    root=args.out
    if not (root/'EB_COMPLETE').is_file():raise ValueError('Missing EB_COMPLETE')
    ref=json.loads((root/'expected.json').read_text())['elements']
    def read(kind):
        paths=sorted(root.glob(f'eb_{kind}_r*.dat'))
        if len(paths)!=16:raise ValueError(f'{kind}: expected 16 rank files')
        rows=[line.split() for p in paths for line in p.read_text().splitlines() if line.strip()]
        a=np.array(rows,float)
        if not np.isfinite(a).all():raise ValueError('Nonfinite action')
        return a
    report={}
    for kind in ('local','assembled'):
        a=read(kind)
        if a.shape!=(392,10) or len(set(map(tuple,a[:,:2])))!=392:raise ValueError('Invalid velocity dump')
        err=[];scale=[]
        for row in a:
            v=np.array(ref[str(int(row[0]))][kind][int(row[1])-1])
            err.append(abs(row[2:]-v));scale.append(abs(v))
        err=np.max(err,axis=0);scale=np.max(scale,axis=0)
        report[kind]={'max_abs':err.tolist(),'scaled_max':(err/np.maximum(1,scale)).tolist()}
    a=read('pressure')
    if a.shape!=(8,31) or len(set(a[:,0]))!=8:raise ValueError('Invalid pressure dump')
    report['div_max']=max(float(np.max(abs(row[2:27]-np.array(ref[str(int(row[0]))]['div'])))) for row in a)
    report['adjoint_max']=float(np.max(abs(a[:,1])))
    report['lift_norm_max']=max(float(np.max(abs(row[27:]-np.array(ref[str(int(row[0]))]['lift_norms'])))) for row in a)
    report['pass']=bool(max(report['local']['scaled_max']+report['assembled']['scaled_max']+[report['div_max'],report['adjoint_max'],report['lift_norm_max']])<1e-9)
    (root/'bridge_audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps(report,indent=2))
    if not report['pass']:raise SystemExit(2)

def collect(args):
    import tarfile
    root=args.out
    archive=root.parent/(root.name+'_RESULTS.tar.gz')
    with tarfile.open(archive,'w:gz') as t:
        for p in root.iterdir():
            if p.is_file() and (p.name.startswith(('eb_','EB_','slurm_')) or p.name in ('expected.json','source_hashes.json','bridge_audit.json','set.usr','set.par','set.slurm')):
                t.add(p,arcname=str(Path(root.name)/p.name))
    print(archive)

if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['export','prepare','analyze','collect'])
    ap.add_argument('--case',type=Path,default=Path('NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P'))
    ap.add_argument('--out',type=Path,default=Path('ENRICHED_NATIVE_BRIDGE'))
    ap.add_argument('--order',type=int,default=24)
    args=ap.parse_args()
    {'export':export_blocks,'prepare':prepare,'analyze':analyze,'collect':collect}[args.command](args)
