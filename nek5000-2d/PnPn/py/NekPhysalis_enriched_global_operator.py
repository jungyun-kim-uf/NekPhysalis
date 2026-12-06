#!/usr/bin/env python3
"""Stage 2C-7B: global enriched action audit, NOT a time-stepping solver.
Requires previous native bridge and enrichment scripts beside this file.
No original case files are modified. Run with 8 MPI ranks on ccmt.
"""
import argparse, json, re, shutil, subprocess, tarfile
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss, legvander, Legendre
from scipy.special import roots_jacobi
import NekPhysalis_enriched_native_bridge as bridge

A=.005
IDS=(71,72,73,74,231,232,233,234)
def matrices(nodes,n,enriched):
    lo=nodes.min(0); hi=nodes.max(0)
    if np.max(abs(hi-lo-1))>1e-8: raise ValueError("not unit affine element")
    gx,gw=leggauss(n); zl,rl=lo;zh,rh=hi
    cuts=[zl,zh]
    if enriched:
        for rad in (1.,1.05,1.8):
            for r in (rl,rh):
                if r<=rad:
                    for z in (-np.sqrt(rad*rad-r*r),np.sqrt(rad*rad-r*r)):
                        if zl<z<zh:cuts.append(z)
    pts=[];ws=[]
    for l,h in zip(sorted(set(cuts))[:-1],sorted(set(cuts))[1:]):
        for z,w in zip((l+h)/2+(h-l)/2*gx,gw*(h-l)/2):
            r0=max(rl,np.sqrt(max(0,1-z*z))) if enriched else rl
            if r0>=rh:continue
            rb=[r0,rh]
            if enriched:
                for rad in (1.05,1.8):
                    rr=np.sqrt(max(0,rad*rad-z*z))
                    if r0<rr<rh:rb.append(rr)
            rb.sort()
            for l2,h2 in zip(rb[:-1],rb[1:]):
                r=(h2+l2)/2+(h2-l2)/2*gx
                pts.extend(np.column_stack([np.full(n,z),r]))
                ws.extend(w*gw*(h2-l2)/2*r) # per radian; physical scales below
    x=np.asarray(pts); w=np.asarray(ws)
    ref=2*(x-lo)-1
    xn=2*(nodes[:7,0]-zl)-1; yn=2*(nodes[::7,1]-rl)-1
    def b(t,nodes):
        iv=np.linalg.inv(legvander(nodes,len(nodes)-1))
        return legvander(t,len(nodes)-1)@iv,2*np.column_stack([Legendre.basis(i).deriv()(t) for i in range(len(nodes))])@iv
    X,Xz=b(ref[:,0],xn);Y,Yr=b(ref[:,1],yn)
    prod=lambda a,b:np.einsum('ni,nj->nij',a,b).reshape(len(x),-1)
    B=prod(Y,X); Z=prod(Y,Xz); R=prod(Yr,X)
    if enriched:
        s=np.linalg.norm(x,axis=1);g=s*s-1;t=np.clip((s-1.05)/.75,0,1)
        sw=t**3*(10-15*t+6*t*t); ds=30*t*t*(1-t)**2/.75
        fac=(1-sw)*g+sw; df=2*s*(1-sw)+ds*(1-g)
        Z=fac[:,None]*Z+(df*x[:,0]/s)[:,None]*B
        R=fac[:,None]*R+(df*x[:,1]/s)[:,None]*B
        B=fac[:,None]*B
    px=leggauss(5)[0]; py=roots_jacobi(5,0,1)[0] if abs(rl)<1e-8 else px
    P=prod(b(ref[:,1],py)[0],b(ref[:,0],px)[0])
    coords=np.array([(zl+(i+1)/2,rl+(j+1)/2) for j in py for i in px])
    gram=lambda x,y:x.T@(w[:,None]*y)
    m=gram(B,B)*A**3
    k=(gram(Z,Z)+gram(R,R))*A
    # Axis radial DOFs are essential zero. Their individual 1/R
    # energy is not integrable; only form the admissible radial block.
    active=nodes[:,1]>1e-10
    kr=np.zeros_like(k)
    br=B[:,active]/x[:,1,None]
    kr[np.ix_(active,active)]=k[np.ix_(active,active)]+gram(br,br)*A
    D=np.column_stack([gram(P,Z),gram(P,R+B/x[:,1,None])])*A**2
    # Physical units, integral per radian, native pressure nodal basis.
    # Laplacian weak form, not 2 epsilon:epsilon.
    return coords,m,k,kr,D,float(w.sum()*A**3)

def write_blocks(root,order):
    meta={}
    for eid in IDS:
        with (root/f'EB_{eid:06d}.dat').open() as f:
            f.readline();nodes=np.array([[float(x) for x in f.readline().split()] for _ in range(49)])
        std=matrices(nodes,order,False); enr=matrices(nodes,order,True)
        # verify nodal pressure basis against previous modal block after conversion
        with (root/f'EB_{eid:06d}.dat').open() as f:
            f.readline();[f.readline() for _ in range(49+98+98)]
            dm=np.array([[float(x) for x in f.readline().split()] for _ in range(98)]).T
        q=2*(std[0]-nodes.min(0))-1
        T=np.einsum('ni,nj->nij',legvander(q[:,1],4),legvander(q[:,0],4)).reshape(25,25)
        dc=np.linalg.solve(T.T,dm)*A**2/(2*np.pi)
        err=np.max(abs(dc-enr[4]))
        if err>1e-10*max(1e-8,np.max(abs(enr[4]))): raise ValueError(f'modal conversion mismatch {eid}: {err}')
        z,r=nodes.T;v=np.r_[1+.13*z+.07*r*r,.2*r+.03*z*r]
        z,r=std[0].T;p=.3+.17*z-.08*r*r
        ref={}
        for label,block in [('std',std),('enr',enr)]:
            _,m,k,kr,d,vol=block
            ref[label]=dict(m=np.r_[m@v[:49],m@v[49:]].tolist(),k=np.r_[k@v[:49],kr@v[49:]].tolist(),g=(d.T@p).tolist(),d=(d@v).tolist(),vol=vol,
                mass_eigenvalues=np.linalg.eigvalsh(m).tolist(),radial_stiffness_eigenvalues=np.linalg.eigvalsh(kr).tolist())
        with (root/f'GO_{eid:06d}.dat').open('w') as f:
            f.write(f'{eid}\n')
            np.savetxt(f,nodes,fmt='%.17e')
            np.savetxt(f,std[0],fmt='%.17e')
            for block in (std,enr):
                for mat in block[1:5]:np.savetxt(f,mat.T,fmt='%.17e')
        meta[str(eid)]=dict(nodes=nodes.tolist(),pressure_nodes=std[0].tolist(),modal_conversion_max=float(err),**ref)
    (root/'global_expected.json').write_text(json.dumps(dict(elements=meta,order=order,measure='R dz dR; physical units; no 2pi',viscosity_form='vector Laplacian',ranks=8),indent=2))

FORTRAN=r"""
      subroutine userchk
      include 'SIZE'
      include 'TOTAL'
      integer go_n,go_np,go_e,go_i,go_j,go_l,go_id,go_c
      integer go_ids(8),go_count,go_total,go_b,go_ios
      integer go_rankcount,go_ix,go_iy
      real go_u(lx1*ly1*lz1,lelv,3)
      real go_u2(lx1*ly1*lz1,lelv,3)
      real go_b2(lx1*ly1*lz1,lelv,4)
      real go_p(lx2*ly2*lz2,lelv)
      real go_w(lx1*ly1*lz1,lelv)
      real go_h1(lx1*ly1*lz1,lelv)
      real go_h2(lx1*ly1*lz1,lelv)
      real go_a(lx1*ly1*lz1,lelv,6)
      real go_base(lx1*ly1*lz1,lelv,6)
      real go_delta(lx1*ly1*lz1,lelv,6)
      real go_div(lx2*ly2*lz2,lelv)
      real go_d0(lx2*ly2*lz2,lelv)
      real go_m(49,49),go_k(49,49),go_kr(49,49)
      real go_d(25,98),go_v(98),go_q(25),go_x(2,49)
      real go_xp(2,25),go_mv(98),go_kv(98),go_g(98)
      real go_v2(98),go_m2(98),go_k2(98)
      real go_dv(25),go_geom,go_norm,go_scale,go_err
      real go_z,go_r,go_adj0,go_adj1,go_energy,go_asm
      real go_tmp,go_mvol,go_adscale,go_sym,go_symscale
      real go_lhs,go_rhs,go_energy2
      character*80 go_fn
      logical go_done
      save go_done,go_u,go_p,go_h1,go_h2,go_a,go_base
      save go_delta,go_div,go_d0,go_w,go_u2,go_b2
      data go_done /.false./
      data go_ids /71,72,73,74,231,232,233,234/
      if (go_done) return
      go_done=.true.
      if (lx1.ne.7.or.ly1.ne.7.or.lz1.ne.1.or.lx2.ne.5
     $    .or.ly2.ne.5.or..not.ifaxis.or.ifsplit.or.ifstrs)
     $    call exitt
      if (abs(time-0.8d0).gt.1.d-9) call exitt
      go_n=49*nelv
      go_np=25*nelv
      call rzero(go_u(1,1,3),go_n)
      call rzero(go_u2(1,1,3),go_n)
      call rzero(go_h2,go_n)
      call cfill(go_h1,1.d0,go_n)
      do go_e=1,nelv
      do go_i=1,49
         go_z=xm1(mod(go_i-1,7)+1,(go_i-1)/7+1,1,go_e)
     $        /0.005d0
         go_r=ym1(mod(go_i-1,7)+1,(go_i-1)/7+1,1,go_e)
     $        /0.005d0
         go_u(go_i,go_e,1)=1.d0+0.13d0*go_z+0.07d0*go_r**2
         go_u(go_i,go_e,2)=0.2d0*go_r+0.03d0*go_z*go_r
         go_u2(go_i,go_e,1)=0.4d0-0.02d0*go_z+0.01d0*go_r**2
         go_u2(go_i,go_e,2)=-0.1d0*go_r+0.005d0*go_z*go_r
         go_b2(go_i,go_e,1)=bm1(mod(go_i-1,7)+1,
     $      (go_i-1)/7+1,1,go_e)*go_u2(go_i,go_e,1)
         go_b2(go_i,go_e,2)=bm1(mod(go_i-1,7)+1,
     $      (go_i-1)/7+1,1,go_e)*go_u2(go_i,go_e,2)
         go_a(go_i,go_e,1)=bm1(mod(go_i-1,7)+1,(go_i-1)/7+1,1,go_e)
     $                     *go_u(go_i,go_e,1)
         go_a(go_i,go_e,2)=bm1(mod(go_i-1,7)+1,(go_i-1)/7+1,1,go_e)
     $                     *go_u(go_i,go_e,2)
      enddo
      do go_i=1,25
         go_z=xm2(mod(go_i-1,5)+1,(go_i-1)/5+1,1,go_e)/0.005d0
         go_r=ym2(mod(go_i-1,5)+1,(go_i-1)/5+1,1,go_e)/0.005d0
         go_p(go_i,go_e)=0.3d0+0.17d0*go_z-0.08d0*go_r**2
      enddo
      enddo
c     Native local actions, before masking and gather-scatter.
      call ophx(go_a(1,1,3),go_a(1,1,4),go_w,
     $     go_u(1,1,1),go_u(1,1,2),go_u(1,1,3),
     $     go_h1,go_h2)
      call ophx(go_b2(1,1,3),go_b2(1,1,4),go_w,
     $     go_u2(1,1,1),go_u2(1,1,2),go_u2(1,1,3),
     $     go_h1,go_h2)
      call opdiv(go_div,go_u(1,1,1),go_u(1,1,2),go_u(1,1,3))
      call opgradt(go_a(1,1,5),go_a(1,1,6),go_w,go_p)
      do go_c=1,6
         call copy(go_base(1,1,go_c),go_a(1,1,go_c),go_n)
         call rzero(go_delta(1,1,go_c),go_n)
      enddo
      call copy(go_d0,go_div,go_np)
      go_count=0
      go_geom=0.d0
      write(go_fn,'("go_local_r",i5.5,".dat")') nid
      open(981,file=go_fn,status='replace')
      write(go_fn,'("go_pressure_r",i5.5,".dat")') nid
      open(982,file=go_fn,status='replace')
      do go_e=1,nelv
         go_id=lglel(go_e)
         if (.not.any(go_ids.eq.go_id)) cycle
         go_count=go_count+1
         write(go_fn,'("GO_",i6.6,".dat")') go_id
         open(983,file=go_fn,status='old',iostat=go_ios)
         if (go_ios.ne.0) call exitt
         read(983,*) go_l
         if (go_l.ne.go_id) call exitt
         do go_i=1,49
            read(983,*) go_x(:,go_i)
            go_ix=mod(go_i-1,7)+1
            go_iy=(go_i-1)/7+1
            go_z=xm1(go_ix,go_iy,1,go_e)/0.005d0
            go_r=ym1(go_ix,go_iy,1,go_e)/0.005d0
            go_geom=max(go_geom,abs(go_x(1,go_i)-go_z),
     $                          abs(go_x(2,go_i)-go_r))
            go_v(go_i)=go_u(go_i,go_e,1)
            go_v(go_i+49)=go_u(go_i,go_e,2)
            go_v2(go_i)=go_u2(go_i,go_e,1)
            go_v2(go_i+49)=go_u2(go_i,go_e,2)
         enddo
         do go_i=1,25
            read(983,*) go_xp(:,go_i)
            go_ix=mod(go_i-1,5)+1
            go_iy=(go_i-1)/5+1
            go_z=xm2(go_ix,go_iy,1,go_e)/0.005d0
            go_r=ym2(go_ix,go_iy,1,go_e)/0.005d0
            go_geom=max(go_geom,abs(go_xp(1,go_i)-go_z),
     $                          abs(go_xp(2,go_i)-go_r))
            go_q(go_i)=go_p(go_i,go_e)
         enddo
         go_mvol=0.d0
         do go_i=1,49
            go_mvol=go_mvol+bm1(mod(go_i-1,7)+1,(go_i-1)/7+1,1,go_e)
         enddo
         do go_b=1,2
            do go_i=1,49
               read(983,*) go_m(:,go_i)
            enddo
            do go_i=1,49
               read(983,*) go_k(:,go_i)
            enddo
            do go_i=1,49
               read(983,*) go_kr(:,go_i)
            enddo
            do go_i=1,98
               read(983,*) go_d(:,go_i)
            enddo
            go_mv(1:49)=matmul(go_m,go_v(1:49))
            go_mv(50:98)=matmul(go_m,go_v(50:98))
            go_kv(1:49)=matmul(go_k,go_v(1:49))
            go_kv(50:98)=matmul(go_kr,go_v(50:98))
            go_m2(1:49)=matmul(go_m,go_v2(1:49))
            go_m2(50:98)=matmul(go_m,go_v2(50:98))
            go_k2(1:49)=matmul(go_k,go_v2(1:49))
            go_k2(50:98)=matmul(go_kr,go_v2(50:98))
            go_g=matmul(transpose(go_d),go_q)
            go_dv=matmul(go_d,go_v)
            do go_i=1,49
               write(981,'(3I8,13ES26.16)') go_id,go_b,go_i,
     $          go_mvol,(go_base(go_i,go_e,go_c),go_c=1,6),
     $          go_mv(go_i),go_mv(go_i+49),
     $          go_kv(go_i),go_kv(go_i+49),
     $          go_g(go_i),go_g(go_i+49)
               if (go_b.eq.2) then
                  go_b2(go_i,go_e,1)=go_m2(go_i)
                  go_b2(go_i,go_e,2)=go_m2(go_i+49)
                  go_b2(go_i,go_e,3)=go_k2(go_i)
                  go_b2(go_i,go_e,4)=go_k2(go_i+49)
                  go_a(go_i,go_e,1)=go_mv(go_i)
                  go_a(go_i,go_e,2)=go_mv(go_i+49)
                  go_a(go_i,go_e,3)=go_kv(go_i)
                  go_a(go_i,go_e,4)=go_kv(go_i+49)
                  go_a(go_i,go_e,5)=go_g(go_i)
                  go_a(go_i,go_e,6)=go_g(go_i+49)
               endif
            enddo
            do go_i=1,25
               write(982,'(3I8,2ES26.16)') go_id,go_b,go_i,
     $             go_d0(go_i,go_e),go_dv(go_i)
               if (go_b.eq.2) go_div(go_i,go_e)=go_dv(go_i)
            enddo
         enddo
         close(983)
      enddo
      close(981)
      close(982)
      go_total=iglsum(go_count,1)
      go_geom=glmax(go_geom,1)
      if (go_total.ne.8.or.go_geom.gt.1.d-8) call exitt
c     All ranks contribute standard exterior actions. Replace, not add.
c     Check adjoint before assembly on independent element copies.
      go_adj0=0.d0
      go_adj1=0.d0
      go_energy=0.d0
      go_energy2=0.d0
      go_adscale=0.d0
      go_sym=0.d0
      go_symscale=0.d0
      do go_e=1,nelv
         go_adj0=go_adj0+dot_product(go_p(:,go_e),go_d0(:,go_e))
         go_adj1=go_adj1+dot_product(go_p(:,go_e),go_div(:,go_e))
         go_adscale=go_adscale+sum(abs(go_p(:,go_e)*
     $                                     go_div(:,go_e)))
         do go_i=1,49
            go_adscale=go_adscale+
     $         abs(go_u(go_i,go_e,1)*go_a(go_i,go_e,5))+
     $         abs(go_u(go_i,go_e,2)*go_a(go_i,go_e,6))
            go_lhs=go_u2(go_i,go_e,1)*
     $           (75000.d0*go_a(go_i,go_e,1)+
     $             0.0001d0*go_a(go_i,go_e,3))+
     $             go_u2(go_i,go_e,2)*
     $           (75000.d0*go_a(go_i,go_e,2)+
     $             0.0001d0*go_a(go_i,go_e,4))
            go_rhs=go_u(go_i,go_e,1)*
     $           (75000.d0*go_b2(go_i,go_e,1)+
     $             0.0001d0*go_b2(go_i,go_e,3))+
     $             go_u(go_i,go_e,2)*
     $           (75000.d0*go_b2(go_i,go_e,2)+
     $             0.0001d0*go_b2(go_i,go_e,4))
            go_sym=go_sym+go_lhs-go_rhs
            go_symscale=go_symscale+abs(go_lhs)+abs(go_rhs)
            go_energy2=go_energy2+go_u2(go_i,go_e,1)*
     $           (75000.d0*go_b2(go_i,go_e,1)+
     $             0.0001d0*go_b2(go_i,go_e,3))+
     $             go_u2(go_i,go_e,2)*
     $           (75000.d0*go_b2(go_i,go_e,2)+
     $             0.0001d0*go_b2(go_i,go_e,4))
            go_adj0=go_adj0-go_u(go_i,go_e,1)*go_base(go_i,go_e,5)
     $                     -go_u(go_i,go_e,2)*go_base(go_i,go_e,6)
            go_adj1=go_adj1-go_u(go_i,go_e,1)*go_a(go_i,go_e,5)
     $                     -go_u(go_i,go_e,2)*go_a(go_i,go_e,6)
            go_energy=go_energy+go_u(go_i,go_e,1)*
     $           (75000.d0*go_a(go_i,go_e,1)+
     $             0.0001d0*go_a(go_i,go_e,3))
     $           +go_u(go_i,go_e,2)*
     $           (75000.d0*go_a(go_i,go_e,2)+
     $             0.0001d0*go_a(go_i,go_e,4))
            do go_c=1,6
               go_delta(go_i,go_e,go_c)=go_a(go_i,go_e,go_c)
     $                                 -go_base(go_i,go_e,go_c)
            enddo
         enddo
      enddo
      go_adj0=glsum(go_adj0,1)
      go_adj1=glsum(go_adj1,1)
      go_energy=glsum(go_energy,1)
      go_energy2=glsum(go_energy2,1)
      go_adscale=glsum(go_adscale,1)
      go_sym=glsum(go_sym,1)
      go_symscale=glsum(go_symscale,1)
      go_asm=0.d0
      go_scale=0.d0
      do go_c=1,6
         call dssum(go_a(1,1,go_c),lx1,ly1,lz1)
         call dssum(go_base(1,1,go_c),lx1,ly1,lz1)
         call dssum(go_delta(1,1,go_c),lx1,ly1,lz1)
         do go_e=1,nelv
         do go_i=1,49
            go_tmp=go_a(go_i,go_e,go_c)-go_base(go_i,go_e,go_c)
     $             -go_delta(go_i,go_e,go_c)
            go_asm=max(go_asm,abs(go_tmp))
            go_scale=max(go_scale,abs(go_a(go_i,go_e,go_c)))
         enddo
         enddo
      enddo
      go_asm=glmax(go_asm,1)
      go_scale=glmax(go_scale,1)
c     Record nonzero assembled deltas INCLUDING exterior copies.
      write(go_fn,'("go_assembled_r",i5.5,".dat")') nid
      open(984,file=go_fn,status='replace')
      do go_e=1,nelv
      do go_i=1,49
         if (maxval(abs(go_delta(go_i,go_e,:))).gt.0.d0) then
            write(984,'(2I8,8ES26.16)') lglel(go_e),go_i,
     $        xm1(mod(go_i-1,7)+1,(go_i-1)/7+1,1,go_e)/0.005d0,
     $        ym1(mod(go_i-1,7)+1,(go_i-1)/7+1,1,go_e)/0.005d0,
     $        (go_delta(go_i,go_e,go_c),go_c=1,6)
         endif
      enddo
      enddo
      close(984)
      if (nid.eq.0) then
         open(985,file='GO_COMPLETE',status='replace')
         write(985,*) time,go_total,go_geom,go_adj0,go_adj1,
     $                go_energy,go_asm,go_scale,go_adscale,
     $                go_sym,go_symscale,go_energy2
         close(985)
      endif
      return
      end
"""
def prepare(args):
    # Reuse audited snapshot preparation, then replace only diagnostic userchk.
    bridge.prepare(args)
    root=args.out
    usr=(root/'set.usr').read_text()
    if not usr.endswith(bridge.FORTRAN):raise ValueError("bridge suffix mismatch")
    (root/'set.usr').write_text(usr[:-len(bridge.FORTRAN)]+FORTRAN)
    write_blocks(root,args.order)
    from NekPhysalis_original_lamb_enrichment_study import Field,native_arrays
    f=Field(root/'audit_snapshot.fld')
    xy,_,_=native_arrays(f,A)
    expected_path=root/'global_expected.json'
    meta=json.loads(expected_path.read_text())
    keys={tuple(np.round(x,9)) for e in meta['elements'].values() for x in e['nodes']}
    copies={}
    for e in np.flatnonzero(np.all(f.hi/A>=np.array([-2,0])-1e-8,axis=1)&np.all(f.lo/A<=np.array([2,2])+1e-8,axis=1)):
        for i,x in enumerate(xy[e].reshape(49,2)/A,1):
            key=tuple(np.round(x,9))
            if key in keys:copies[f'{int(e)+1}:{i}']=list(key)
    meta['expected_copies']=copies
    expected_path.write_text(json.dumps(meta,indent=2))
    size=(root/'SIZE').read_text()
    size,n=re.subn(r'(?i)(parameter\s*\(\s*lpmin\s*=\s*)16(\s*\))',r'\g<1>8\2',size)
    if n!=1:raise ValueError("SIZE lpmin anchor")
    if not re.search(r'(?i)lelt\s*=\s*lelg/lpmin\s*\+\s*8',size):raise ValueError("verify local capacity manually")
    (root/'SIZE').write_text(size)
    sl=(root/'set.slurm').read_text()
    sl=sl.replace('#SBATCH --nodes=1','#SBATCH --partition=ccmt\n#SBATCH --nodes=1')
    sl=sl.replace('--ntasks=16','--ntasks=8').replace('--ntasks-per-node=16','--ntasks-per-node=8')
    sl=sl.replace('lpmin=16','lpmin=8').replace('lpmin not 16','lpmin not 8')
    sl=sl.replace('-n 16 ./nek5000','-n 8 ./nek5000').replace('-np 16 ./nek5000','-np 8 ./nek5000')
    sl=sl.replace('EB_COMPLETE','GO_COMPLETE').replace('EB_INPUT_SHA256.txt','GO_INPUT_SHA256.txt')
    sl=sl.replace('EB: native operator bridge','GO: global operator audit')
    if re.search(r'(?:-n|-np|--ntasks=|--ntasks-per-node=)\s*16\b',sl):raise ValueError("stale MPI count")
    (root/'set.slurm').write_text(sl)
    files=[root/'set.usr',root/'set.par',root/'SIZE',root/'audit_snapshot.fld',*sorted(root.glob('GO_*.dat'))]
    (root/'GO_INPUT_SHA256.txt').write_text(''.join(f'{bridge.sha(f)}  {f.name}\n' for f in files))
    subprocess.run(['bash','-n',str(root/'set.slurm')],check=True)

def analyze(args):
    root=args.out; meta=json.loads((root/'global_expected.json').read_text());ref=meta['elements']
    def read(kind,cols):
        paths=sorted(root.glob(f'go_{kind}_r*.dat'))
        if len(paths)!=8:raise ValueError(f'{kind}: expected 8 rank files, found {len(paths)}')
        rows=[line.split() for p in paths for line in p.read_text().splitlines() if line.strip()]
        a=np.array(rows,float)
        if a.ndim!=2 or a.shape[1]!=cols or not np.isfinite(a).all():raise ValueError(kind)
        return a
    l=read('local',16);p=read('pressure',5);asm=read('assembled',10)
    if len(l)!=784 or len(p)!=400 or len(set(map(tuple,l[:,:3])))!=784 or len(set(map(tuple,p[:,:3])))!=400:raise ValueError('incomplete patch')
    complete=np.loadtxt(root/'GO_COMPLETE')
    if complete.size!=12 or not np.isfinite(complete).all() or abs(complete[0]-.8)>1e-9 or complete[1]!=8 or complete[2]>1e-8:raise ValueError("bad completion marker")
    # Native quadrature vs independently integrated identity limit.
    # Normalization separately tested via native volume, not fitted to action.
    report={'scope':'global action only; no time stepping, no masks or inverses','elements':{},'completion':complete.tolist()}
    delta={}; actionerr=0.; identitymax=0.
    for eid,r in ref.items():
        a=l[l[:,0]==int(eid)]; b=p[p[:,0]==int(eid)]
        out={}
        for mode,label in [(1,'std'),(2,'enr')]:
            aa=a[a[:,1]==mode];aa=aa[np.argsort(aa[:,2])]
            bb=b[b[:,1]==mode];bb=bb[np.argsort(bb[:,2])]
            ex=np.column_stack([np.array(r[label][key]).reshape(2,49).T for key in ('m','k','g')])
            calc=aa[:,10:16]
            # cols: id mode i volume native6 candidate6
            err=float(np.max(abs(calc-ex)/np.maximum(np.max(abs(ex),axis=0),1e-30)))
            derr=float(np.max(abs(bb[:,4]-r[label]['d']))/max(np.max(np.abs(r[label]['d'])),1e-30))
            actionerr=max(actionerr,err,derr)
            if mode==1:
                ident=np.max(abs(aa[:,4:10]-calc),axis=0)/np.maximum(np.max(abs(calc),axis=0),1e-30)
                di=float(np.max(abs(bb[:,3]-bb[:,4]))/max(np.max(abs(bb[:,4])),1e-30))
                raw_ident=ident.copy()
                active=np.asarray(r['nodes'])[:,1]>1e-10
                ident[3]=np.max(abs(aa[active,7]-calc[active,3]))/max(np.max(abs(calc[active,3])),1e-30)
                identitymax=max(identitymax,float(max(ident)),di)
                out.update(identity_relative_by_component=ident.tolist(),identity_raw_relative=raw_ident.tolist(),identity_div_relative=di,native_volume_ratio=float(aa[0,3]/r['std']['vol']))
            else:
                for xy,d in zip(r['nodes'],calc-aa[:,4:10]):
                    key=tuple(np.round(xy,9));delta[key]=delta.get(key,np.zeros(6))+d
        out['modal_conversion_max']=r['modal_conversion_max']
        out['enriched_mass_eigenvalues']=r['enr']['mass_eigenvalues']
        report['elements'][eid]=out
    aerr=0.;seen=set();seen_copies=set();outside=0
    for row in asm:
        key=tuple(np.round(row[2:4],9));seen.add(key)
        copy_id=f'{int(row[0])}:{int(row[1])}'
        if copy_id in seen_copies:raise ValueError(f'duplicate copy {copy_id}')
        seen_copies.add(copy_id)
        if copy_id not in meta['expected_copies'] or tuple(meta['expected_copies'][copy_id])!=key:raise ValueError(f'unexpected element copy {copy_id}')
        if key not in delta:raise ValueError(f'unexpected delta {key}')
        aerr=max(aerr,float(np.max(abs(row[4:]-delta[key]))))
        outside+=int(int(row[0]) not in IDS)
    missing=[k for k,v in delta.items() if k not in seen and np.max(abs(v))>1e-14]
    missing_copies=[k for k,v in meta['expected_copies'].items() if k not in seen_copies and np.max(abs(delta[tuple(v)]))>1e-14]
    rankkeys={}
    for i in range(8):
        for line in (root/f'go_assembled_r{i:05d}.dat').read_text().splitlines():
            if line.strip():
                row=line.split();key=tuple(np.round([float(row[2]),float(row[3])],9))
                rankkeys.setdefault(key,set()).add(i)
    report['cross_rank_nonzero_delta_nodes']=sum(len(v)>1 for v in rankkeys.values())
    report['missing_expected_copies']=missing_copies
    owner={str(i):sum(1 for line in (root/f'go_local_r{i:05d}.dat').read_text().splitlines() if line.strip())//98 for i in range(8)}
    report.update(action_relative_max=actionerr,identity_relative_max=identitymax,assembled_delta_abs_max=aerr,missing_delta_nodes=len(missing),exterior_copies=outside,patch_ownership=owner)
    report['action_pass']=bool(actionerr<1e-9 and aerr<1e-10 and not missing and not missing_copies and complete[6]<1e-10*max(1.,complete[7]))
    report['normalization_pass']=bool(max(abs(r['native_volume_ratio']-1) for r in report['elements'].values())<1e-10)
    report['identity_pass']=bool(identitymax<1e-8 and report['normalization_pass'])
    report['global_adjoint_abs']=[float(complete[3]),float(complete[4])]
    report['global_adjoint_relative']=float(abs(complete[4])/max(complete[8],1e-30))
    report['global_helmholtz_symmetry_relative']=float(abs(complete[9])/max(complete[10],1e-30))
    report['positive_energy_two_probes']=bool(complete[5]>0 and complete[11]>0)
    report['action_pass']=bool(report['action_pass'] and report['global_adjoint_relative']<1e-9 and report['global_helmholtz_symmetry_relative']<1e-9 and report['positive_energy_two_probes'])
    report['ready_for_solver']=False # identity/BC/preconditioner/lifting still need validation
    (root/'global_audit.json').write_text(json.dumps(report,indent=2))
    print(json.dumps({k:v for k,v in report.items() if k!='elements'},indent=2))
    if not report['action_pass']:raise SystemExit(2)

def collect(args):
    root=args.out;out=root.parent/(root.name+'_RESULTS.tar.gz')
    with tarfile.open(out,'w:gz') as t:
        for p in root.iterdir():
            if p.is_file() and (p.name.startswith(('go_','GO_','slurm_','global_')) or p.name in ('set.usr','set.par','set.slurm','SIZE','source_hashes.json')):
                t.add(p,arcname=str(Path(root.name)/p.name))
    print(out)
if __name__=='__main__':
    ap=argparse.ArgumentParser(description=__doc__)
    ap.add_argument('command',choices=['prepare','analyze','collect'])
    ap.add_argument('--case',type=Path,default=Path('NATIVE_EXTRACTION_FULL_RUNS/N13_NATIVE_V_NATIVE_P'))
    ap.add_argument('--out',type=Path,default=Path('ENRICHED_GLOBAL_OPERATOR'))
    ap.add_argument('--order',type=int,default=24)
    args=ap.parse_args()
    if args.order<12:ap.error('order must be >=12')
    globals()[args.command](args)
