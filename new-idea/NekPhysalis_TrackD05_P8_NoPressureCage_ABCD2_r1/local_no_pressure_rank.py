#!/usr/bin/env python3
"""Independent affine SEM patch proxy, NOT native solver or CFD validation.
  4x2 elements surrounding particle; pressure P-2 GL/GJ; velocity GLL/GLJ.
  Axis radial BC applied, artificial patch exterior left free.
  Rank test of local row-restricted discrete divergence with cages.
  Exact surface membership depends on native FP64 mesh; use two conventions.
"""
import json
from pathlib import Path
import numpy as np
from scipy.special import roots_legendre, roots_jacobi
from field_tools import gll,glj,basis,quad_weights

def build(p,surface_inside=False):
    n=p+1;m=p-1;nodes={};elements=[];pgeo=[];uinside=[];pcages=[]
    def inside(v):
        s=np.linalg.norm(v,axis=-1)
        return s<1+1e-12 if surface_inside else s<1-1e-12
    def cage(s,side):
        cross=np.zeros_like(s)
        cross[:,1:] |= s[:,1:]!=s[:,:-1]
        cross[:,:-1] |= s[:,1:]!=s[:,:-1]
        cross[1:,:] |= s[1:,:]!=s[:-1,:]
        cross[:-1,:] |= s[1:,:]!=s[:-1,:]
        return cross & (s==side)
    uout=set();uin=set()
    for rz in range(2):
        for zz in range(-2,2):
            xv=gll(n);yv=glj(n) if rz==0 else gll(n)
            xp=roots_legendre(m)[0];yp=roots_jacobi(m,0,1)[0] if rz==0 else xp
            xy=np.stack(np.meshgrid(zz+(xv+1)/2,rz+(yv+1)/2),-1)
            pp=np.stack(np.meshgrid(zz+(xp+1)/2,rz+(yp+1)/2),-1)
            ids=np.array([nodes.setdefault(tuple(np.round(v,13)),len(nodes)) for v in xy.reshape(-1,2)]).reshape(n,n)
            inn=inside(xy)
            uin.update(ids[cage(inn,True)].tolist());uout.update(ids[cage(inn,False)].tolist())
            pi=inside(pp);pgeo.extend(pi.ravel());pcages.extend(cage(pi,True).ravel())
            ix=basis(xv,xp);iy=basis(yv,yp);dx=2*basis(xv,xp,1);dy=2*basis(yv,yp,1)
            zmat=np.kron(iy,dx);rmat=np.kron(dy,ix)+np.kron(iy,ix)/pp[...,1].reshape(-1,1)
            # positive pressure mass; rank is unchanged by row factors
            wx=quad_weights(xp);wy=quad_weights(yp,rz==0)
            mass=np.outer(wy,wx).reshape(-1)*(0.5 if rz==0 else pp[...,1].ravel())/4
            elements.append((ids.ravel(),mass[:,None]*zmat,mass[:,None]*rmat))
    ucoord=np.array(list(nodes));uinside=inside(ucoord)
    nu=len(nodes);np_=len(pgeo);g=np.zeros((np_,2*nu));pgeo=np.array(pgeo);pcages=np.array(pcages)
    for e,(ids,dz,dr) in enumerate(elements):
        ix=np.arange(e*m*m,(e+1)*m*m)
        g[np.ix_(ix,ids)]=dz;g[np.ix_(ix,nu+ids)]=dr
    axis=np.isclose(ucoord[:,1],0.)
    masks={}
    for case,cu in [('A',uout),('B',uout),('C',uin),('D',uin|uout)]:
        uca=np.isin(np.arange(nu),list(cu))
        ucon=uca | (uinside if case=='A' else False)
        pcon=np.zeros_like(pcages)
        assert np.any(uinside & ~uca) and np.any(pgeo & ~pcages)
        uf=~np.r_[ucon,ucon|axis];pf=~pcon
        # S=J D F M^-1 D^T J, diagonal positive M scaling omitted:
        # rank is that of D restricted to free rows and columns.
        b=g[np.ix_(pf,uf)]
        rownorm=np.linalg.norm(b,axis=1); zero=int(np.sum(rownorm<1e-13))
        scaled=b/np.maximum(rownorm,1e-300)[:,None]
        ev=np.linalg.eigvalsh(scaled@scaled.T)
        rank=int(np.sum(ev>1e-11*ev[-1]))
        # use same F in Schur and applied correction; random positive inverse mass.
        rng=np.random.default_rng(190+ord(case))
        minv=0.5+rng.random(2*nu);pvec=rng.normal(size=np_)*pf
        fdiag=uf.astype(float)
        left=(g*(fdiag*minv)[None,:])@g.T
        corr=fdiag*minv*(g.T@pvec)
        action1=pf*(left@pvec);action2=pf*(g@corr)
        err=np.linalg.norm(action1-action2)/max(np.linalg.norm(action2),1e-30)
        assert err<5e-13
        masks[case]=dict(Uin_cage_unique=int(np.sum(uca & uinside)),Uout_cage_unique=int(np.sum(uca & ~uinside)),
            Pin_cage_element_points=0,Uinside_noncage_free=int(np.sum(uinside & ~ucon)),
            Pinside_noncage_free=int(np.sum(pgeo & ~pcon)),rank=rank,pressure_free_rows=int(pf.sum()),
            rank_deficiency=int(pf.sum())-rank,zero_rows=zero,
            min_scaled_gram_eigenvalue=float(ev[0]),max_scaled_gram_eigenvalue=float(ev[-1]),schur_correction_action_relerr=float(err))
    assert masks['A']['Uout_cage_unique']==masks['B']['Uout_cage_unique']==masks['D']['Uout_cage_unique']
    assert masks['C']['Uin_cage_unique']==masks['D']['Uin_cage_unique']
    assert len(set(z['Pin_cage_element_points'] for z in masks.values()))==1
    return masks
if __name__=='__main__':
    result={f'P{p}_surface_{s}':build(p,s=='inside') for p in (8,) for s in ('outside','inside')}
    path=Path(__file__).with_name('local_no_pressure_rank_results.json')
    path.write_text(json.dumps(result,indent=2)+'\n')
    print(json.dumps(result,indent=2))
