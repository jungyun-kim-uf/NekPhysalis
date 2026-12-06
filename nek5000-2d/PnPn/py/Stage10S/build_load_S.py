#!/usr/bin/env python3
"""Independent continuum body-load quadrature. Not a discrete MMS residual."""
import argparse,json
from pathlib import Path
import numpy as np
from numpy.polynomial.legendre import leggauss
from scipy.special import roots_jacobi
from threadpoolctl import threadpool_limits
import NekPhysalis_stage9P_all_orders as sp
from manufactured_R import fields,COEFF
from prepare_S import FINAL

def integrate(f,Q):
    x,w=leggauss(Q)
    glj=np.r_[-1.,roots_jacobi(7,1,2)[0],1.]
    ix=np.flatnonzero(np.linalg.norm(np.maximum(abs(f.center)/sp.A-.5,0),axis=1)<2.)
    loads=[];masses=[];coll=[]
    for k in ix:
        zc,rc=f.center[k]/sp.A
        yn=glj if abs(rc-.5)<1e-9 else f.x
        zl,zh=zc-.5,zc+.5;rl,rh=rc-.5,rc+.5
        cuts=[zl,zh]
        for rad in (1.,1.45,2.):
            for y in (rl,rh,0.):
                if rad>=abs(y):
                    z=np.sqrt(rad*rad-y*y)
                    cuts.extend(v for v in (-z,z) if zl+1e-12<v<zh-1e-12)
        cuts=sorted(set(cuts));zs=[];rs=[];ws=[]
        for a,b in zip(cuts[:-1],cuts[1:]):
            for z,wz in zip((a+b)/2+x*(b-a)/2,w*(b-a)/2):
                cy=[rl,rh]
                for rad in (1.,1.45,2.):
                    if abs(z)<rad:
                        y=np.sqrt(rad*rad-z*z)
                        if rl<y<rh:cy.append(y)
                cy.sort()
                for lo,hi in zip(cy[:-1],cy[1:]):
                    yy=(lo+hi)/2+x*(hi-lo)/2
                    zs.extend([z]*Q);rs.extend(yy)
                    ws.extend(wz*w*(hi-lo)/2*yy*sp.A**3)
        zs,rs,ws=map(np.array,(zs,rs,ws))
        bz=sp.weights(f.x,2*(zs-zc));by=sp.weights(yn,2*(rs-rc))
        v=fields(zs,rs,COEFF)[...,3:]
        loads.append(np.einsum('ai,aj,a,ak->ijk',bz,by,ws,v,optimize=True))
        masses.append(np.einsum('ai,aj,a->ij',bz,by,ws,optimize=True))
        nod=fields(zc+f.x[:,None]/2,rc+yn[None,:]/2,COEFF)[...,3:]
        coll.append(masses[-1][...,None]*nod)
    return f.ids[ix],f.center[ix],np.array(loads),np.array(masses),np.array(coll)

def render(ids,M,L):
    template=(Path(__file__).resolve().parent/'ss_projected_load.f').read_text()
    marker='      data ids/71,72,73,74,231,232,233,234/\n'
    i=template.index(marker)+len(marker)
    j=template.index('\n      fx=0.d0',i)
    table=np.stack([M,L[...,0],L[...,1]],axis=-1)
    out=template[:i]
    for k in range(len(ids)):
        for l,n in enumerate(('smass','sx','sy')):
            vals=table[k,:,:,l].ravel(order='F')
            out+=f"      data ({n}(i,{k+1}),i=1,81)/\n"
            out+=",\n".join("     $ "+f"{float(v):.17e}".replace('e','d') for v in vals)+"/\n"
    return out+template[j:]

def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--field',type=Path,required=True)
    p.add_argument('--out',type=Path,required=True)
    a=p.parse_args()
    sp.req(sp.sha(a.field)==FINAL,'not archived R1 final checkpoint')
    sp.req(not a.out.exists(),'output exists')
    f=sp.Field(a.field);sp.req(f.affine and f.n==9,'P8 affine mesh required')
    with threadpool_limits(limits=32):
        ids,cent,L,M,C=integrate(f,64)
        _,_,L32,_,_=integrate(f,32)
    sp.req(np.array_equal(ids,[71,72,73,74,231,232,233,234]),'unexpected support')
    a.out.mkdir()
    np.savez_compressed(a.out/'load_S.npz',ids=ids,center=cent,load=L,mass=M,nodal_load=C)
    rel=lambda u,v:float(np.linalg.norm(u-v)/np.linalg.norm(v))
    result={'split_GL32_vs_GL64_relative':rel(L32,L),'nodal_vs_integrated_load_relative':rel(C,L)}
    (a.out/'ss_projected_load.f').write_text(render(ids,M,L))
    (a.out/'load_validation.json').write_text(json.dumps(result,indent=2))
    print(result)
if __name__=='__main__':main()
