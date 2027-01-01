#!/usr/bin/env python3
"""Deck checks and independent manufactured rectangular axisymmetric divergence.
Not a native Nek5000 execution test."""
from pathlib import Path
import json,hashlib,math,re,subprocess
import numpy as np
from scipy.special import roots_jacobi, roots_legendre, eval_legendre
from numpy.polynomial.legendre import legvander,legder
from scipy.sparse import coo_matrix
root=Path(__file__).resolve().parent
rows=json.loads((root/'PREPARED.json').read_text())['cases']
assert len(rows)==7 and len({x['case'] for x in rows})==7
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
def interp(x,y,d=0):
    c=np.linalg.inv(legvander(x,len(x)-1))
    if d:c=legder(c,m=d,axis=0)
    return legvander(y,len(c)-1)@c
def rect(h,i,j):
    z=-10+i*h;Z=z+h;r=j*h;R=r+h
    return math.hypot(max(0,z,-Z),r),math.hypot(max(abs(z),abs(Z)),R)
def geometry(h,P):
    n=round(20/h);m=round(10/h)
    cage=set();inside=set();outside=set()
    for i in range(n):
        for j in range(m):
            lo,hi=rect(h,i,j)
            if lo<=1+1e-10 and hi>=1-1e-10:cage.add((i,j))
            elif hi<1-1e-10:inside.add((i,j))
            else:outside.add((i,j))
    # No free interior element shares any point with exterior.
    assert not any((i+a,j+b) in outside for i,j in inside for a in (-1,0,1) for b in (-1,0,1))
    # Construct weak divergence D on the enclosed free region for
    # independently generated tensor-product nodal spaces (axis GLJ/GJ).
    # Boundary velocity copies belonging to any cage are constrained.
    x=np.r_[-1.,roots_jacobi(P-1,1,1)[0],1.]
    xax=np.r_[-1.,roots_jacobi(P-1,1,2)[0],1.]
    px,wx=roots_legendre(P-1)
    dofs={};ii=[];jj=[];vv=[];mass=[];offset=0
    for i,j in sorted(inside):
        y=xax if j==0 else x
        py,wy=roots_jacobi(P-1,0,1) if j==0 else roots_legendre(P-1)
        zq=-10+i*h+(px+1)*h/2
        rq=j*h+(py+1)*h/2
        qmass=(np.outer(wy,wx)*h*h/4*(h/2 if j==0 else rq[:,None])).ravel()
        mass.extend(qmass)
        ix=interp(x,px);dx=interp(x,px,1)*2/h
        iy=interp(y,py);dy=interp(y,py,1)*2/h
        D=[np.kron(iy,dx),np.kron(dy+iy/rq[:,None],ix)]
        for b,eta in enumerate(y):
            for a,xi in enumerate(x):
                z=-10+i*h+(xi+1)*h/2;r=j*h+(eta+1)*h/2
                xs=[i]+([i-1] if a==0 else [i+1] if a==P else [])
                ys=[j]+([j-1] if b==0 else [j+1] if b==P else [])
                if any((k,l) in cage for k in xs for l in ys):continue
                for comp in range(2):
                    if comp==1 and abs(r)<1e-12:continue
                    key=(round(z,12),round(r,12),comp)
                    col=dofs.setdefault(key,len(dofs))
                    val=qmass*D[comp][:,b*(P+1)+a]
                    ii.extend(range(offset,offset+len(val)));jj.extend([col]*len(val));vv.extend(val)
        offset+=len(qmass)
    B=coo_matrix((vv,(ii,jj)),shape=(offset,len(dofs))).tocsr()
    null=np.linalg.norm(B.T@np.ones(offset))/max(np.linalg.norm(B.data),1e-30)
    assert null<1e-10,null
    # Test mass-scaled compatibility projection algebra, not flow.
    rng=np.random.default_rng(2);b=rng.normal(size=offset);m=np.array(mass)
    bp=b-m*b.sum()/m.sum();assert abs(bp.sum())<1e-10*max(1,np.linalg.norm(b))
    # Check rank for small systems; larger P exact constant null test only.
    rank=None
    if offset<=450:
        singular=np.linalg.svd(B.toarray(),compute_uv=False)
        rank=int(np.count_nonzero(singular>singular[0]*1e-10))
        assert rank==offset-1,(rank,offset)
    return cage,inside,null,rank,offset
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS.txt'],cwd=root/'CORE_PIN',check=True)
for a in rows:
    c=root/a['case'];h=a['h_over_a'];P=a['P'];q=a['q_over_a']
    subprocess.run(['sha256sum','-c','--quiet','INPUT_SHA256SUMS.txt'],cwd=c,check=True)
    for f in ('set.slurm','makenek','prepare_mesh.sh'):subprocess.run(['bash','-n',str(c/f)],check=True)
    s=(c/'set.usr').read_text();m=json.loads((c/'CASE_META.json').read_text())
    assert sha(c/'set.usr')==m['a04_usr_sha256']
    assert sha(root/'CORE_PIN/SHA256SUMS.txt')==m['a04_core_manifest_sha256']
    assert 'td3_quadrature_audit' not in s and 'td3_coeff_check' not in s
    assert s.count('      subroutine userchk\n')==1
    assert 'stage23_lift_on = 1' in s and 'core_d_case_id=4' in s
    assert 'call dsop(ce_m,\'MXA\',lx1,ly1,lz1)' in s
    assert 'ce_cp(:,:,1,ce_e)=1' in s
    assert 'ad_excl=ad_cp(ad_i,ad_j,1,ad_e)' in s
    cage,inside,nul,rank,npres=geometry(h,P)
    assert len(cage)==a['cage_elements'] and len(inside)==a['free_interior_elements']
    assert abs(max(rect(h,*x)[1] for x in cage)+h/(4*P)-q)<1e-14
    assert min(rect(h,*x)[0] for x in cage)>0
    rule=s.split('      subroutine case_e_quad(g,w)\n')[1].split('      end\n')[0]
    g=np.array([float(x.replace('d','e')) for x in re.findall(r'^      g\(\d+\)=(\S+)',rule,re.M)])
    w=np.array([float(x.replace('d','e')) for x in re.findall(r'^      w\(\d+\)=(\S+)',rule,re.M)])
    assert len(g)==len(w)==a['GL'] and np.all(w>0)
    for i in range(5):
        for j in range(5):
            assert abs(np.dot(w,eval_legendre(i,g)*eval_legendre(j,g))-(2/(2*i+1) if i==j else 0))<1e-12
    par=(c/'set.par').read_text()
    for k,v in [('dt',a['dt']),('numSteps',a['numSteps']),('writeInterval',a['writeInterval'])]:
        assert float(re.search(r'(?m)^'+k+r'\s*=\s*(\S+)',par)[1])==v
    assert abs(a['dt']*a['numSteps']-a['final_time'])<1e-12
    print(a['case'],f'cage={len(cage)} inner={len(inside)} q/a={q:.9f}, surrogate constant-null defect={nul:.3e}, rank={rank}/{npres}')
for script,num in [('submit_all.sh',7),('submit_h.sh',3),('submit_p.sh',5)]:
    assert len(subprocess.check_output(['bash',script,'--dry-run'],cwd=root,text=True).splitlines())==num
print('PASS: geometry, masks, surrogate null and compatibility, GL integration identities, manifest, deck and launch checks.')
print('LIMITATION: no Fortran compiler, no native Nek5000 build/run. Rank check restricted to small surrogate systems; actual flow accuracy not validated.')
