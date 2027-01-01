#!/usr/bin/env python3
"""Static validation and manufactured angular integration; no Nek executable run."""
from pathlib import Path
import json,re,subprocess,hashlib,math,csv
import numpy as np
from scipy.special import eval_legendre
root=Path(__file__).resolve().parent
rows=json.loads((root/'PREPARED.json').read_text())['cases']
assert len(rows)==36==len({r['case'] for r in rows})
assert sum(r['ranks']==32 for r in rows)==28 and sum(r['ranks']==64 for r in rows)==8
sha=lambda p:hashlib.sha256(p.read_bytes()).hexdigest()
subprocess.run(['sha256sum','-c','--quiet','SHA256SUMS.txt'],cwd=root/'CORE_NOPIN',check=True)
expected={r['case']:r for r in rows}
geo={r['case']:r for r in csv.DictReader((root/'geometry_precheck.csv').open())}
for r in rows:
    d=root/r['case'];m=json.loads((d/'CASE_META.json').read_text())
    subprocess.run(['sha256sum','-c','--quiet','INPUT_SHA256SUMS.txt'],cwd=d,check=True)
    for f in ['set.slurm','makenek','prepare_mesh.sh']:subprocess.run(['bash','-n',str(d/f)],check=True)
    n=r['P']+1;p=r['P'];q=r['q_over_a'];h=r['h_over_a'];ranks=r['ranks']
    s=(d/'SIZE').read_text(); val=lambda k:int(re.search(r'\b'+k+r'=(\d+)',s)[1])
    assert val('lx1')==n and val('lxd')==2*n and 'lx2=lx1-2' in s and val('lpmin')==ranks and val('lelg')>=r['Nel'] and m['SIZE_lelt']==val('lelg')//ranks+8
    b=(d/'set.box').read_text().splitlines();i=b.index('Box')
    assert list(map(int,b[i+1].split()))==[-r['Nx'],-r['Nr']] and b[i+4]=='v  ,O  ,A  ,v'
    assert list(map(float,b[i+2].split()))==[-10,10,1] and list(map(float,b[i+3].split()))==[0,10,1]
    assert 20/r['Nx']==10/r['Nr']==h and abs(q-(1+1.5*h/p))<1e-14
    assert float(geo[d.name]['gap_over_a'])>0
    assert m['a04_usr_sha256']==sha(d/'set.usr') and m['a04_core_manifest_sha256']==sha(root/'CORE_NOPIN/SHA256SUMS.txt')
    sl=(d/'set.slurm').read_text()
    assert all(t in sl for t in [f'--ntasks={ranks}\n',f'--ntasks-per-node={ranks}\n',f'== {ranks} ]]',f'-n {ranks} ./nek5000',f'-np {ranks} ./nek5000',f'--time={r["walltime"]}'])
    par=(d/'set.par').read_text()
    for k,v in [('dt',r['dt']),('numSteps',r['numSteps']),('writeInterval',r['writeInterval'])]:
        assert float(re.search(r'(?m)^'+k+r'\s*=\s*(\S+)',par)[1])==v
    assert abs(r['dt']*r['numSteps']-1)<1e-12
    assert r['pressure_cage']==False and r['pressure_interior_free']==r['interior_free']==(r['variation'][0]!='A')
    u=(d/'set.usr').read_text()
    assert u.count('      subroutine userchk\n')==1 and u.count('      subroutine td3_original_userchk\n')==1
    assert u.count('      s35q=1.5d0')==2
    assert abs(float(re.search(r'r_sample_over_a = (\S+)',u)[1].replace('d','e'))-q)<1e-14
    assert 'call opdiv(ad_dx,vx,vy,vz)' in u and 'bm2inv(ad_i,ad_j,1,ad_e)' in u
    assert 'td3_coeff_check' not in u and 'td3_quadrature_audit' not in u
    assert u.count('      subroutine s35ad_axisym8_update\n')==1
    if r['study']!='coarse':
        nn=r['GL']
        chunk=u.split('      subroutine td3_quad64(g,w)\n')[1].split('      end\n')[0]
        a=np.array([float(x.replace('d','e')) for x in re.findall(r'^      g\(\d+\)=(\S+)',chunk,re.M)])
        w=np.array([float(x.replace('d','e')) for x in re.findall(r'^      w\(\d+\)=(\S+)',chunk,re.M)])
        assert len(a)==len(w)==nn and (w>0).all() and (abs(a)<1).all()
        # Analytic Legendre inner products through N=4; independent of runtime checks.
        for i in range(5):
            for j in range(5):
                assert abs(np.dot(w,eval_legendre(i,a)*eval_legendre(j,a))-(2/(2*i+1) if i==j else 0))<3e-13
        # Tangential derivative inner product: Y'_theta ∝ sqrt(1-mu^2) P'_n.
        from numpy.polynomial.legendre import Legendre
        for i in range(1,5):
            for j in range(1,5):
                assert abs(np.dot(w,(1-a*a)*Legendre.basis(i).deriv()(a)*Legendre.basis(j).deriv()(a))-(2*i*(i+1)/(2*i+1) if i==j else 0))<3e-12
print('PASS: 36 unique decks, 28 x 32 MPI and 8 x 64 MPI; masks, radius formula, clearance, hashes, mesh, time, Slurm, quadrature identities.')
for script,count in [('submit_all.sh',36),('submit_coarse.sh',4),('submit_h.sh',16),('submit_p.sh',20)]:
    a=subprocess.check_output(['bash',script,'--dry-run'],cwd=root,text=True).splitlines()
    assert len(a)==count,(script,len(a))
print('PASS: dry-run launcher selection; shared P6 h025 exists only once.')
print('LIMITATION: static/analytic tests only; gfortran not installed; no build or physical trajectory run.')
