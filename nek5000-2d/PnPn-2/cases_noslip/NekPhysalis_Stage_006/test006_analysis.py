from pathlib import Path
import tempfile,json,numpy as np
from local006 import setup,core_pressure
from analyze006 import analyze,trace
for P in [3,8,24]:
 d=setup(P);co=np.array([-215.,292.,224.,-61.,-84.,10.]);rc=d['rc'];mu=.02;dt=.01;g=.03;A=.005;ms=[];ps=[]
 # manufactured u=(z,r); native M2 update exactly p_old+lift/scale.
 for ph in [0,1,2]:
  for e,ids in enumerate(d['I']):
   for k,ii in enumerate(ids):
    j,i=divmod(k,P+1);z,r=d['z'][ii],d['r'][ii];u=np.array([z,r]);inside,cage=d['inside'][ii],d['cage'][ii];ms.append([1,ph,e+1,i+1,j+1,int(inside),int(cage),dt,A*z,A*r,*u,*u,1,1,1,*([0]*8)])
   for k in range((P-1)**2):
    idx=e*(P-1)**2+k;j,i=divmod(k,P-1);z,r=d['pz'][idx],d['pr'][idx];inside,cage=d['pins'][idx],d['pcage'][idx];target=float(core_pressure(np.array([z]),np.array([r]),co,rc,2)[0]);prev=.1;delta=target-g-prev if inside else 0;val=prev+delta if ph==2 else prev;ps.append([1,ph,e+1,i+1,j+1,int(inside),int(cage),dt,A*z,A*r,val,target if cage else 0,1,delta*dt if ph==2 else 0])
 a=np.array(ms);r,v,n,t,w=trace(a[a[:,1]==2],P,co,'stage002');assert abs(r['Un_actual_RMS']-1)<1e-12 and r['Ut_actual_RMS']<1e-12
 with tempfile.TemporaryDirectory() as td:
  c=Path(td);(c/'CASE_META.json').write_text(json.dumps(dict(P=P,map='extension',numSteps=1)));np.savetxt(c/'stage006_m1_rank00000000.dat',a);np.savetxt(c/'stage006_m2_rank00000000.dat',ps);np.savetxt(c/'stage006_coeff_used.dat',[[1,dt,*co]]);np.savetxt(c/'stage006_pressure_lift.dat',[[1,1,int(d['pcage'].sum()),int(d['deep'].sum()),dt,dt,g,rc,1,1,0]]);res=analyze(c);p=res['last_pressure'];assert max(p['deep_actual_target_max'],p['deep_lift_identity_max'],p['cage_actual_target_max'],p['cage_lift_identity_max'])<1e-12
 print('P',P,'manufactured trace & pressure closure PASS')
