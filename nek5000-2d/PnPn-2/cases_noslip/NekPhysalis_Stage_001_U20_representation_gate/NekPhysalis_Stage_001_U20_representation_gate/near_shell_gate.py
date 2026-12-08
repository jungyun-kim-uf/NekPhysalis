#!/usr/bin/env python3
"""Rigid interior feasibility in actual 1<=s/a<=q/a only.
Independent cut elements, exterior DOFs all free (optimistic relaxation).
Fits volume velocity only, never wall traces. Exact angular/radial shell split.
"""
from local_gate import *
def shell(side,N):
    x,w=leggauss(N);t0=0 if side==0 else np.pi/2
    c=np.arccos(1/1.14); edges=np.array([0,c,np.pi/4,np.pi/2-c,np.pi/2])+t0
    th=np.concatenate([(a+b)/2+(b-a)/2*x for a,b in zip(edges[:-1],edges[1:])]); wt=np.concatenate([(b-a)/2*w for a,b in zip(edges[:-1],edges[1:])]);co=np.cos(th);si=np.sin(th);hi=np.minimum(1.14,1/np.maximum(abs(co),si));s=(1+hi[:,None])/2+(hi[:,None]-1)/2*x[None,:];ww=wt[:,None]*w[None,:]*(hi[:,None]-1)/2*s*s*si[:,None]
    return (s*co[:,None]).ravel(),(s*si[:,None]).ravel(),ww.ravel()
def main():
    rows=[]
    for P in DEGREES:
        sums=np.zeros(6);maxes=np.zeros(3);conditions=[]
        for side in (-1,0):
            x=nodes(P,False);y=nodes(P,True);ix=np.linalg.inv(legvander(x,P));iy=np.linalg.inv(legvander(y,P));Z,R=np.meshgrid(side+(x+1)/2,(y+1)/2);inside=np.hypot(Z,R).ravel()<1-1e-12
            z,r,w=shell(side,max(26,P+7));A=mat(z,r,side,P,ix,iy);f=lamb(z,r)[:,:2];v=np.zeros((len(inside),2))
            for j in range(2):
                free=~inside
                if j==1:free=free & (R.ravel()>1e-13)
                B=A[:,free]*np.sqrt(w[:,None]); b=f[:,j]*np.sqrt(w); sol,res,rank,sv=lstsq(B,b,cond=1e-12,lapack_driver='gelsd');v[free,j]=sol;conditions.append(float(sv[0]/sv[-1]))
            z,r,w=shell(side,max(39,P+20));ref=lamb(z,r)[:,:2];e=mat(z,r,side,P,ix,iy)@v-ref;sums[:2]+=[errsum(e,w),errsum(ref,w)]
            z,r,w=quad(side,max(39,P+20));ref=lamb(z,r)[:,:2];e=mat(z,r,side,P,ix,iy)@v-ref;sums[2:4]+=[errsum(e,w),errsum(ref,w)]
            m,wm=leggauss(384);m=(m+1)/2 if side==0 else (m-1)/2;wm=wm/2;sw=np.sqrt(1-m*m);uw=mat(m,sw,side,P,ix,iy)@v;un=uw[:,0]*m+uw[:,1]*sw;ut=-uw[:,0]*sw+uw[:,1]*m;sums[4:]+= [wm@(un*un),wm@(ut*ut)];maxes=np.maximum(maxes,[max(abs(un)),max(abs(ut)),np.max(np.linalg.norm(v,axis=1))])
        rows.append(dict(P=P,near_rel_L2=np.sqrt(sums[0]/sums[1]),whole_cut_exterior_rel_L2=np.sqrt(sums[2]/sums[3]),Un_RMS=np.sqrt(sums[4]/2),Ut_RMS=np.sqrt(sums[5]/2),Un_sample_max=maxes[0],Ut_sample_max=maxes[1],max_nodal_speed=maxes[2],condition=max(conditions)))
    with open('local_results/near_shell_rigid_best.csv','w') as f:
        c=csv.DictWriter(f,fieldnames=rows[0].keys());c.writeheader();c.writerows(rows)
if __name__=='__main__':main()
