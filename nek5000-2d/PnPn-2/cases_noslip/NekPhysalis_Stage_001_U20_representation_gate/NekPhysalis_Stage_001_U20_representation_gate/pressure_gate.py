#!/usr/bin/env python3
"""Frozen exterior Lamb pressure best approximation, Q(P-2), not CFD."""
from local_gate import *
def main():
    rows=[]
    for P in DEGREES:
        k=P-2; x,w=leggauss(k+1); inv=np.linalg.inv(legvander(x,k)); acc={}
        for side in [-1,0]:
            N=max(26,P+7); z,r,w=quad(side,N); A=mat(z,r,side,k,inv,inv); f=lamb(z,r)[:,2]
            zt,rt,wt=quad(side,N+13); At=mat(zt,rt,side,k,inv,inv); ref=lamb(zt,rt)[:,2]
            zi,ri,wi=quad(side,max(18,P+3),False); Ai=mat(zi,ri,side,k,inv,inv)
            m,wm=leggauss(384);m=(m+1)/2 if side==0 else (m-1)/2;wm=wm/2; sw=np.sqrt(1-m*m);Aw=mat(m,sw,side,k,inv,inv); wall=lamb(m,sw)[:,2]
            for lam in [0,1e-6,1e-3]:
                B=A*np.sqrt(w[:,None]);b=f*np.sqrt(w)
                if lam: B=np.vstack([B,np.sqrt(lam*wi[:,None])*Ai]);b=np.r_[b,np.zeros(len(wi))]
                v=lstsq(B,b,cond=1e-12,lapack_driver='gelsd')[0]; e=At@v-ref;ew=Aw@v-wall; iv=Ai@v
                q=acc.setdefault(lam,np.zeros(12));q += [wt.sum(),wt@e,wt@(e*e),wt@ref,wt@(ref*ref),wm.sum(),wm@ew,wm@(ew*ew),wm@wall,wm@(wall*wall),wi@(iv*iv),wi.sum()]
        for lam,q in acc.items():
            rows.append(dict(P=P,pressure_degree=k,interior_penalty=lam,outer_gf_relative_L2=np.sqrt(max(0,q[2]-q[1]**2/q[0])/max(1e-30,q[4]-q[3]**2/q[0])),surface_gf_relative_L2=np.sqrt(max(0,q[7]-q[6]**2/q[5])/max(1e-30,q[9]-q[8]**2/q[5])),interior_pressure_RMS=np.sqrt(q[10]/q[11])))
    with open('local_results/pressure_representation.csv','w') as f:
        c=csv.DictWriter(f,fieldnames=rows[0].keys());c.writeheader();c.writerows(rows)
if __name__=='__main__':main()
