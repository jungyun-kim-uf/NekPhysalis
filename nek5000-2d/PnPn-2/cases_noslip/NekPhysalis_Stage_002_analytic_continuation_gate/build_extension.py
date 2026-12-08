#!/usr/bin/env python3
"""Generate fixed-form linear Lamb interior transfer for jet=6,k=1.
No runtime fitting; per-mode coefficient mapping is frozen, linear and exact in
live p_n,phi_n. Source uses Nek default real kind (normally 8 bytes).
"""
from pathlib import Path
import numpy as np
from scipy.special import binom
import continuation_gate as cg
from minimum_energy_gate import coeff

def generate():
    m=6; aa=np.empty((m+2,3,2))
    for n in range(1,4):
        for j,(pc,fc) in enumerate([(1.,0.),(0.,1.)]):
            a=[sum(v*binom((i-n-1)/2,k) for i,v in cg.terms(n,pc,fc))/.02 for k in range(m+1)]
            aa[:,n-1,j]=a+[coeff(n,pc,fc,m,1)[0]/.02]
    # Fortran array order q coefficient, n, coefficient family
    body='''      subroutine np002_interior(z,r,a,nu,p8,f8,uz,ur)
c     Fixed stationary axisymmetric sphere; fictitious interior only.
c     Solenoidal regular Lamb streamfunction continuation.
c     Coefficients are linear in actual active n=1..3 Lamb modes.
      real z,r,a,nu,p8(8),f8(8),uz,ur
      real aa(8,3,2),c(8),s,x,st,q,y,dy,g,gp,fs,fd
      real us,ut,fn
      integer n,k
      save aa
      data aa /
'''
    vals=aa.flatten(order='F');body+='\n'.join('     $ '+f'{v:.17e}'.replace('e','d')+(',' if i<len(vals)-1 else ' /') for i,v in enumerate(vals))+'\n'
    body+='''      s=sqrt(z*z+r*r)/a
      q=s*s-1.0
      if (s.gt.1.0+1.0e-10) then
         uz=0.0
         ur=0.0
         return
      endif
      us=0.0
      ut=0.0
      if (s.le.1.0e-14) then
         do k=1,8
            c(k)=aa(k,1,1)*p8(1)+aa(k,1,2)*f8(1)
         enddo
         g=c(8)
         do k=7,1,-1
            g=g*q+c(k)
         enddo
         uz=2.0*(nu/a)*sqrt(3.0/(16.0*atan(1.0)))*g
         ur=0.0
         return
      endif
      x=z/(a*s)
      st=r/(a*s)
      x=max(-1.0,min(1.0,x))
      do n=1,3
         fn=float(n)
         call s35ad_y0(n,x,y,dy)
         do k=1,8
            c(k)=aa(k,n,1)*p8(n)+aa(k,n,2)*f8(n)
         enddo
         g=c(8)
         gp=0.0
         do k=7,1,-1
            gp=gp*q+g
            g=g*q+c(k)
         enddo
         fs=s**(n-1)*g
         fd=(fn+1.0)*fs+2.0*s**(n+1)*gp
         us=us+fn*(fn+1.0)*fs*y
         ut=ut+fd*dy
      enddo
      uz=(nu/a)*(us*x-ut*st)
      ur=(nu/a)*(us*st+ut*x)
      return
      end
'''
    assert max(map(len,body.splitlines()))<=72
    Path('np002_interior.f').write_text(body)
if __name__=='__main__':generate()
