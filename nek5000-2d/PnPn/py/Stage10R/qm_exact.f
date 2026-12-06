c     Q manufactured verification only: steady, forced NS field.
c     Classical n=1 Lamb in 1 <= R/a <= 5.  Regular extension
c     inside; C3 radial cutoff between 5a and 6a; uniform outside.
c     All acceleration terms are continuous analytic derivatives,
c     NOT a discrete matrix times a target or BF-derived data.
      subroutine qm_eval(xq,yq,uq,vq,pq,fxq,fyq)
      implicit none
      real xq,yq,uq,vq,pq,fxq,fyq
      real zz,rr,t,s,g,g1,g2,g3,h,h1,d,v
      real ch,c1,c2,c3,e0,e1,e2,e3,ph,ph1
      real uz_z,uz_r,ur_z,ur_r,lapz,lapr,pgz,pgr,ell
      real a,nu,uu
      parameter(a=0.005d0,nu=0.0001d0,uu=1.d0)
      zz=xq/a
      rr=yq/a
      t=zz*zz+rr*rr
      if (t.le.1.d0) then
         d=t-1.d0
         g=0.375d0*d*d-0.625d0*d**3
         g1=0.75d0*d-1.875d0*d*d
         g2=0.75d0-3.75d0*d
         g3=-3.75d0
         h=-1.5d0+2.25d0*d-2.8125d0*d*d
         h1=2.25d0-5.625d0*d
      elseif (t.ge.36.d0) then
         uq=uu
         vq=0.d0
         pq=0.d0
         fxq=0.d0
         fyq=0.d0
         return
      else
         s=sqrt(t)
         e0=-1.5d0/s+0.5d0/s**3
         e1=0.75d0/s**3-0.75d0/s**5
         e2=-1.125d0/s**5+1.875d0/s**7
         e3=2.8125d0/s**7-6.5625d0/s**9
         ph=-1.5d0/s**3
         ph1=2.25d0/s**5
         ch=1.d0
         c1=0.d0
         c2=0.d0
         c3=0.d0
         if (t.gt.25.d0) then
            v=(t-25.d0)/11.d0
            ch=1.d0-(35.d0*v**4-84.d0*v**5+
     $         70.d0*v**6-20.d0*v**7)
            c1=-(140.d0*v**3-420.d0*v**4+
     $         420.d0*v**5-140.d0*v**6)/11.d0
            c2=-(420.d0*v**2-1680.d0*v**3+
     $         2100.d0*v**4-840.d0*v**5)/121.d0
            c3=-(840.d0*v-5040.d0*v**2+
     $         8400.d0*v**3-4200.d0*v**4)/1331.d0
         endif
         g=1.d0+ch*e0
         g1=c1*e0+ch*e1
         g2=c2*e0+2.d0*c1*e1+ch*e2
         g3=c3*e0+3.d0*c2*e1+3.d0*c1*e2+ch*e3
         h=ch*ph
         h1=c1*ph+ch*ph1
      endif
      uq=uu*(g+rr*rr*g1)
      vq=-uu*zz*rr*g1
c     rho=1; pressure in Pa
      pq=nu*uu/a*zz*h
      uz_z=2.d0*zz*(g1+rr*rr*g2)
      uz_r=2.d0*rr*(2.d0*g1+rr*rr*g2)
      ur_z=-rr*(g1+2.d0*zz*zz*g2)
      ur_r=-zz*(g1+2.d0*rr*rr*g2)
      ell=14.d0*g2+4.d0*t*g3
      lapz=10.d0*g1+4.d0*t*g2+rr*rr*ell
      lapr=-zz*rr*ell
      pgz=h+2.d0*zz*zz*h1
      pgr=2.d0*zz*rr*h1
      fxq=uu/a*(uq*uz_z+vq*uz_r)+
     $     nu*uu/(a*a)*(pgz-lapz)
      fyq=uu/a*(uq*ur_z+vq*ur_r)+
     $     nu*uu/(a*a)*(pgr-lapr)
      return
      end
