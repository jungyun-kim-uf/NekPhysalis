c-----------------------------------------------------------------------
c     Stage9Z: regular C2 radial continuation at specified radius sc.
c     sc=1: all interior pressure targets use surface-matched C2.
c     sc=s0: original pressure cage and its exterior unchanged.
      subroutine sz_c2_pressure(xx,yy,zz,rr,aa,sc,pt)
      include 'SIZE'
      include 'TOTAL'
      real xx,yy,zz,rr,aa,sc,pt,s,x,q,fn,y,dy,b,c,coef
      real rho,mu,nu,fac
      integer n
      real s35p8(8),s35f8(8),s35pr8(8),s35fr8(8)
      common /s35ad_lamb8/ s35p8,s35f8,s35pr8,s35fr8
      pt=0.0
      if (rr.le.1.d-30) return
      s=rr/aa
      if (s.ge.sc) then
         call s35ad_axisym8_press(xx,yy,zz,rr,aa,pt)
         return
      endif
      x=s/sc
      q=x*x-1.0
      do n=1,5
         fn=float(n)
         call s35ad_y0(n,zz/rr,y,dy)
         coef=-0.5*fn*(2.0*fn-1.0)/(fn+1.0)*s35p8(n)
     $       -fn*(2.0*fn-1.0)*(2.0*fn+1.0)/(fn+1.0)
     $       *s35f8(n)
         b=-(2.0*fn+1.0)/2.0
         c=(2.0*fn+1.0)*(2.0*fn+3.0)/8.0
         fac=x**n*(1.0+b*q+c*q*q)*sc**(-n-1)
         pt=pt+(s35p8(n)*s**n+coef*fac)*y
      enddo
      rho=max(abs(param(1)),1.d-30)
      mu=abs(param(2))
      nu=mu/rho
      pt=pt*mu*nu/(aa*aa)
      return
      end
