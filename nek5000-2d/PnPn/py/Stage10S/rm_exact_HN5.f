c     R continuum manufactured field ONLY. No discrete RHS.
      subroutine qm_eval(xq,yq,uq,vq,pq,fxq,fyq)
      implicit none
      real xq,yq,uq,vq,pq,fxq,fyq
      real z,r,t,a,nu,k,uz,ur,vz,vr,lu,lv
      real f(0:3,0:3),p(0:3,0:3),vd(0:3),pd(0:3)
      real vtab(4,5),ptab(2,5),hv(0:4,5),hp(0:5,5)
      real ve(4),pe(2),b(0:3),bi(0:3)
      real h,rm_fall,rm_choose,rm_rad,rm_ch
      integer n,i,j,l,m,ex
      parameter(a=0.005d0,nu=0.0001d0)
      data vtab /
     $ -1.67399699995866569d-01,
     $ 2.57018826138540435d+00,
     $ -3.43678314208843982d+00,
     $ 1.03399458069890215d+00,
     $ 1.52819834336902327d-01,
     $ -5.62415224813503700d-01,
     $ 8.71168641854601189d-01,
     $ -4.61573251377999705d-01,
     $ -4.14179520091105466d-02,
     $ 8.11087143589418191d-02,
     $ -9.74997162152988900d-02,
     $ 5.78089538654676105d-02,
     $ -8.75436024311385098d-04,
     $ 3.02565804418899499d-03,
     $ -8.80056306513785774d-03,
     $ 6.65034104526024839d-03,
     $ 1.73674358496666821d-03,
     $ -2.58795856826875932d-03,
     $ 2.94493882319483199d-03,
     $ -2.09372383989273958d-03/
      data ptab /
     $ -6.69598799983466136d-02,
     $ -1.37471325683537565d-01,
     $ 1.28368660842997945d-01,
     $ 2.09080474045104270d-01,
     $ -5.96418508931191790d-02,
     $ -5.84998297291793173d-02,
     $ -1.92595925348504750d-03,
     $ -9.85663063295440060d-03,
     $ 5.41863998509600504d-03,
     $ 5.30088988175069636d-03/
      data hv /
     $ 1.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 3.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ -1.50000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 7.50000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ -7.50000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 1.75000000000000000d+01,
     $ 0.00000000000000000d+00,
     $ 1.87500000000000000d+00,
     $ 0.00000000000000000d+00,
     $ -2.62500000000000000d+01,
     $ 0.00000000000000000d+00,
     $ 3.93750000000000000d+01/
      data hp /
     $ 0.00000000000000000d+00,
     $ 1.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ -5.00000000000000000d-01,
     $ 0.00000000000000000d+00,
     $ 1.50000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ -1.50000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 2.50000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 3.75000000000000000d-01,
     $ 0.00000000000000000d+00,
     $ -3.75000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 4.37500000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 1.87500000000000000d+00,
     $ 0.00000000000000000d+00,
     $ -8.75000000000000000d+00,
     $ 0.00000000000000000d+00,
     $ 7.87500000000000000d+00/

      z=xq/a
      r=yq/a
      t=z*z+r*r
      if (t.ge.2.d0**2) then
         uq=1.d0
         vq=0.d0
         pq=0.d0
         fxq=0.d0
         fyq=0.d0
         return
      endif
      f=0.d0
      p=0.d0
      do j=0,3
         b(j)=rm_ch(t,j,real(1.45d0**2),real(2.d0**2))
         bi(j)=0.d0
         if (j.eq.0) bi(j)=1.d0
         f(0,j)=-0.5d0*b(j)
      enddo
      f(0,0)=f(0,0)+0.5d0
      do n=1,5
         ve(1)=1.d0
         ve(2)=0.d0
         ve(3)=0.5d0-n
         ve(4)=-0.5d0-n
         pe(1)=0.d0
         pe(2)=-0.5d0-n
         do j=0,3
            vd(j)=rm_rad(t,j,3,4,ve,vtab(1,n),b,bi)
         enddo
         do j=0,1
            pd(j)=rm_rad(t,j,2,2,pe,ptab(1,n),b,bi)
         enddo
         do i=0,3
         do j=0,3-i
         do l=i,n-1
            h=hv(l,n)
            if (abs(h).lt.1.d-14) cycle
            ex=(n-1-l)/2
            do m=0,min(j,ex)
               f(i,j)=f(i,j)+h*rm_fall(real(l),i)*z**(l-i)
     $          *rm_choose(j,m)*rm_fall(real(ex),m)
     $          *t**(ex-m)*vd(j-m)
            enddo
         enddo
         enddo
         enddo
         do i=0,1
         do j=0,1-i
         do l=i,n
            h=hp(l,n)
            if (abs(h).lt.1.d-14) cycle
            ex=(n-l)/2
            do m=0,min(j,ex)
               p(i,j)=p(i,j)+h*rm_fall(real(l),i)*z**(l-i)
     $          *rm_choose(j,m)*rm_fall(real(ex),m)
     $          *t**(ex-m)*pd(j-m)
            enddo
         enddo
         enddo
         enddo
      enddo
      uq=2*f(0,0)+2*r*r*f(0,1)
      k=f(1,0)+2*z*f(0,1)
      vq=-r*k
      pq=p(0,0)
      uz=2*k+2*r*r*(f(1,1)+2*z*f(0,2))
      ur=8*r*f(0,1)+4*r**3*f(0,2)
      vz=-r*(f(2,0)+2*f(0,1)+4*z*f(1,1)+4*z*z*f(0,2))
      vr=-k-2*r*r*(f(1,1)+2*z*f(0,2))
      lu=2*(f(2,0)+4*z*f(1,1)+2*f(0,1)+4*z*z*f(0,2))
     $ +2*r*r*(f(2,1)+4*z*f(1,2)+2*f(0,2)+4*z*z*f(0,3))
     $ +16*f(0,1)+32*r*r*f(0,2)+8*r**4*f(0,3)
      lv=-r*(f(3,0)+6*z*f(2,1)+6*f(1,1)
     $ +12*z*z*f(1,2)+12*z*f(0,2)+8*z**3*f(0,3)
     $ +8*(f(1,1)+2*z*f(0,2))
     $ +4*r*r*(f(1,2)+2*z*f(0,3)))
      fxq=(uq*uz+vq*ur+p(1,0)+2*z*p(0,1))/a
     $       -nu*lu/a**2
      fyq=(uq*vz+vq*vr+2*r*p(0,1))/a-nu*lv/a**2
      return
      end

      real function rm_fall(x,k)
      implicit none
      real x
      integer k,i
      rm_fall=1.d0
      do i=0,k-1
         rm_fall=rm_fall*(x-i)
      enddo
      end

      real function rm_choose(n,k)
      implicit none
      integer n,k,i
      rm_choose=1.d0
      do i=1,k
         rm_choose=rm_choose*real(n-i+1)/real(i)
      enddo
      end

      real function rm_fact(n)
      implicit none
      integer n,i
      rm_fact=1.d0
      do i=1,n
         rm_fact=rm_fact*i
      enddo
      end

      real function rm_ch(t,k,t0,t1)
      implicit none
      real t,t0,t1,x,rm_fall,a(0:7)
      integer k,i
      data a/1.d0,0.d0,0.d0,0.d0,-35.d0,84.d0,
     $       -70.d0,20.d0/
      rm_ch=0.d0
      if (t.le.t0) then
         if (k.eq.0) rm_ch=1.d0
      elseif (t.lt.t1) then
         x=(t-t0)/(t1-t0)
         do i=k,7
            rm_ch=rm_ch+a(i)*rm_fall(real(i),k)*x**(i-k)
         enddo
         rm_ch=rm_ch/(t1-t0)**k
      endif
      end

      real function rm_rad(t,k,deg,nt,ex,v,b,bi)
      implicit none
      integer k,deg,nt,i,j,l,m
      real t,ex(nt),v(nt),b(0:3),bi(0:3),rad(0:3)
      real rm_fall,rm_choose,rm_fact
      rad=0.d0
      do j=0,k
         do i=1,nt
            if (t.le.1.d0) then
               do l=j,deg
                  rad(j)=rad(j)+v(i)*rm_fall(ex(i),l)
     $               *(t-1.d0)**(l-j)/rm_fact(l-j)
               enddo
            else
               rad(j)=rad(j)+v(i)*rm_fall(ex(i),j)
     $              *t**(ex(i)-j)
            endif
         enddo
      enddo
      rm_rad=0.d0
      do j=0,k
      do l=0,k-j
         m=k-j-l
         rm_rad=rm_rad+rm_choose(k,j)*rm_choose(k-j,l)
     $           *b(j)*bi(l)*rad(m)
      enddo
      enddo
      end
