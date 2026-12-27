      subroutine puck_utilization(s,x,uff,uiff,mode)
!
!     utilization ratio of a unidirectional ply after Puck. All ratios are
!     proportional to the stress: the ply fails if the stresses are
!     divided by the ratio.
!
!     input:
!     s(5)  stresses s11,s22,s12,s13,s23 in material axes (s33=0)
!     x(7)  strengths Xt,Xc,Yt,Yc,S (positive) and the slopes of the
!           fracture envelope p(perp,par)+ and p(perp,par)-
!
!     output:
!     uff   fibre failure |s11|/X
!     uiff  inter-fibre failure on the most critical plane parallel to the
!           fibres, including the weakening by the fibre stress
!     mode  1/2 fibre tension/compression; inter-fibre 3: A (opening
!           crack), 4: B (closed crack, plane perpendicular to the ply),
!           5: C (closed crack, inclined plane)
!
!     Puck, Schuermann, Compos. Sci. Technol. 58 (1998) 1045-1067; Puck,
!     Kopp, Knops, ibid. 62 (2002) 371-378; weakening: VDI 2014 Part 3.
!     p(perp,perp) follows from p(perp,par)- such that the plane-stress
!     modes A, B and C are recovered for s13=s23=0.
!
      implicit none
!
      integer mode,i,ibest
!
      real*8 s(5),x(7),uff,uiff,rt,rs,ra,pra,prp,prm,f(0:35),h,t,a,b,
     &     c,d,fc,fd,g,best,tbest,sn,eta,aa,sw,mw,cc,puck_plane,pi,
     &     ch,sh,co,si
!
      pi=3.14159265358979d0
      if(s(1).ge.0.d0) then
        uff=s(1)/x(1)
        mode=1
      else
        uff=-s(1)/x(2)
        mode=2
      endif
!
      rt=x(3)
      rs=x(5)
      prp=x(6)/rs
      prm=x(7)/rs
!
!     resistance of the plane to transverse shear and p(perp,perp)/ra,
!     which equals p(perp,par)-/rs
!
      if(x(7).gt.1.d-6) then
        ra=rs/(2.d0*x(7))*(dsqrt(1.d0+2.d0*x(7)*x(4)/rs)-1.d0)
      else
        ra=0.5d0*x(4)
      endif
      pra=prm
!
!     the most critical plane: 5 degree steps, then golden section to
!     about 0.1 degrees, i.e. 1.e-6 of the ratio
!
      h=pi/36.d0
      ibest=0
      ch=dcos(h)
      sh=dsin(h)
      co=0.d0
      si=-1.d0
      do i=0,35
        f(i)=puck_plane(co,si,s,rt,rs,ra,prp,prm,pra)
        if(f(i).gt.f(ibest)) ibest=i
        t=co*ch-si*sh
        si=si*ch+co*sh
        co=t
      enddo
      best=f(ibest)
      tbest=h*(ibest-18)
      if(best.gt.0.d0) then
        g=0.6180339887498949d0
        a=tbest-h
        b=tbest+h
        c=b-g*(b-a)
        d=a+g*(b-a)
        fc=puck_plane(dcos(c),dsin(c),s,rt,rs,ra,prp,prm,pra)
        fd=puck_plane(dcos(d),dsin(d),s,rt,rs,ra,prp,prm,pra)
        do i=1,9
          if(fc.gt.fd) then
            b=d
            d=c
            fd=fc
            c=b-g*(b-a)
            fc=puck_plane(dcos(c),dsin(c),s,rt,rs,ra,prp,prm,pra)
          else
            a=c
            c=d
            fc=fd
            d=a+g*(b-a)
            fd=puck_plane(dcos(d),dsin(d),s,rt,rs,ra,prp,prm,pra)
          endif
        enddo
        if(max(fc,fd).gt.best) then
          best=max(fc,fd)
          tbest=c
          if(fd.gt.fc) tbest=d
        endif
      endif
      uiff=max(best,0.d0)
!
!     single fibres break before the ply does: the inter-fibre strength
!     falls on an ellipse from 1 at 50% of the fibre strength to 0.5 at
!     the fibre strength. eta holds at failure of the scaled stress state
!
      if((uiff.gt.0.d0).and.(uff.gt.0.5d0*uiff)) then
        sw=0.5d0
        mw=0.5d0
        aa=(1.d0-sw)/dsqrt(1.d0-mw*mw)
        cc=uiff/uff
        if(cc.le.mw) then
          eta=mw
        else
          eta=cc*(aa*dsqrt(cc*cc*(aa*aa-sw*sw)+1.d0)+sw)/
     &         ((cc*aa)**2+1.d0)
        endif
        uiff=uiff/min(1.d0,eta)
      endif
!
      if(uiff.gt.uff) then
        t=tbest
        sn=s(2)*dcos(t)**2+2.d0*s(5)*dsin(t)*dcos(t)
        if(sn.ge.0.d0) then
          mode=3
        elseif(dabs(t).lt.0.05d0) then
          mode=4
        else
          mode=5
        endif
      endif
!
      return
      end
!
      real*8 function puck_plane(co,si,s,rt,rs,ra,prp,prm,pra)
!
!     stress exposure of the plane with the normal (co,si) in the 2-3 plane
!
      implicit none
!
      real*8 co,si,s(5),rt,rs,ra,prp,prm,pra,sn,tnt,tn1,q,w,p
!
      sn=s(2)*co*co+2.d0*s(5)*si*co
      tnt=-s(2)*si*co+s(5)*(co*co-si*si)
      tn1=s(4)*si+s(3)*co
      q=tnt*tnt+tn1*tn1
      w=0.d0
      if(q.gt.0.d0) w=tnt*tnt/q
      if(sn.ge.0.d0) then
        p=(pra*w+prp*(1.d0-w))*sn
        puck_plane=dsqrt((sn/rt-p)**2+(tnt/ra)**2+(tn1/rs)**2)+p
      else
        p=(pra*w+prm*(1.d0-w))*sn
        puck_plane=dsqrt((tnt/ra)**2+(tn1/rs)**2+p*p)+p
      endif
!
      return
      end
!
      subroutine mitc_ply_utilization(stxe,st,co,konl,nope,nlayer,mi,
     &     ielmat,ielorien,norien,orab,elcon,ncmat_,ntmat_,ur)
!
!     utilization ratios of the plies of one element, the largest of the
!     section points at the bottom and the top of the ply:
!     ur(1,l) ratio, ur(2,l) fibre, ur(3,l) inter-fibre, ur(4,l) mode of
!     ur(1,l), see puck_utilization. ur=-1 without *FAIL STRESS
!
!     stxe: section points of the element; st: layers of a composite
!     element (mitc_layer_output)
!
      implicit none
!
      integer konl(*),nope,nlayer,mi(*),ielmat(*),ielorien(*),norien,
     &     ncmat_,ntmat_,l,ip,iside,iorien,m,mode
!
      real*8 stxe(6,*),st(6,*),co(3,*),orab(7,*),
     &     elcon(0:ncmat_,ntmat_,*),ur(4,*),a(3,3),fr(6),t(6),tl(6),
     &     s(5),x(7),uff,uiff
!
      do l=1,nlayer
        ur(1:4,l)=-1.d0
        if(ncmat_.lt.16) cycle
        x=elcon(10:16,1,ielmat(l))
        if(x(1).le.0.d0) cycle
        iorien=0
        if(norien.gt.0) iorien=max(0,ielorien(l))
        do ip=1,nope
          fr=stxe(:,3*nope+ip)
          call mitc_output_axes(nope,co,konl,iorien,orab,fr,a)
          do iside=1,2
            m=2*(ip-1)+iside
            if(nlayer.gt.1) then
              t=st(:,6*(l-1)+m)
            else
              t=stxe(:,m)
            endif
            call mitc_rotate_tensor(t,a,tl)
            s=(/tl(1),tl(2),tl(4),tl(5),tl(6)/)
            call puck_utilization(s,x,uff,uiff,mode)
            ur(2,l)=max(ur(2,l),uff)
            ur(3,l)=max(ur(3,l),uiff)
            if(max(uff,uiff).gt.ur(1,l)) then
              ur(1,l)=max(uff,uiff)
              ur(4,l)=dble(mode)
            endif
          enddo
        enddo
      enddo
!
      return
      end
