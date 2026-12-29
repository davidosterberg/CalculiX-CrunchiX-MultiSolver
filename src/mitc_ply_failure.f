!
!     failure criteria for the plies of native shells. To add one:
!     1) give it the next number in ply_criterion and its names in
!        ply_mode_name and ply_criterion_name
!     2) call it in ply_failure; the ratio is homogeneous in its stress
!        or strain argument, not necessarily in a nonlinear applied load.
!        A criterion which does not separate fibre and inter-fibre
!        failure returns the same ratio in uff and uiff
!     3) read its parameters in failstresss.f (up to two besides the
!        strengths)
!     *EL PRINT, *EL VTU and the restart file need no change
!
      subroutine ply_criterion(name,icrit)
!
!     number of the criterion CRITERION=name on *FAIL STRESS, 0: unknown
!
      implicit none
!
      character*(*) name
      integer icrit
!
      icrit=0
      if(name.eq.'PUCK') icrit=1
      if((name.eq.'VONMISES').or.(name.eq.'MISES')) icrit=2
      if(name.eq.'MAXSTRAIN') icrit=3
!
      return
      end
!
      subroutine ply_criterion_name(icrit,name)
      implicit none
      integer icrit
      character*12 name
      name=' '
      if(icrit.eq.1) name='PUCK'
      if(icrit.eq.2) name='VONMISES'
      if(icrit.eq.3) name='MAXSTRAIN'
      return
      end
!
      subroutine ply_mode_name(mode,name)
!
!     name of a failure mode, blank if it does not exist
!
      implicit none
!
      integer mode
      character*12 name
!
      name=' '
      if(mode.eq.11) name='PUCK_FT'
      if(mode.eq.12) name='PUCK_FC'
      if(mode.eq.13) name='PUCK_A'
      if(mode.eq.14) name='PUCK_B'
      if(mode.eq.15) name='PUCK_C'
      if(mode.eq.21) name='VON_MISES'
      if(mode.eq.31) name='MAX_E1_T'
      if(mode.eq.32) name='MAX_E1_C'
      if(mode.eq.33) name='MAX_E2_T'
      if(mode.eq.34) name='MAX_E2_C'
      if(mode.eq.35) name='MAX_G12'
      if(mode.eq.36) name='MAX_G13'
      if(mode.eq.37) name='MAX_G23'
!
      return
      end
!
      subroutine ply_failure(icrit,s,x,uff,uiff,mode)
!
!     utilization ratio of a ply for the fibres and between the fibres
!
!     s(5): stresses s11,s22,s12,s13,s23 in material axes
!           or e11,e22,g12,g13,g23 for MAXSTRAIN (engineering shear)
!     x(7): Puck strengths/parameters, x(1)=Von Mises allowable,
!           or MAXSTRAIN limits E1t,E1c,E2t,E2c,G12[,G13,G23]
!     mode: 10*icrit+mode of the criterion, unique for all criteria
!
      implicit none
!
      integer icrit,mode
!
      real*8 s(5),x(7),uff,uiff
!
      uff=-1.d0
      uiff=-1.d0
      mode=0
      if(icrit.eq.1) call puck_utilization(s,x,uff,uiff,mode)
      if(icrit.eq.2) call mises_utilization(s,x(1),uff,uiff,mode)
      if(icrit.eq.3) call maxstrain_utilization(s,x,uff,uiff,mode)
      mode=10*icrit+mode
!
      return
      end
!
      subroutine mises_utilization(s,allowable,uff,uiff,mode)
!
!     Shell plane stress (s33=0), including both transverse shears.
!     Normalize before squaring to avoid overflow for large stresses.
!     There are no fibre/inter-fibre modes: both compatibility components
!     contain the same utilization ratio, as required by ply_failure.
!
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      integer mode
      real*8 s(5),allowable,uff,uiff,scale,q(5)
      if(.not.all(ieee_is_finite(s))) then
        uff=-1.d0
        uiff=-1.d0
        mode=0
        return
      endif
      mode=1
      scale=maxval(dabs(s))
      uff=0.d0
      if(scale.gt.0.d0) then
        q=s/scale
        uff=(scale/allowable)*dsqrt(0.5d0*((q(1)-q(2))**2+
     &       q(1)**2+q(2)**2)+3.d0*sum(q(3:5)**2))
      endif
      uiff=uff
      return
      end
!
      subroutine maxstrain_utilization(e,x,uff,uiff,mode)
!
!     Five in-plane limits: E1t,E1c,E2t,E2c,G12. Optional positive
!     G13,G23 limits extend the criterion to transverse engineering shear.
!     Zero in both optional slots selects the in-plane-only criterion.
!
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
      integer mode,matrixmode,j
      real*8 e(5),x(7),uff,uiff,value
      uff=-1.d0
      uiff=-1.d0
      mode=0
      if(.not.all(ieee_is_finite(e(1:3)))) return
      if((x(6).gt.0.d0).and.(.not.ieee_is_finite(e(4)))) return
      if((x(7).gt.0.d0).and.(.not.ieee_is_finite(e(5)))) return
      if(e(1).ge.0.d0) then
        uff=e(1)/x(1)
        mode=1
      else
        uff=-e(1)/x(2)
        mode=2
      endif
      if(e(2).ge.0.d0) then
        uiff=e(2)/x(3)
        matrixmode=3
      else
        uiff=-e(2)/x(4)
        matrixmode=4
      endif
      do j=3,5
        if(x(j+2).le.0.d0) cycle
        value=dabs(e(j))/x(j+2)
        if(value.gt.uiff) then
          uiff=value
          matrixmode=j+2
        endif
      enddo
      if(uiff.gt.uff) mode=matrixmode
      return
      end
!
      subroutine mitc_ply_utilization(stxe,emee,st,ep,co,konl,
     &     nope,nlayer,mi,
     &     ielmat,ielorien,norien,orab,elcon,ncmat_,ntmat_,ur)
      implicit none
      integer konl(*),nope,nlayer,mi(*),ielmat(*),ielorien(*),norien,
     &     ncmat_,ntmat_
      real*8 stxe(6,*),emee(6,*),st(6,*),ep(6,*),co(3,*),orab(7,*),
     &     elcon(0:ncmat_,ntmat_,*),ur(4,*)
      call mitc_ply_utilization_for(stxe,emee,st,ep,co,konl,nope,
     &     nlayer,mi,ielmat,ielorien,norien,orab,elcon,ncmat_,ntmat_,
     &     0,ur)
      return
      end
!
      subroutine mitc_ply_utilization_for(stxe,emee,st,ep,co,konl,
     &     nope,nlayer,mi,ielmat,ielorien,norien,orab,elcon,
     &     ncmat_,ntmat_,want,ur)
!
!     WANT=0: envelope over independent material criteria; WANT>0:
!     only that criterion. Each criterion first maximizes over section
!     points at the bottom and the top of the ply.
!     ur(1,l) ratio, ur(2,l) fibre, ur(3,l) inter-fibre, ur(4,l) mode of
!     ur(1,l). The components come from the governing criterion, not a
!     mixture of criteria. Exact ties select the lowest criterion id.
!     ur=-1 without an applicable *FAIL STRESS criterion.
!
!     stxe: section points of the element; st: layers of a composite
!     element (mitc_layer_output)
!
      implicit none
!
      integer konl(*),nope,nlayer,mi(*),ielmat(*),ielorien(*),norien,
     &     ncmat_,ntmat_,l,ip,iside,iorien,m,mode,icrit,want,slot
!
      real*8 stxe(6,*),emee(6,*),st(6,*),ep(6,*),co(3,*),orab(7,*),
     &     elcon(0:ncmat_,ntmat_,*),ur(4,*),a(3,3),fr(6),t(6),tl(6),
     &     s(5),x(7),uff,uiff,current(4)
!
      do l=1,nlayer
        ur(1:4,l)=-1.d0
        if(ncmat_.lt.17) cycle
        do slot=17,ncmat_,8
        icrit=nint(elcon(slot,1,ielmat(l)))
        if(icrit.le.0) exit
        if((want.gt.0).and.(icrit.ne.want)) cycle
        x=elcon(slot-7:slot-1,1,ielmat(l))
        current=-1.d0
        iorien=0
        if(norien.gt.0) iorien=max(0,ielorien(l))
        do ip=1,nope
          fr=stxe(:,3*nope+ip)
!         Strains use reference material axes, not the current Cauchy
!         stress frame. E is the existing recovered strain measure.
          if(icrit.eq.3) fr=emee(:,3*nope+ip)
          call mitc_output_axes(nope,co,konl,iorien,orab,fr,a)
          do iside=1,2
            m=2*(ip-1)+iside
            if(nlayer.gt.1) then
              t=st(:,2*nope*(l-1)+m)
            else
              t=stxe(:,m)
            endif
            if(icrit.eq.3) then
              if(nlayer.gt.1) then
                t=ep(:,2*nope*(l-1)+m)
              else
                t=emee(:,m)
              endif
            endif
            call mitc_rotate_tensor(t,a,tl)
            s=(/tl(1),tl(2),tl(4),tl(5),tl(6)/)
            if(icrit.eq.3) s(3:5)=2.d0*s(3:5)
            call ply_failure(icrit,s,x,uff,uiff,mode)
            current(2)=max(current(2),uff)
            current(3)=max(current(3),uiff)
            if(max(uff,uiff).gt.current(1)) then
              current(1)=max(uff,uiff)
              current(4)=dble(mode)
            endif
          enddo
        enddo
        if(current(1).lt.0.d0) cycle
        if((current(1).gt.ur(1,l)).or.
     &     ((current(1).eq.ur(1,l)).and.
     &      (icrit.lt.nint(ur(4,l))/10))) ur(:,l)=current
        enddo
      enddo
!
      return
      end
