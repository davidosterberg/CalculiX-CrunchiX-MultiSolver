!
!     failure criteria for the plies of native shells. To add one:
!     1) give it the next number in ply_criterion and its names in
!        ply_mode_name
!     2) call it in ply_failure; the ratio must be proportional to the
!        stress. A criterion which does not separate fibre and inter-fibre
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
!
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
!
      return
      end
!
      subroutine ply_failure(icrit,s,x,uff,uiff,mode)
!
!     utilization ratio of a ply for the fibres and between the fibres
!
!     s(5): stresses s11,s22,s12,s13,s23 in material axes
!     x(7): Puck strengths/parameters, or x(1)=Von Mises allowable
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
      subroutine mitc_ply_utilization(stxe,st,co,konl,nope,nlayer,mi,
     &     ielmat,ielorien,norien,orab,elcon,ncmat_,ntmat_,ur)
!
!     utilization ratios of the plies of one element, the largest of the
!     section points at the bottom and the top of the ply:
!     ur(1,l) ratio, ur(2,l) fibre, ur(3,l) inter-fibre, ur(4,l) mode of
!     ur(1,l), see ply_failure. ur=-1 without *FAIL STRESS
!
!     stxe: section points of the element; st: layers of a composite
!     element (mitc_layer_output)
!
      implicit none
!
      integer konl(*),nope,nlayer,mi(*),ielmat(*),ielorien(*),norien,
     &     ncmat_,ntmat_,l,ip,iside,iorien,m,mode,icrit
!
      real*8 stxe(6,*),st(6,*),co(3,*),orab(7,*),
     &     elcon(0:ncmat_,ntmat_,*),ur(4,*),a(3,3),fr(6),t(6),tl(6),
     &     s(5),x(7),uff,uiff
!
      do l=1,nlayer
        ur(1:4,l)=-1.d0
        if(ncmat_.lt.17) cycle
        icrit=nint(elcon(17,1,ielmat(l)))
        if(icrit.le.0) cycle
        x=elcon(10:16,1,ielmat(l))
        iorien=0
        if(norien.gt.0) iorien=max(0,ielorien(l))
        do ip=1,nope
          fr=stxe(:,3*nope+ip)
          call mitc_output_axes(nope,co,konl,iorien,orab,fr,a)
          do iside=1,2
            m=2*(ip-1)+iside
            if(nlayer.gt.1) then
              t=st(:,2*nope*(l-1)+m)
            else
              t=stxe(:,m)
            endif
            call mitc_rotate_tensor(t,a,tl)
            s=(/tl(1),tl(2),tl(4),tl(5),tl(6)/)
            call ply_failure(icrit,s,x,uff,uiff,mode)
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
