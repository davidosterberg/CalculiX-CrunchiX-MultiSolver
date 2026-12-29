!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2015 Guido Dhondt
!
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
!     
!
!     This program is distributed in the hope that it will be useful,
!     but WITHOUT ANY WARRANTY; without even the implied warranty of 
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the 
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine failstresss(inpc,textpart,elcon,nelcon,nmat,ntmat_,
     &     ncmat_,irstrt,istep,istat,n,iline,ipol,inl,ipoinp,inp,
     &     ipoinpc,ier)
!
!     reading the *FAIL STRESS cards in the input deck: strengths of a
!     ply and the criterion for its utilization ratio
!
!     *FAIL STRESS,CRITERION=PUCK,FIBER=CARBON (or GLASS)
!     Xt,Xc,Yt,Yc,S
!     p(perp,par)+,p(perp,par)-      (optional, instead of FIBER)
!     or *FAIL STRESS,CRITERION=VONMISES followed by one allowable stress
!     or *FAIL STRESS,CRITERION=MAXSTRAIN followed by 5 or 7 strain limits
!
!     Each card appends seven parameters and a criterion id after the
!     elastic constants. The first record remains elcon(10..17,1,nmat)
!     for compatibility; later records occupy 18..25, etc. All records
!     are part of the ordinary restart material data.
!
      use, intrinsic :: ieee_arithmetic, only: ieee_is_finite
      implicit none
!
      character*1 inpc(*)
      character*132 textpart(16)
!
      integer nmat,ntmat_,ncmat_,irstrt(*),istep,istat,n,iline,ipol,inl,
     &     ipoinp(2,*),inp(3,*),ipoinpc(0:*),ier,i,key,icrit,
     &     nelcon(2,*),nlimits
!
      real*8 elcon(0:ncmat_,ntmat_,*),x(7)
!
      if((istep.gt.0).and.(irstrt(1).ge.0)) then
        write(*,*) '*ERROR reading *FAIL STRESS: *FAIL STRESS should be'
        write(*,*) '       placed before all step definitions'
        ier=1
        return
      endif
      if(nmat.eq.0) then
        write(*,*) '*ERROR reading *FAIL STRESS: *FAIL STRESS should be'
        write(*,*) '       preceded by a *MATERIAL card'
        ier=1
        return
      endif
!
!     anisotropic, plastic and creep constants use the same places
!
      if((nelcon(1,nmat).lt.0).or.(nelcon(1,nmat).gt.9)) then
        write(*,*) '*ERROR reading *FAIL STRESS: the material must be'
        write(*,*) '       linear elastic, isotropic or orthotropic'
        ier=1
        return
      endif
!
      x=0.d0
      x(6)=-1.d0
      icrit=0
      do i=2,n
        if(textpart(i)(1:10).eq.'CRITERION=') then
          call ply_criterion(textpart(i)(11:132),icrit)
        elseif((textpart(i)(1:12).eq.'FIBER=CARBON').or.
     &       (textpart(i)(1:12).eq.'FIBRE=CARBON')) then
          x(6)=0.35d0
          x(7)=0.30d0
        elseif((textpart(i)(1:11).eq.'FIBER=GLASS').or.
     &         (textpart(i)(1:11).eq.'FIBRE=GLASS')) then
          x(6)=0.30d0
          x(7)=0.25d0
        else
          write(*,*)
     &       '*WARNING reading *FAIL STRESS: parameter not recognized:'
          write(*,*) '         ',
     &         textpart(i)(1:index(textpart(i),' ')-1)
          call inputwarning(inpc,ipoinpc,iline,"*FAIL STRESS%")
        endif
      enddo
      if(icrit.eq.0) then
        write(*,*) '*ERROR reading *FAIL STRESS: CRITERION is missing'
        write(*,*) '       or unknown; available: CRITERION=PUCK,'
        write(*,*) '       CRITERION=VONMISES (or MISES)'
        write(*,*) '       or CRITERION=MAXSTRAIN'
        call inputerror(inpc,ipoinpc,iline,"*FAIL STRESS%",ier)
        return
      endif
!
      call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &     ipoinp,inp,ipoinpc)
      if(icrit.eq.3) then
        if((istat.lt.0).or.(key.eq.1).or.
     &       ((n.ne.5).and.(n.ne.7))) then
          write(*,*) '*ERROR reading *FAIL STRESS: MAXSTRAIN needs'
          write(*,*) '       five or seven strain limits on one line'
          ier=1
          return
        endif
        if(x(6).ge.0.d0) then
          write(*,*) '*ERROR reading *FAIL STRESS: FIBER/FIBRE'
          write(*,*) '       parameters do not apply to MAXSTRAIN'
          ier=1
          return
        endif
        nlimits=n
        x=0.d0
        do i=1,nlimits
          read(textpart(i)(1:20),'(f20.0)',iostat=istat) x(i)
          if(istat.ne.0) then
            call inputerror(inpc,ipoinpc,iline,"*FAIL STRESS%",ier)
            return
          endif
        enddo
        x(2)=dabs(x(2))
        x(4)=dabs(x(4))
        if((.not.all(ieee_is_finite(x(1:nlimits)))).or.
     &       (minval(x(1:nlimits)).le.0.d0)) then
          write(*,*) '*ERROR reading *FAIL STRESS: MAXSTRAIN needs'
          write(*,*) '       finite, positive strain-limit magnitudes'
          ier=1
          return
        endif
        call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &       ipoinp,inp,ipoinpc)
        if((istat.ge.0).and.(key.ne.1)) then
          write(*,*) '*ERROR reading *FAIL STRESS: MAXSTRAIN takes'
          write(*,*) '       one data line only (five or seven limits)'
          ier=1
          return
        endif
        call ply_store_criterion(elcon,ncmat_,ntmat_,nmat,
     &       icrit,x,ier)
        return
      endif
      if(icrit.eq.2) then
        if((istat.lt.0).or.(key.eq.1).or.(n.ne.1)) then
          write(*,*) '*ERROR reading *FAIL STRESS: VONMISES needs'
          write(*,*) '       exactly one positive allowable stress'
          ier=1
          return
        endif
        read(textpart(1)(1:20),'(f20.0)',iostat=istat) x(1)
        if(istat.ne.0) then
          call inputerror(inpc,ipoinpc,iline,"*FAIL STRESS%",ier)
          return
        endif
        if((.not.ieee_is_finite(x(1))).or.(x(1).le.0.d0)) then
          write(*,*) '*ERROR reading *FAIL STRESS: VONMISES needs'
          write(*,*) '       a finite, positive allowable stress'
          ier=1
          return
        endif
        if(x(6).ge.0.d0) then
          write(*,*) '*ERROR reading *FAIL STRESS: FIBER/FIBRE'
          write(*,*) '       parameters do not apply to VONMISES'
          ier=1
          return
        endif
        x(2:7)=0.d0
        call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &       ipoinp,inp,ipoinpc)
        if((istat.ge.0).and.(key.ne.1)) then
          write(*,*) '*ERROR reading *FAIL STRESS: VONMISES takes'
          write(*,*) '       one data line only (the allowable stress)'
          ier=1
          return
        endif
        call ply_store_criterion(elcon,ncmat_,ntmat_,nmat,
     &       icrit,x,ier)
        return
      endif
      if((istat.lt.0).or.(key.eq.1).or.(n.lt.5)) then
        write(*,*) '*ERROR reading *FAIL STRESS: five strengths are'
        write(*,*) '       needed: Xt, Xc, Yt, Yc, S'
        ier=1
        return
      endif
      do i=1,5
        read(textpart(i)(1:20),'(f20.0)',iostat=istat) x(i)
        if(istat.gt.0) then
          call inputerror(inpc,ipoinpc,iline,"*FAIL STRESS%",ier)
          return
        endif
      enddo
!
!     compressive strengths may be given with either sign
!
      x(2)=dabs(x(2))
      x(4)=dabs(x(4))
      if(minval(x(1:5)).le.0.d0) then
        write(*,*) '*ERROR reading *FAIL STRESS: the strengths must not'
        write(*,*) '       be zero, and Xt, Yt and S not negative'
        call inputerror(inpc,ipoinpc,iline,"*FAIL STRESS%",ier)
        return
      endif
!
      call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &     ipoinp,inp,ipoinpc)
      if((istat.ge.0).and.(key.ne.1)) then
        do i=1,2
          read(textpart(i)(1:20),'(f20.0)',iostat=istat) x(5+i)
          if((istat.gt.0).or.(n.lt.2).or.(x(5+i).lt.0.d0)) then
            call inputerror(inpc,ipoinpc,iline,"*FAIL STRESS%",ier)
            return
          endif
        enddo
        do
          call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &         ipoinp,inp,ipoinpc)
          if((istat.lt.0).or.(key.eq.1)) exit
        enddo
      endif
      if(x(6).lt.0.d0) then
        write(*,*) '*ERROR reading *FAIL STRESS: FIBER=CARBON,'
        write(*,*) '       FIBER=GLASS or a second line with the two'
        write(*,*) '       slopes of the fracture envelope is needed'
        ier=1
        return
      endif
      if(x(6)*x(3).gt.x(5)) then
        write(*,*) '*WARNING reading *FAIL STRESS: the transverse'
        write(*,*) '         tensile strength exceeds S/p(perp,par)+;'
        write(*,*) '         the criterion of Puck is meant for'
        write(*,*) '         unidirectional plies'
        write(*,*)
      endif
!
      call ply_store_criterion(elcon,ncmat_,ntmat_,nmat,icrit,x,ier)
!
      return
      end

      subroutine ply_store_criterion(elcon,ncmat_,ntmat_,nmat,
     &     icrit,x,ier)
      implicit none
      integer ncmat_,ntmat_,nmat,icrit,ier,k,slot
      real*8 elcon(0:ncmat_,ntmat_,*),x(7)
      slot=0
      do k=17,ncmat_,8
        if(nint(elcon(k,1,nmat)).eq.icrit) then
          write(*,*) '*ERROR reading *FAIL STRESS: duplicate criterion'
          write(*,*) '       for one material; each type may occur once'
          ier=1
          return
        endif
        if((slot.eq.0).and.(elcon(k,1,nmat).eq.0.d0)) slot=k
      enddo
      if(slot.eq.0) then
        write(*,*) '*ERROR reading *FAIL STRESS: insufficient storage'
        write(*,*) '       for an additional material criterion'
        ier=1
        return
      endif
      elcon(slot-7:slot-1,1,nmat)=x
      elcon(slot,1,nmat)=dble(icrit)
      return
      end
