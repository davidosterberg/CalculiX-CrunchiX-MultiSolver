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
      subroutine extrapolateshell(yi,yn,ipkon,inum,kon,lakon,nfield,nk,
     &  ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &  ielmat,thicke,ielprop,prop,iflag)
!
!     extrapolates field values at the integration points to the 
!     nodes for user-defined shell elements
!
!     iflag=-1: NEG-position
!     iflag=0: MID-position
!     iflag=1: POS-position
!
      implicit none
!
      character*1 cflag
      character*8 lakon(*)
!
      integer ipkon(*),inum(*),kon(*),mi(*),ne,iorienloc,nfield,nk,i,j,
     &     ndim,ielorien(mi(3),*),ielmat(mi(3),*),ielprop(*),iflag
!
      real*8 yi(ndim,mi(1),*),yn(nfield,*),orab(7,*),co(3,*),prop(*),
     &  thicke(mi(3),*)
!
      do i=1,nk
         inum(i)=0
      enddo
!
      do i=1,nk
         do j=1,nfield
            yn(j,i)=0.d0
         enddo
      enddo
!
      do i=1,ne
!
         if(ipkon(i).lt.0) cycle
!
           if(lakon(i)(1:4).eq.'US45') then
            call extrapolateshell_us45(yi,yn,ipkon,inum,kon,lakon,
     &           nfield,nk,ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &           ielmat,thicke,ielprop,prop,i,iflag)
          elseif(lakon(i)(1:3).eq.'US3') then
             call extrapolateshell_us3(yi,yn,ipkon,inum,kon,lakon,
     &           nfield,nk,ne,mi,ndim,orab,ielorien,co,iorienloc,cflag,
     &           ielmat,thicke,ielprop,prop,i,iflag)
          elseif(lakon(i)(1:2).eq.'S3') then
             call extrapolateshell_mitc3p(yi,yn,ipkon,inum,kon,
     &           nfield,mi,ndim,i,iflag,iorienloc,co,orab,
     &           ielorien,ielmat,thicke)
          elseif(lakon(i)(1:3).eq.'S4 ') then
             call extrapolateshell_mitc4p(yi,yn,ipkon,inum,kon,
     &           nfield,mi,ndim,i,iflag,iorienloc,co,orab,
     &           ielorien,ielmat,thicke)
         else
            cycle
         endif
!
      enddo
!
!     taking the mean of nodal contributions coming from different
!     elements having the node in common
!
      do i=1,nk
         if(inum(i).gt.0) then
            do j=1,nfield
               yn(j,i)=yn(j,i)/inum(i)
            enddo
         endif
      enddo
!
      return
      end

      subroutine extrapolateshell_mitc4p(yi,yn,ipkon,inum,kon,
     &     nfield,mi,ndim,ie,iflag,iorienloc,co,orab,ielorien,
     &     ielmat,thicke)
C     Extrapolate MITC4+ section-point values to the four S4 nodes.
C     The four in-plane points are ordered r-fastest, with two faces.
      implicit none
      integer ipkon(*),inum(*),kon(*),nfield,mi(*),ndim,ie,iflag
      integer indexe,node(4),i,j,iq,iorienloc,ielorien(mi(3),*),
     &     ielmat(mi(3),*),ilayer,iorien
      real*8 yi(ndim,mi(1),*),yn(nfield,*),qv(6,4),vnod(6,4)
      real*8 co(3,*),orab(7,*),thicke(mi(3),*),a(3,3),t6(6)
      real*8 w(4,4),wp,wm,ainv
      indexe=ipkon(ie)
      do i=1,4
        node(i)=kon(indexe+i)
      enddo
      if(iflag.eq.-1) then
        do iq=1,4
          qv(:,iq)=yi(1:nfield,2*iq-1,ie)
        enddo
      elseif(iflag.eq.1) then
        do iq=1,4
          qv(:,iq)=yi(1:nfield,2*iq,ie)
        enddo
      else
        do iq=1,4
          qv(:,iq)=yi(1:nfield,8+iq,ie)
        enddo
      endif
C     Local axes: those of the layer at this face or at the midsurface.
      if(iorienloc.ne.0) then
        call mitc_layer_at(mi,ielmat(1,ie),thicke(1,indexe+1),iflag,
     &       ilayer)
        iorien=max(0,ielorien(ilayer,ie))
        do iq=1,4
          t6=yi(1:6,12+iq,ie)
          call mitc_output_axes(4,co,kon(indexe+1),iorien,orab,t6,a)
          t6=qv(:,iq)
          call mitc_rotate_tensor(t6,a,qv(1,iq))
        enddo
      endif
      ainv=dsqrt(3.d0)
      wp=0.5d0*(1.d0+ainv)
      wm=0.5d0*(1.d0-ainv)
      w(1,:)=(/wp*wp,wm*wp,wp*wm,wm*wm/)
      w(2,:)=(/wm*wp,wp*wp,wm*wm,wp*wm/)
      w(3,:)=(/wm*wm,wp*wm,wm*wp,wp*wp/)
      w(4,:)=(/wp*wm,wm*wm,wp*wp,wm*wp/)
      vnod=matmul(qv,transpose(w))
      do i=1,4
        do j=1,nfield
          yn(j,node(i))=yn(j,node(i))+vnod(j,i)
        enddo
        inum(node(i))=inum(node(i))+1
      enddo
      return
      end

      subroutine extrapolateshell_mitc3p(yi,yn,ipkon,inum,kon,
     &     nfield,mi,ndim,ie,iflag,iorienloc,co,orab,ielorien,
     &     ielmat,thicke)
C     Extrapolate three MITC3+ quadrature values to triangle nodes.
C     iflag=-1 selects bottom, 0 midsurface, and +1 top stress.
      implicit none
      integer ipkon(*),inum(*),kon(*),nfield,mi(*),ndim,ie,iflag
      integer indexe,node(3),i,j,iq,iorienloc,ielorien(mi(3),*),
     &     ielmat(mi(3),*),ilayer,iorien
      real*8 yi(ndim,mi(1),*),yn(nfield,*),qv(6,3),vnod(6,3)
      real*8 co(3,*),orab(7,*),thicke(mi(3),*),a(3,3),t6(6)
      real*8 w(3,3)
      indexe=ipkon(ie)
      do i=1,3
        node(i)=kon(indexe+i)
      enddo
      if(iflag.eq.-1) then
        do iq=1,3
          qv(:,iq)=yi(1:nfield,2*iq-1,ie)
        enddo
      elseif(iflag.eq.1) then
        do iq=1,3
          qv(:,iq)=yi(1:nfield,2*iq,ie)
        enddo
      else
        do iq=1,3
          qv(:,iq)=yi(1:nfield,6+iq,ie)
        enddo
      endif
C     Local axes: those of the layer at this face or at the midsurface.
      if(iorienloc.ne.0) then
        call mitc_layer_at(mi,ielmat(1,ie),thicke(1,indexe+1),iflag,
     &       ilayer)
        iorien=max(0,ielorien(ilayer,ie))
        do iq=1,3
          t6=yi(1:6,9+iq,ie)
          call mitc_output_axes(3,co,kon(indexe+1),iorien,orab,t6,a)
          t6=qv(:,iq)
          call mitc_rotate_tensor(t6,a,qv(1,iq))
        enddo
      endif
      w(1,:)=(/-1.d0/3.d0,-1.d0/3.d0,5.d0/3.d0/)
      w(2,:)=(/5.d0/3.d0,-1.d0/3.d0,-1.d0/3.d0/)
      w(3,:)=(/-1.d0/3.d0,5.d0/3.d0,-1.d0/3.d0/)
      vnod=matmul(qv,transpose(w))
      do i=1,3
        do j=1,nfield
          yn(j,node(i))=yn(j,node(i))+vnod(j,i)
        enddo
        inum(node(i))=inum(node(i))+1
      enddo
      return
      end
