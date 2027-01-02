!     
!     CalculiX - A 3-dimensional finite element program
!     Copyright (C) 1998-2026 Guido Dhondt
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
      subroutine edgenormals(co,ne,ipkon,kon,lakon,iponor,xnor,npt,ics,
     &     xnode)
!     
!     direction in which gen3dnor.f will expand the shells in the nodes
!     ics(1,1..npt) (ascending order) of a distributing coupling
!     
!     A knot in a node with one expansion direction n cannot transfer a
!     moment about n. Therefore, *COUPLING has to use the same
!     direction (up to 0.5 degrees if a node has several user normals).
!     gen3dnor.f takes
!     - the user normal (*NORMAL) for all elements within 0.5 degrees
!     - else the mean normal of all elements within 20 degrees of the
!     normal on the element with the lowest number (if they have the
!     same thickness and offset: this is not checked here)
!     
!     xnode(1..3,i): this direction in node ics(1,i); zero if the
!                    elements in the node need several directions. Then,
!                    the knot transfers any moment and the normal on the
!                    element itself can be used
!     
      implicit none
!     
      logical onedirection
!     
      character*8 lakon(*)
!     
      integer ne,ipkon(*),kon(*),iponor(2,*),npt,ics(2,*),i,j,k,m,
     &     id,indexe,indexx,nope,iloop
!     
      real*8 co(3,*),xnor(*),xnode(3,*),xl(3,8),xn(3),dd,dot,dotmin
!     
!     istate(i)=0: no direction found yet
!     istate(i)=1: reference is the element with the lowest number
!     istate(i)=2: reference is a user normal
!     istate(i)=3: several directions
!     
      integer,dimension(:),allocatable::istate
      real*8,dimension(:,:),allocatable::xref
!     
      allocate(istate(npt))
      allocate(xref(3,npt))
!     
      do i=1,npt
        istate(i)=0
        do k=1,3
          xnode(k,i)=0.d0
        enddo
      enddo
!     
!     first loop: reference normal; second loop: mean normal
!     
      do iloop=1,2
        do i=1,ne
          if(ipkon(i).lt.0) cycle
          if(lakon(i)(1:1).ne.'S') cycle
          read(lakon(i)(2:2),'(i1)',err=10) nope
          indexe=ipkon(i)
!     
          do j=1,nope
            call nident2(ics,kon(indexe+j),npt,id)
            if(id.eq.0) cycle
            if(ics(1,id).ne.kon(indexe+j)) cycle
            if(istate(id).eq.3) cycle
!     
            indexx=iponor(1,indexe+j)
            if(indexx.ge.0) then
              do k=1,3
                xn(k)=xnor(indexx+k)
              enddo
            else
              do m=1,nope
                do k=1,3
                  xl(k,m)=co(k,kon(indexe+m))
                enddo
              enddo
              call shellnormal(nope,j,xl,xn)
            endif
!     
            if(iloop.eq.1) then
              if((istate(id).eq.0).or.
     &             ((istate(id).eq.1).and.(indexx.ge.0))) then
                istate(id)=1
                if(indexx.ge.0) istate(id)=2
                do k=1,3
                  xref(k,id)=xn(k)
                enddo
              endif
              cycle
            endif
!     
!     same limits as in gen3dnor.f
!     
            dotmin=0.939693d0
            if(istate(id).eq.2) dotmin=0.999962d0
            dot=xn(1)*xref(1,id)+xn(2)*xref(2,id)+xn(3)*xref(3,id)
            onedirection=(dot.gt.dotmin)
!     
            if(.not.onedirection) then
              istate(id)=3
              do k=1,3
                xnode(k,id)=0.d0
              enddo
            elseif(istate(id).eq.2) then
              do k=1,3
                xnode(k,id)=xref(k,id)
              enddo
            else
              do k=1,3
                xnode(k,id)=xnode(k,id)+xn(k)
              enddo
            endif
          enddo
 10       continue
        enddo
      enddo
!     
      do i=1,npt
        if(istate(i).ne.1) cycle
        dd=dsqrt(xnode(1,i)**2+xnode(2,i)**2+xnode(3,i)**2)
        do k=1,3
          xnode(k,i)=xnode(k,i)/dd
        enddo
      enddo
!     
      deallocate(istate)
      deallocate(xref)
!     
      return
      end
