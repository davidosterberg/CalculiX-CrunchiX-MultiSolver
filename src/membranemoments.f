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
      subroutine membranemoments(co,ndc,ikdc,edc,coeffc,nforc,xforc,
     &     ikforc,ilforc)
!     
!     distributing couplings on a straight membrane edge: a moment about
!     this edge cannot be carried by the membrane (no bending stiffness)
!     nor by forces in the nodes. couplings.f and cloaddistributing.f
!     keep it as a moment in the reference node (dofs 4-6). Here, all
!     loads of the step have been read: the calculation is stopped if
!     the total moment does not vanish.
!     
!     The moment divided by the sum of the forces in the nodes is a
!     lever arm. It is compared with the length of the edge and with the
!     largest coordinate of the edge and the reference node:
!     - less than 1.e-4 of the length: round-off, no message
!     - less than 1.e-3 of the largest coordinate, but not more than
!       1.e-2 of the length: can be due to coordinates which were given
!       with 4 digits. The moment is neglected with a warning
!     - else: error
!     
      implicit none
!     
      integer ndc,ikdc(*),nforc,ikforc(*),ilforc(*),i,j,istart,iend,
     &     node,nodefirst,noderef,idir,idof,id
!     
      real*8 co(3,*),edc(12,*),coeffc(0:6,*),xforc(*),xmom(3),forces,
     &     val,dist,dd,xmax,tol
!     
      do i=1,ndc
!     
!     every coupling is treated once: at the first translational dof of
!     its reference node
!     
        if(mod(ikdc(i),8).ne.1) cycle
        istart=int(edc(1,i))
        iend=int(edc(2,i))
        noderef=int(coeffc(0,iend)/10.d0)
        if(int(coeffc(0,iend))-10*noderef.lt.7) cycle
!     
        nodefirst=int(coeffc(0,istart)/10.d0)
        forces=0.d0
        dist=0.d0
        xmax=max(dabs(co(1,noderef)),dabs(co(2,noderef)),
     &       dabs(co(3,noderef)))
        do j=1,3
          xmom(j)=0.d0
        enddo
!     
        do j=istart,iend
          node=int(coeffc(0,j)/10.d0)
          idir=int(coeffc(0,j))-10*node
          if(idir.gt.6) then
            idof=8*(node-1)+idir-3
          else
            idof=8*(node-1)+idir
          endif
!     
!     looking for the load; there may be several (sectors, load cases)
!     
          val=0.d0
          call nident(ikforc,idof,nforc,id)
          do
            if(id.eq.0) exit
            if(ikforc(id).ne.idof) exit
            if(dabs(xforc(ilforc(id))).gt.dabs(val))
     &           val=xforc(ilforc(id))
            id=id-1
          enddo
!     
          if(idir.gt.6) then
            xmom(idir-6)=val
          else
            forces=forces+dabs(val)
            dd=dsqrt((co(1,node)-co(1,nodefirst))**2+
     &           (co(2,node)-co(2,nodefirst))**2+
     &           (co(3,node)-co(3,nodefirst))**2)
            dist=max(dist,dd)
            xmax=max(xmax,dabs(co(1,node)),dabs(co(2,node)),
     &           dabs(co(3,node)))
          endif
        enddo
!     
        dd=dsqrt(xmom(1)**2+xmom(2)**2+xmom(3)**2)
        if(dd.le.1.d-4*forces*dist) cycle
!     
        tol=min(1.d-3*xmax,1.d-2*dist)
        if(dd.le.tol*forces) then
          write(*,*) '*WARNING in membranemoments: the load in'
          write(*,*) '         reference node ',noderef,' of a'
          write(*,*) '         distributing coupling'
          write(*,*) '         leads to a small moment about a straight'
          write(*,*) '         edge of membrane elements:'
          write(*,*) '         ',(xmom(j),j=1,3)
          write(*,*) '         it is neglected; if it is not due to the'
          write(*,*) '         number of digits of the coordinates,'
          write(*,*) '         please move the reference node into the'
          write(*,*) '         plane of the membrane'
        else
          write(*,*) '*ERROR in membranemoments: the load in'
          write(*,*) '       reference node ',noderef,' of a'
          write(*,*) '       distributing coupling'
          write(*,*) '       leads to a moment about a straight edge of'
          write(*,*) '       membrane elements:'
          write(*,*) '       ',(xmom(j),j=1,3)
          write(*,*) '       membranes do not have any bending'
          write(*,*) '       stiffness and cannot carry this moment;'
          write(*,*) '       please move the reference node into the'
          write(*,*) '       plane of the membrane or use shells'
          call exit(201)
        endif
      enddo
!     
      return
      end
