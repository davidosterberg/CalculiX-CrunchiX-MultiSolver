!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2026 Guido Dhondt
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
      subroutine beamrotini(nodeangle,nodesec,co,vold,mi)
!
!     initial value of the angle dof of a new mean rotation MPC in a
!     beam node: the actual rotation of the section about the axis
!     of the MPC (coordinates of node nodeangle).
!
!     Without this value the angle would start from zero if the MPC
!     is created after the beam has been deformed in a previous
!     step, i.e. the section would jump back in the first increment.
!
!     nodesec(1..4) are the corner nodes of the expanded section
!
      implicit none
!
      integer nodeangle,nodesec(4),mi(*),i,j
!
      real*8 co(3,*),vold(0:mi(2),*),p(3,4),y(3,4),c(3,4),cgp,cgy,phi
!
      do j=1,3
        cgp=0.d0
        cgy=0.d0
        do i=1,4
          p(j,i)=co(j,nodesec(i))
          y(j,i)=p(j,i)+vold(j,nodesec(i))
          cgp=cgp+p(j,i)/4.d0
          cgy=cgy+y(j,i)/4.d0
        enddo
        do i=1,4
          p(j,i)=p(j,i)-cgp
          y(j,i)=y(j,i)-cgy
        enddo
      enddo
      call beamsectionrot(p,y,co(1,nodeangle),0,c,phi)
      vold(1,nodeangle)=phi
!
      return
      end
