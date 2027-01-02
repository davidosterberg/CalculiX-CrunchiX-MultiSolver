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
      subroutine shellnormal(nope,j,xl,xn)
!     
!     unit normal xn in local node j on a shell or membrane element with
!     nope nodes and nodal coordinates xl
!     
      implicit none
!     
      integer nope,j,k
!     
      real*8 xl(3,8),xn(3),dd,coloc6(2,6),coloc8(2,8)
!     
!     local coordinates of the nodes (as in gen3dnor.f)
!     
      data coloc6 /0.d0,0.d0,1.d0,0.d0,0.d0,1.d0,0.5d0,0.d0,
     &             0.5d0,0.5d0,0.d0,0.5d0/
      data coloc8 /-1.d0,-1.d0,1.d0,-1.d0,1.d0,1.d0,-1.d0,1.d0,
     &             0.d0,-1.d0,1.d0,0.d0,0.d0,1.d0,-1.d0,0.d0/
!     
      if(nope.eq.3) then
        call norshell3(coloc6(1,j),coloc6(2,j),xl,xn)
      elseif(nope.eq.4) then
        call norshell4(coloc8(1,j),coloc8(2,j),xl,xn)
      elseif(nope.eq.6) then
        call norshell6(coloc6(1,j),coloc6(2,j),xl,xn)
      else
        call norshell8(coloc8(1,j),coloc8(2,j),xl,xn)
      endif
!     
      dd=dsqrt(xn(1)**2+xn(2)**2+xn(3)**2)
      do k=1,3
        xn(k)=xn(k)/dd
      enddo
!     
      return
      end
