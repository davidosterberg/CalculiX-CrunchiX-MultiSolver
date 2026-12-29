!     
!     CalculiX - A 3-dimensional finite element program
!     Copyright (C) 1998-2015 Guido Dhondt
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
!     Subroutine plane_eq.f
!
!     Interpolates linearly between three known points.
!     Gives the z-coordinate of the fourth point as an output.
!
!     x1,y1,z1: The coordinates of the first point
!     x2,y2,z2: The coordinates of the second point
!     x3,y3,z3: The coordinates of the third point
!     x0,y0: The x and y-coordinates for the fourth point
!     output: The z-coordinate according to the x0 and y0
!
!     The weights only depend on x and y, so every linear field is
!     reproduced, including planes through the origin. If the three
!     points are collinear in x and y the value of the nearest point
!     is taken.
!
!     by: Jaro Hokkanen
!
      subroutine plane_eq(x1,y1,z1,x2,y2,z2,x3,y3,z3,x0,y0,output)
!
      implicit none
!
      real*8 x1,y1,z1,x2,y2,z2,x3,y3,z3,x0,y0,output,
     &  x21,y21,x31,y31,x01,y01,det,w2,w3,d1,d2,d3
!
      x21=x2-x1
      y21=y2-y1
      x31=x3-x1
      y31=y3-y1
      x01=x0-x1
      y01=y0-y1
!
      det=x21*y31-x31*y21
      if(dabs(det).gt.1.d-12*(x21*x21+y21*y21+x31*x31+y31*y31)) then
         w2=(x01*y31-x31*y01)/det
         w3=(x21*y01-x01*y21)/det
         output=z1+w2*(z2-z1)+w3*(z3-z1)
      else
         d1=x01*x01+y01*y01
         d2=(x0-x2)**2+(y0-y2)**2
         d3=(x0-x3)**2+(y0-y3)**2
         if((d1.le.d2).and.(d1.le.d3)) then
            output=z1
         elseif(d2.le.d3) then
            output=z2
         else
            output=z3
         endif
      endif
      return
      end
