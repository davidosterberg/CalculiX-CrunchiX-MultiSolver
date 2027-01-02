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
      integer function tiedstep(istep,ntie,tieset)
!     
!     0: model without *TIE
!     1: model with *TIE, first step (the ties are generated at its end)
!     2: model with *TIE, later step
!     
      implicit none
!     
      character*81 tieset(3,*)
!     
      integer istep,ntie,i
!     
      tiedstep=0
      do i=1,ntie
        if(tieset(1,i)(81:81).eq.'T') tiedstep=min(max(istep,1),2)
      enddo
!     
      return
      end
