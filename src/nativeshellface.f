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
      subroutine nativeshellface(lakonl,konl,jface,nopes,nodef)
!     
!     nodes of face jface of a native shell element (US3, US45, and S3
!     and S4 with FORM=MITC). These elements are not expanded: the nodes
!     of the face are nodes of the shell itself. The faces are numbered
!     as for the other shells, cf. face2dnodes.f
!     
!     to be used after the expansion of the 1D/2D elements
!     
!     nopes:   number of nodes in the face; 0 if the face does not
!              exist, -1 if the element is no native shell
!     nodef:   node numbers
!     
      implicit none
!     
      character*8 lakonl,shell
!     
      integer konl(*),jface,nopes,nodef(*),iloc(8)
!     
      if(lakonl(1:1).eq.'S') then
        shell=lakonl
      elseif(lakonl(1:5).eq.'US3') then
        shell='S3'
      elseif(lakonl(1:5).eq.'US45') then
        shell='S4'
      else
        nopes=-1
        return
      endif
!     
      call face2dnodes(shell,konl,jface,nopes,nodef,iloc)
!     
      return
      end
