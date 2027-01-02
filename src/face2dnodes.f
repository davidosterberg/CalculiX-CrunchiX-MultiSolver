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
      subroutine face2dnodes(lakonl,konl,jface,nopes,nodef,iloc)
!     
!     nodes of face jface of a shell, membrane, plane stress, plane
!     strain or axisymmetric element BEFORE its expansion into a volume
!     element. The numbering of the faces is the one of the expanded
!     element (cf. surfaces.f):
!     
!     jface=1,2: the complete element
!     jface>2:   edge jface-2, i.e. the nodes jface-2, jface-1 and, for
!                quadratic elements, the node in between
!     
!     nopes:   number of nodes in the face; 0 if the element is not of
!              one of the types above or the face does not exist
!     nodef:   node numbers
!     iloc:    local position of these nodes within the element
!     
      implicit none
!     
      character*8 lakonl
!     
      integer konl(*),jface,nopes,nodef(*),iloc(*),nope,nedge,i
!     
      nopes=0
!     
      if(lakonl(1:1).eq.'S') then
        read(lakonl(2:2),'(i1)',err=10) nope
      elseif((lakonl(1:2).eq.'CP').or.(lakonl(1:2).eq.'CA').or.
     &       (lakonl(1:3).eq.'M3D')) then
        read(lakonl(4:4),'(i1)',err=10) nope
      else
        return
      endif
!     
      nedge=nope
      if(nope.gt.4) nedge=nope/2
!     
      if(jface.le.2) then
        nopes=nope
        do i=1,nope
          iloc(i)=i
        enddo
      elseif(jface-2.le.nedge) then
        nopes=2
        iloc(1)=jface-2
        iloc(2)=mod(jface-2,nedge)+1
        if(nope.gt.4) then
          nopes=3
          iloc(3)=nedge+jface-2
        endif
      endif
!     
      do i=1,nopes
        nodef(i)=konl(iloc(i))
      enddo
!     
 10   return
      end
