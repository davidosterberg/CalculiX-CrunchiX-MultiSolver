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
      subroutine linearstate(xstateini,nstate_,mi,ne,ipkon,ielmat,
     &     nelcon)
!
!     initial values of the state variables for a linear step in which
!     the response does not contain the displacements of previous steps
!     (buckling, modal dynamics...): the plastic and creep strains of
!     previous steps do not belong to this response and are set to
!     zero. Materials: kode -51 to -54 (incplas_lin.f, mohrcoulomb.f,
!     ortho_plas.f); the strains are the state variables 2 to 7.
!
      implicit none
!
      integer nstate_,mi(*),ne,ipkon(*),ielmat(mi(3),*),nelcon(2,*),
     &     i,j,k,imat,kode
!
      real*8 xstateini(nstate_,mi(1),*)
!
      if(nstate_.lt.7) return
!
      do i=1,ne
        if(ipkon(i).lt.0) cycle
        do j=1,mi(3)
          imat=ielmat(j,i)
          if(imat.le.0) cycle
          kode=nelcon(1,imat)
          if((kode.gt.-51).or.(kode.lt.-54)) cycle
          do k=1,mi(1)
            xstateini(2:7,k,i)=0.d0
          enddo
          exit
        enddo
      enddo
!
      return
      end
