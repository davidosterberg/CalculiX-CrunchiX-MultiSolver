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
      subroutine tiespc(ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,
     &     mpcfree,ikmpc,ilmpc,nodeboun,ndirboun,typeboun,ikboun,ilboun,
     &     nboun,xboun,nam,iamboun,ne2boun,iponoel2dmax,
     &     ntrans,inotr,nk)
!     
!     models with *TIE, second and later steps: an SPC may have been
!     defined for a degree of freedom which is the dependent term of a
!     tie generated in the first step. The tie is solved for another
!     degree of freedom.
!     
      implicit none
!     
      character*1 typeboun(*)
      character*20 labmpc(*)
!     
      integer ipompc(*),nodempc(3,*),nmpc,nmpc_,mpcfree,ikmpc(*),
     &     ilmpc(*),nodeboun(*),ndirboun(*),ikboun(*),ilboun(*),nboun,
     &     nam,iamboun(*),ne2boun(2,*),iponoel2dmax,i,j,k,l,idof,id,
     &     isol,node,idir,ntrans,inotr(2,*),nk
!     
      real*8 coefmpc(*),xboun(*)
!     
      i=0
      do
        i=i+1
        if(i.gt.nboun) exit
        idof=ikboun(i)
        call nident(ikmpc,idof,nmpc,id)
        if(id.eq.0) cycle
        if(ikmpc(id).ne.idof) cycle
        k=ilboun(i)
        node=nodeboun(k)
        idir=ndirboun(k)
        call mpcexchange(node,idir,ipompc,nodempc,coefmpc,labmpc,
     &       nmpc,nmpc_,mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &       nam,iamboun,isol)
!     
!     extra node of an SPC in a local direction: printing the real node
!     
        if((isol.ne.1).and.(ntrans.gt.0)) then
          do j=1,nk
            if(inotr(2,j).eq.nodeboun(k)) node=j
          enddo
        endif
!     
        if(isol.eq.-1) then
          write(*,*) '*ERROR in tiespc: the boundary condition in'
          write(*,*) '       node ',node,' in direction ',idir
          write(*,*) '       contradicts a tie (or another linear'
          write(*,*) '       equation): all other nodes of this'
          write(*,*) '       equation have prescribed values too, and'
          write(*,*) '       they do not satisfy it (or have other'
          write(*,*) '       amplitudes)'
          call exit(201)
        elseif(isol.eq.3) then
!     
!     the value already follows from the SPC's in the other nodes of the
!     equation: the superfluous SPC is removed
!     
          write(*,*) '*WARNING in tiespc: the boundary condition in'
          write(*,*) '         node ',node,' in direction ',idir
          write(*,*) '         already follows from a tie and the'
          write(*,*) '         boundary conditions in the other nodes'
          write(*,*) '         of the tie. It is removed. Redefine it'
          write(*,*) '         if those are changed in a later step'
          nboun=nboun-1
          do j=k,nboun
            nodeboun(j)=nodeboun(j+1)
            ndirboun(j)=ndirboun(j+1)
            typeboun(j)=typeboun(j+1)
            xboun(j)=xboun(j+1)
            if(nam.gt.0) iamboun(j)=iamboun(j+1)
          enddo
          do j=i,nboun
            ikboun(j)=ikboun(j+1)
            ilboun(j)=ilboun(j+1)
          enddo
          do j=1,nboun
            if(ilboun(j).gt.k) ilboun(j)=ilboun(j)-1
          enddo
          do j=1,iponoel2dmax
            do l=1,2
              if(ne2boun(l,j).gt.k) ne2boun(l,j)=ne2boun(l,j)-1
            enddo
          enddo
          i=i-1
        endif
      enddo
!     
      return
      end
