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
      subroutine mpcexchange(node,idir,ipompc,nodempc,coefmpc,labmpc,
     &     nmpc,nmpc_,mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &     nam,iamboun,isol)
!     
!     direction idir of node is the dependent term of a linear MPC, but
!     an SPC is to be applied to it: the MPC is solved for another
!     degree of freedom, e.g.
!     
!     u=a*v+b*w     is replaced by     v=(u-b*w)/a
!     
!     isol= 1: done, node is independent now
!     isol= 3: not possible, since all other terms are subject to an
!              SPC; the SPC values satisfy the MPC
!     isol= 0: not possible: nonlinear MPC
!     isol=-1: not possible: all other terms are subject to an SPC
!     
      implicit none
!     
      character*20 labmpc(*)
!     
      integer node,idir,ipompc(*),nodempc(3,*),nmpc,nmpc_,mpcfree,
     &     ikmpc(*),ilmpc(*),ikboun(*),ilboun(*),nboun,nam,iamboun(*),
     &     isol,idof,id,impc,index,nterm,nodeown(1),i,mpcfreeold
!     
      integer,allocatable::nodet(:),idirt(:)
!     
      real*8 coefmpc(*),xboun(*)
!     
      real*8,allocatable::coeft(:)
!     
      isol=0
      idof=8*(node-1)+idir
      call nident(ikmpc,idof,nmpc,id)
      if(id.eq.0) return
      if(ikmpc(id).ne.idof) return
      impc=ilmpc(id)
      if(labmpc(impc).ne.'                    ') return
!     
!     copying and removing the MPC
!     
      nterm=0
      index=ipompc(impc)
      do
        if(index.eq.0) exit
        nterm=nterm+1
        index=nodempc(3,index)
      enddo
      allocate(nodet(nterm),idirt(nterm),coeft(nterm))
      index=ipompc(impc)
      do i=1,nterm
        nodet(i)=nodempc(1,index)
        idirt(i)=nodempc(2,index)
        coeft(i)=coefmpc(index)
        index=nodempc(3,index)
      enddo
      call mpcrem(impc,mpcfree,nodempc,nmpc,ikmpc,ilmpc,labmpc,
     &     coefmpc,ipompc)
!     
!     adding it again with another dependent term
!     
      nodeown(1)=0
      call mpcinsert(nodet,idirt,coeft,nterm,nodeown,0,0,node,1,
     &     ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,mpcfree,
     &     ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,nam,iamboun,isol)
!     
!     not possible: restoring the original MPC
!     
      if(isol.ne.1) then
        call nident(ikmpc,idof,nmpc,id)
        nmpc=nmpc+1
        labmpc(nmpc)='                    '
        ipompc(nmpc)=mpcfree
        do i=nmpc,id+2,-1
          ikmpc(i)=ikmpc(i-1)
          ilmpc(i)=ilmpc(i-1)
        enddo
        ikmpc(id+1)=idof
        ilmpc(id+1)=nmpc
        do i=1,nterm
          nodempc(1,mpcfree)=nodet(i)
          nodempc(2,mpcfree)=idirt(i)
          coefmpc(mpcfree)=coeft(i)
          mpcfreeold=mpcfree
          mpcfree=nodempc(3,mpcfree)
        enddo
        nodempc(3,mpcfreeold)=0
      endif
!     
      deallocate(nodet,idirt,coeft)
      return
      end
