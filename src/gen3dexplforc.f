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
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the 
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine gen3dexplforc(ipompc,nodempc,coefmpc,labmpc,nmpc,
     &     ikmpc,ilmpc,ikboun,nboun,nk,iponoel2d,iponoel2dmax,irestore)
!
!     explicit dynamics: concentrated forces on corner nodes of
!     quadratic shells (S6, S8, S8R)
!
!     gen3dforc.f connects a loaded corner node u to the nodes n_1,
!     n_2 (midsurface) and n_3 of the expanded section by
!
!        -u(n_1)+4*u(n_2)-u(n_3)-2*u=0                             (1)
!
!     i.e. a force F in u is a uniform edge traction: -F/2,2*F,-F/2.
!     u(n_1) is the dependent term. Its elimination yields
!     off-diagonal terms in the mass matrix. They are dropped in
!     explicit dynamics: the total mass is wrong.
!
!     Node u does not belong to any expanded element: it has no mass.
!     Therefore, (1) is solved for u:
!
!        u=(-u(n_1)+4*u(n_2)-u(n_3))/2                             (2)
!
!     n_1, n_2 and n_3 are independent and keep their own mass: the
!     mass matrix is diagonal without any change. rhsnodef.f
!     distributes the force as before.
!
!     irestore=0: before the explicit step: (1) -> (2)
!     irestore=1: after the explicit step:  (2) -> (1); in the next
!                 step u may get an SPC or be used in an MPC
!
!     (1) is not changed if u is subject to an SPC or is used in
!     another MPC, if n_2 or n_3 are dependent or if n_1 is used in
!     another MPC (e.g. due to *TIE; cascade.c may not be called again
!     after the restoration). The changed MPC's are stored in iswap.
!
      implicit none
!
      character*20 labmpc(*)
!
      integer ipompc(*),nodempc(3,*),nmpc,ikmpc(*),ilmpc(*),ikboun(*),
     &     nboun,nk,iponoel2d(*),iponoel2dmax,irestore,i,j,k,index,
     &     idx(4),idir,node,idof,idofnew,id,iu,nswap,nloop,m
!
      integer,allocatable::iuse(:),iswap(:)
!
      real*8 coefmpc(*),c(4),coef
!
      save iswap,nswap
!
      data nswap /0/
!
!     number of MPC terms in each degree of freedom
!
      if(irestore.eq.0) then
        if(allocated(iswap)) deallocate(iswap)
        allocate(iswap(nmpc+1))
        nswap=0
        allocate(iuse(8*nk))
        do i=1,8*nk
          iuse(i)=0
        enddo
        do i=1,nmpc
          index=ipompc(i)
          do
            if(index.eq.0) exit
            if(nodempc(1,index).gt.0) then
              idof=8*(nodempc(1,index)-1)+nodempc(2,index)
              if((idof.ge.1).and.(idof.le.8*nk)) iuse(idof)=iuse(idof)+1
            endif
            index=nodempc(3,index)
          enddo
        enddo
      endif
!
!     position of u in the equation
!
      if(irestore.eq.0) then
        iu=4
        nloop=nmpc
      else
        iu=1
        nloop=nswap
      endif
!
      loop: do m=1,nloop
        i=m
        if(irestore.eq.1) i=iswap(m)
        if(labmpc(i).ne.'                    ') cycle
!
!       four terms in the same direction
!
        index=ipompc(i)
        idir=nodempc(2,index)
        if((idir.lt.1).or.(idir.gt.3)) cycle
        do j=1,4
          if(index.eq.0) cycle loop
          if(nodempc(2,index).ne.idir) cycle loop
          idx(j)=index
          c(j)=coefmpc(index)
          index=nodempc(3,index)
        enddo
        if(index.ne.0) cycle
!
!       u is a shell node, the other nodes have higher numbers (as
!       the generated ones)
!
        do j=1,4
          node=nodempc(1,idx(j))
          if(j.eq.iu) then
            if((node.lt.1).or.(node.gt.iponoel2dmax)) cycle loop
            if(iponoel2d(node).eq.0) cycle loop
          else
            if(node.le.iponoel2dmax) cycle loop
          endif
        enddo
!
!       coefficients: -1,4,-1,-2 or, after the exchange, -2,4,-1,-1
!
        coef=c(3)
        if(dabs(c(2)+4.d0*coef).gt.1.d-10) cycle
        if(dabs(c(iu)-2.d0*coef).gt.1.d-10) cycle
        if(dabs(c(5-iu)-coef).gt.1.d-10) cycle
!
        idofnew=8*(nodempc(1,idx(4))-1)+idir
!
        if(irestore.eq.0) then
          if(iuse(idofnew).ne.1) cycle
          idof=8*(nodempc(1,idx(1))-1)+idir
          if(iuse(idof).ne.1) cycle
          call nident(ikboun,idofnew,nboun,id)
          if(id.gt.0) then
            if(ikboun(id).eq.idofnew) cycle
          endif
          do j=2,3
            idof=8*(nodempc(1,idx(j))-1)+idir
            call nident(ikmpc,idof,nmpc,id)
            if(id.gt.0) then
              if(ikmpc(id).eq.idof) cycle loop
            endif
          enddo
        endif
!
!       exchanging the first and the last term
!
        idof=8*(nodempc(1,idx(1))-1)+idir
        node=nodempc(1,idx(1))
        nodempc(1,idx(1))=nodempc(1,idx(4))
        nodempc(1,idx(4))=node
        coefmpc(idx(1))=c(4)
        coefmpc(idx(4))=c(1)
!
!       updating the sorted fields ikmpc and ilmpc
!
        call nident(ikmpc,idof,nmpc,id)
        do k=id,nmpc-1
          ikmpc(k)=ikmpc(k+1)
          ilmpc(k)=ilmpc(k+1)
        enddo
        call nident(ikmpc,idofnew,nmpc-1,id)
        do k=nmpc,id+2,-1
          ikmpc(k)=ikmpc(k-1)
          ilmpc(k)=ilmpc(k-1)
        enddo
        ikmpc(id+1)=idofnew
        ilmpc(id+1)=i
!
        if(irestore.eq.0) then
          nswap=nswap+1
          iswap(nswap)=i
        endif
      enddo loop
!
      if(irestore.eq.0) then
        deallocate(iuse)
      else
        if(allocated(iswap)) deallocate(iswap)
        nswap=0
      endif
!
      return
      end
