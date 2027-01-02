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
      subroutine meanrotforc(p,fac,nang,iang,nodeload,ipompc,nodempc,
     &     coefmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,labmpc,nk,nk_,co,
     &     vold,mi)
!     
!     introduces a DOF phi which is work conjugate to a moment M in a
!     node of a beam or shell. A moment M about an oblique axis acts
!     on the section as a moment fac*M about the unit vector p. The
!     mean rotations phi_j about the axes a_j are known (angle nodes
!     iang(j)). With p=sum c_j*a_j the equation is
!     
!     phi-sum fac*c_j*phi_j=0
!     
!     phi is the first DOF of the new node nodeload. It is the
!     dependent term: the equation does not constrain the section and
!     does not interfere with SPC's on phi_j
!     
!     INPUT:
!     
!     p(3)               unit vector
!     fac                factor of the moment; for nang=1 it includes
!                        the sign of p with respect to the axis
!     nang               1: p is parallel to the axis of iang(1)
!                        2: p is a linear combination of the axes of
!                           iang(1) and iang(2)
!     iang(1..nang)      angle nodes: the coordinates of an angle node
!                        are the axis, its first DOF is the mean
!                        rotation
!     
!     OUTPUT:
!     
!     nodeload           node in which the moment M (not multiplied by
!                        fac) is to be applied in direction 1
!     
      implicit none
!     
      character*20 labmpc(*)
!     
      integer nang,iang(*),nodeload,ipompc(*),nodempc(3,*),nmpc,nmpc_,
     &     mpcfree,ikmpc(*),ilmpc(*),nk,nk_,mi(*),i,j,k,idof,id,
     &     node(3),mpcfreeold
!     
      real*8 p(3),fac,coefmpc(*),co(3,*),vold(0:mi(2),*),c(3),b1,b2,g,
     &     dd
!     
      nk=nk+1
      if(nk.gt.nk_) then
        write(*,*) '*ERROR in meanrotforc: increase nk_'
        call exit(201)
      endif
      nmpc=nmpc+1
      if(nmpc.gt.nmpc_) then
        write(*,*) '*ERROR in meanrotforc: increase nmpc_'
        call exit(201)
      endif
      nodeload=nk
!     
      node(1)=nodeload
      c(1)=1.d0
      node(2)=iang(1)
      if(nang.eq.1) then
        c(2)=-fac
      else
!     
!     components of p in the (not necessarily orthogonal) basis of the
!     two axes
!     
        b1=0.d0
        b2=0.d0
        g=0.d0
        do i=1,3
          b1=b1+p(i)*co(i,iang(1))
          b2=b2+p(i)*co(i,iang(2))
          g=g+co(i,iang(1))*co(i,iang(2))
        enddo
        dd=1.d0-g*g
        c(2)=-fac*(b1-g*b2)/dd
        node(3)=iang(2)
        c(3)=-fac*(b2-g*b1)/dd
      endif
!     
!     coordinates (not used in the calculation) and start value
!     
      vold(1,nodeload)=0.d0
      do i=1,3
        co(i,nodeload)=p(i)
      enddo
      do k=2,nang+1
        vold(1,nodeload)=vold(1,nodeload)-c(k)*vold(1,node(k))
      enddo
!     
      idof=8*(nodeload-1)+1
      call nident(ikmpc,idof,nmpc-1,id)
      do j=nmpc,id+2,-1
        ikmpc(j)=ikmpc(j-1)
        ilmpc(j)=ilmpc(j-1)
      enddo
      ikmpc(id+1)=idof
      ilmpc(id+1)=nmpc
      labmpc(nmpc)='                    '
      ipompc(nmpc)=mpcfree
!     
      do k=1,nang+1
        nodempc(1,mpcfree)=node(k)
        nodempc(2,mpcfree)=1
        coefmpc(mpcfree)=c(k)
        mpcfreeold=mpcfree
        mpcfree=nodempc(3,mpcfree)
        if(mpcfree.eq.0) then
          write(*,*) '*ERROR in meanrotforc: increase memmpc_'
          call exit(201)
        endif
      enddo
      nodempc(3,mpcfreeold)=0
!     
      return
      end
