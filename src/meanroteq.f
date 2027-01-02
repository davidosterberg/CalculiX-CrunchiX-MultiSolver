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
      subroutine meanroteq(axis,iang,nodeang,ipompc,nodempc,coefmpc,
     &     nmpc,nmpc_,mpcfree,ikmpc,ilmpc,labmpc,nk,nk_,co,vold,mi)
!     
!     the mean rotations phi1 and phi2 of a shell section about two
!     axes a1 and a2 in the shell plane are known (angle nodes iang(1)
!     and iang(2)). The mean rotation about a third unit vector in
!     that plane, axis=c1*a1+c2*a2, is not independent. It is
!     introduced by the equation
!     
!     c1*phi1+c2*phi2-phi=0
!     
!     phi is the first DOF of the new node nodeang; its coordinates
!     are the axis
!     
      implicit none
!     
      character*20 labmpc(*)
!     
      integer iang(*),nodeang,ipompc(*),nodempc(3,*),nmpc,nmpc_,
     &     mpcfree,ikmpc(*),ilmpc(*),nk,nk_,mi(*),i,j,k,idof,id,
     &     node(3),mpcfreeold
!     
      real*8 axis(3),coefmpc(*),co(3,*),vold(0:mi(2),*),c(3),b1,b2,g,dd
!     
      nk=nk+1
      if(nk.gt.nk_) then
        write(*,*) '*ERROR in meanroteq: increase nk_'
        call exit(201)
      endif
      nmpc=nmpc+1
      if(nmpc.gt.nmpc_) then
        write(*,*) '*ERROR in meanroteq: increase nmpc_'
        call exit(201)
      endif
      nodeang=nk
!     
!     components of axis in the (not necessarily orthogonal) basis
!     a1,a2
!     
      b1=0.d0
      b2=0.d0
      g=0.d0
      do i=1,3
        co(i,nodeang)=axis(i)
        b1=b1+axis(i)*co(i,iang(1))
        b2=b2+axis(i)*co(i,iang(2))
        g=g+co(i,iang(1))*co(i,iang(2))
      enddo
      dd=1.d0-g*g
      c(1)=(b1-g*b2)/dd
      c(2)=(b2-g*b1)/dd
      c(3)=-1.d0
      node(1)=iang(1)
      node(2)=iang(2)
      node(3)=nodeang
!     
!     start value of the rotation
!     
      vold(1,nodeang)=c(1)*vold(1,node(1))+c(2)*vold(1,node(2))
!     
!     the term with the largest coefficient is the dependent term
!     
      if(dabs(c(2)).gt.dabs(c(1))) then
        node(1)=iang(2)
        node(2)=iang(1)
        dd=c(1)
        c(1)=c(2)
        c(2)=dd
      endif
!     
      idof=8*(node(1)-1)+1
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
      do k=1,3
        nodempc(1,mpcfree)=node(k)
        nodempc(2,mpcfree)=1
        coefmpc(mpcfree)=c(k)
        mpcfreeold=mpcfree
        mpcfree=nodempc(3,mpcfree)
        if(mpcfree.eq.0) then
          write(*,*) '*ERROR in meanroteq: increase memmpc_'
          call exit(201)
        endif
      enddo
      nodempc(3,mpcfreeold)=0
!     
      return
      end
