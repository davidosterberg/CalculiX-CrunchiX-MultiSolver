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
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the 
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine shellrotaxis(e1,xn,nodeangle,node,idirref,nodesec,co,
     &     ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,mpcfree,ikmpc,
     &     ilmpc,nk,nk_,nodeboun,ndirboun,ikboun,ilboun,nboun,nboun_,
     &     xboun,typeboun,iperturb,vold,mi)
!
!     changes the axis of a rotation SPC in a shell node
!
!     In a previous step one or two mean rotation MPC's were created
!     in shell node node with angle dofs in nodeangle(1..2) about the
!     axes p and q (coordinates of these nodes). Now, only the
!     rotation about the axis e1 is prescribed.
!
!     The existing MPC's cannot be removed: other MPC's may contain
!     them (substitution in cascade.c). Since e1, p and q lie in the
!     shell plane
!
!        e1=alpha*p+beta*q   =>   th_e1=alpha*th_p+beta*th_q
!
!     This linear MPC defines a new angle dof th_e1. The one of th_p
!     and th_q with the largest coefficient is the dependent term; it
!     is replaced by th_e1 in nodeangle. The SPC of the previous step
!     is moved to th_e1.
!
!     INPUT:
!
!     e1                 unit vector in the plane of the shell
!     xn                 unit normal on the shell
!     nodesec(1..3)      nodes through the thickness
!     nodeangle(1..2)    nodes of the existing angle dofs (0: none);
!                        their coordinates are the axes
!
!     OUTPUT:
!
!     nodeangle(1)       node of the angle dof about e1 (or -e1)
!     nodeangle(2)       node of a second, free angle dof (or 0)
!
      implicit none
!
      character*1 typeboun(*)
      character*20 labmpc(*)
!
      integer mi(*),nodeangle(2),node,idirref,nodesec(3),ipompc(*),
     &     nodempc(3,*),nmpc,nmpc_,mpcfree,mpcfreeold,ikmpc(*),
     &     ilmpc(*),nk,nk_,nodeboun(*),ndirboun(*),ikboun(*),
     &     ilboun(*),nboun,nboun_,iperturb(*),i,j,k,l,id,idof,n(3)
!
      real*8 e1(3),xn(3),co(3,*),coefmpc(*),xboun(*),vold(0:mi(2),*),
     &     p(3),q(3),c(3),ep,eq,pq
!
!     nothing to do if e1 is one of the existing axes
!
      do l=1,2
        if(nodeangle(l).eq.0) cycle
        ep=e1(1)*co(1,nodeangle(l))+e1(2)*co(2,nodeangle(l))+
     &       e1(3)*co(3,nodeangle(l))
        if(dabs(ep).gt.1.d0-1.d-12) then
          i=nodeangle(l)
          nodeangle(l)=nodeangle(1)
          nodeangle(1)=i
          return
        endif
      enddo
!
      do k=1,3
        p(k)=co(k,nodeangle(1))
      enddo
!
!     second axis: q=n x p
!
      if(nodeangle(2).eq.0) then
        q(1)=xn(2)*p(3)-xn(3)*p(2)
        q(2)=xn(3)*p(1)-xn(1)*p(3)
        q(3)=xn(1)*p(2)-xn(2)*p(1)
        call shellrotmpc(q,nodeangle(2),node,idirref,nodesec,co,
     &       ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,mpcfree,ikmpc,
     &       ilmpc,nk,nk_,nodeboun,ndirboun,ikboun,ilboun,nboun,
     &       nboun_,xboun,typeboun,iperturb,vold,mi)
        if(nodeangle(2).eq.0) return
      endif
      do k=1,3
        q(k)=co(k,nodeangle(2))
      enddo
!
!     e1=c(1)*p+c(2)*q
!
      ep=e1(1)*p(1)+e1(2)*p(2)+e1(3)*p(3)
      eq=e1(1)*q(1)+e1(2)*q(2)+e1(3)*q(3)
      pq=p(1)*q(1)+p(2)*q(2)+p(3)*q(3)
      c(1)=(ep-pq*eq)/(1.d0-pq*pq)
      c(2)=(eq-pq*ep)/(1.d0-pq*pq)
      c(3)=-1.d0
!
!     n(1): dependent term, n(2): remaining old angle dof,
!     n(3): new angle dof
!
      n(1)=nodeangle(1)
      n(2)=nodeangle(2)
      if(dabs(c(2)).gt.dabs(c(1))) then
        n(1)=nodeangle(2)
        n(2)=nodeangle(1)
        ep=c(1)
        c(1)=c(2)
        c(2)=ep
      endif
!
      nk=nk+1
      if(nk.gt.nk_) then
        write(*,*) '*ERROR in shellrotaxis: increase nk_'
        call exit(201)
      endif
      n(3)=nk
      do k=1,3
        co(k,nk)=e1(k)
      enddo
      vold(1,nk)=c(1)*vold(1,n(1))+c(2)*vold(1,n(2))
!
!     moving the SPC of the previous step to the new angle dof
!
      do l=1,2
        idof=8*(n(l)-1)+1
        call nident(ikboun,idof,nboun,id)
        if(id.eq.0) cycle
        if(ikboun(id).ne.idof) cycle
        i=ilboun(id)
        do j=id,nboun-1
          ikboun(j)=ikboun(j+1)
          ilboun(j)=ilboun(j+1)
        enddo
        idof=8*(nk-1)+1
        call nident(ikboun,idof,nboun-1,id)
        do j=nboun,id+2,-1
          ikboun(j)=ikboun(j-1)
          ilboun(j)=ilboun(j-1)
        enddo
        ikboun(id+1)=idof
        ilboun(id+1)=i
        nodeboun(i)=nk
        xboun(i)=0.d0
        exit
      enddo
!
!     linear MPC
!
      nmpc=nmpc+1
      if(nmpc.gt.nmpc_) then
        write(*,*) '*ERROR in shellrotaxis: increase nmpc_'
        call exit(201)
      endif
      labmpc(nmpc)='                    '
      ipompc(nmpc)=mpcfree
      idof=8*(n(1)-1)+1
      call nident(ikmpc,idof,nmpc-1,id)
      do j=nmpc,id+2,-1
        ikmpc(j)=ikmpc(j-1)
        ilmpc(j)=ilmpc(j-1)
      enddo
      ikmpc(id+1)=idof
      ilmpc(id+1)=nmpc
      do l=1,3
        if((l.eq.2).and.(dabs(c(2)).lt.1.d-10)) cycle
        nodempc(1,mpcfree)=n(l)
        nodempc(2,mpcfree)=1
        coefmpc(mpcfree)=c(l)
        mpcfreeold=mpcfree
        mpcfree=nodempc(3,mpcfree)
        if(mpcfree.eq.0) then
          write(*,*) '*ERROR in shellrotaxis: increase memmpc_'
          call exit(201)
        endif
      enddo
      nodempc(3,mpcfreeold)=0
!
      nodeangle(1)=n(3)
      nodeangle(2)=n(2)
!
      return
      end
