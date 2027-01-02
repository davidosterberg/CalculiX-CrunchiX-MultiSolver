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
      subroutine shellrotmpc(e1,nodeangle,node,idirref,nodesec,co,
     &     ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,mpcfree,ikmpc,
     &     ilmpc,nk,nk_,nodeboun,ndirboun,ikboun,ilboun,nboun,nboun_,
     &     xboun,typeboun,iperturb,vold,mi)
!
!     creates a mean rotation MPC about axis e1 in shell node node;
!     nodesec(1..3) are the nodes of the expanded shell through the
!     thickness. e1 need not be a unit vector.
!
!     If the shell was already rotated in a previous step the angle
!     gets its actual value: a value prescribed in the present step
!     is reached gradually from there, without a jump.
!
!     OUTPUT:
!
!     nodeangle          node of the angle dof (1st dof); its
!                        coordinates are the axis of the MPC.
!                        0 if no MPC could be generated
!
      implicit none
!
      character*1 typeboun(*)
      character*20 labmpc(*),label
!
      integer mi(*),nodeangle,node,idirref,nodesec(3),ipompc(*),
     &     nodempc(3,*),nmpc,nmpc_,mpcfree,ikmpc(*),ilmpc(*),nk,nk_,
     &     nodeboun(*),ndirboun(*),ikboun(*),ilboun(*),nboun,nboun_,
     &     iperturb(*),ialeatoric,nnodes,nodeact,j,k
!
      real*8 e1(3),co(3,*),coefmpc(*),xboun(*),vold(0:mi(2),*),dd,
     &     aa(3),p(3),y(3),c1,c2
!
      ialeatoric=0
      dd=dsqrt(e1(1)*e1(1)+e1(2)*e1(2)+e1(3)*e1(3))
      do k=1,3
        aa(k)=e1(k)/dd
      enddo
!
!     specific label for mean rotations for beams and
!     shells
!
      label='MEANROTBS           '
      write(27,*) 'a MEAN ROTATION MPC was generated in node ',node
      write(27,*) '                about the axis (',
     &     aa(1),',',aa(2),',',aa(3),')'
      write(27,*)
!
      nnodes=0
      do j=3,1,-2
        nodeact=nodesec(j)
        do k=1,3
          nnodes=nnodes+1
          call usermpc(ipompc,nodempc,coefmpc,
     &         labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &         nk,nk_,nodeboun,ndirboun,ikboun,ilboun,
     &         nboun,nboun_,nnodes,nodeact,co,label,
     &         typeboun,iperturb,node,idirref,xboun,
     &         ialeatoric)
        enddo
      enddo
!
!     rotation value term
!
      nodeangle=nk+1
      do k=1,3
        co(k,nodeangle)=aa(k)
      enddo
      nodeact=nodeangle
      nnodes=nnodes+1
      call usermpc(ipompc,nodempc,coefmpc,
     &     labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &     nk,nk_,nodeboun,ndirboun,ikboun,ilboun,
     &     nboun,nboun_,nnodes,nodeact,co,label,
     &     typeboun,iperturb,node,idirref,xboun,
     &     ialeatoric)
!
!     inhomogeneous term
!
      nodeact=0
      call usermpc(ipompc,nodempc,coefmpc,
     &     labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &     nk,nk_,nodeboun,ndirboun,ikboun,ilboun,
     &     nboun,nboun_,nnodes,nodeact,co,label,
     &     typeboun,iperturb,node,idirref,xboun,
     &     ialeatoric)
!
      if(nodeact.eq.-1) then
        nodeangle=0
        return
      endif
!
!     actual angle: rotation about aa of the vector p through the
!     thickness into its deformed position y
!
      do k=1,3
        p(k)=co(k,nodesec(3))-co(k,nodesec(1))
        y(k)=p(k)+vold(k,nodesec(3))-vold(k,nodesec(1))
      enddo
      c1=p(1)*aa(1)+p(2)*aa(2)+p(3)*aa(3)
      c2=y(1)*aa(1)+y(2)*aa(2)+y(3)*aa(3)
      do k=1,3
        p(k)=p(k)-c1*aa(k)
        y(k)=y(k)-c2*aa(k)
      enddo
      c1=aa(1)*(p(2)*y(3)-p(3)*y(2))+aa(2)*(p(3)*y(1)-p(1)*y(3))+
     &     aa(3)*(p(1)*y(2)-p(2)*y(1))
      c2=p(1)*y(1)+p(2)*y(2)+p(3)*y(3)
      vold(1,nodeangle)=datan2(c1,c2)
!
      return
      end
