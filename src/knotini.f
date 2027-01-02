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
      subroutine knotini(idepnodes,ndepnodes,idim,irefnode,irotnode,
     &     iexpnode,e1,t1,co,vold,mi,labmpc,ipompc,nodempc,nmpc)
!     
!     a knot is created in a step in which the section may already be
!     displaced: determines the start values of the knot
!     - translation: vold(1..3,irefnode)
!     - rotation vector: vold(1..3,irotnode)
!     - expansion: vold(1..3,iexpnode)
!     such that the knot MPC's (cf. nonlinmpc.f)
!     
!     u(node)=u(irefnode)+(R.U-I).(x(node)-x(irefnode))
!     
!     reproduce the actual displacements of the section. R is the
!     rotation matrix, U the right stretch tensor:
!     
!     idim=2 (plane section), local axes e1 and e2, normal t1:
!     U=t1*t1+u11*e1*e1+u22*e2*e2+u12*(e1*e2+e2*e1);
!     vold(1..3,iexpnode)=(u12,u11-1,u22-1); the knot MPC's are marked
!     with an S in position 6 of the label. (Without mark the values
!     are an angle and two principal values, cf. nonlinmpc.f. These
!     cannot be used here since the angle is not defined for u11=u22,
!     u12=0. gen3dboun.f converts and marks the other plane knots at
!     the start of a nonlinear dynamic step)
!     
!     else (uniform expansion): U=alpha*I; 
!     vold(1,iexpnode)=alpha-1
!     
!     the nodes of a section lie in a plane (beams) or on a line
!     (shells). Therefore, they only determine the deformation
!     gradient F=R.U within this plane or along this line; normal to it
!     there is no stretch, i.e. the normal is only rotated
!     
      implicit none
!     
      character*20 labmpc(*)
!     
      integer idepnodes(*),ndepnodes,idim,irefnode,irotnode,iexpnode,
     &     mi(*),i,j,k,l,node(4),nnodes,ipompc(*),
     &     nodempc(3,*),nmpc,index
!     
      real*8 e1(3),t1(3),co(3,*),vold(0:mi(2),*),q(3),w(3),a(3,3),
     &     f(3,3),r(3,3),x(3),y(3),x1,x2,x3,s1,s2,s12,c11,c12,c22,det,
     &     tr,dd,u11,u12,u22,umean,alpha,s,c,rot(3),
     &     qu(4),dmax
!     
      do l=1,3
        vold(l,irefnode)=0.d0
        vold(l,irotnode)=0.d0
        vold(l,iexpnode)=0.d0
      enddo
!     
!     nodes describing the section. Beams: the corner nodes 1..4; the
!     middle nodes 5..8 do not belong to the expanded element if the
!     beam node is a middle node or if the element is linear. Shells:
!     the bottom and top node
!     
      if(ndepnodes.eq.3) then
        nnodes=2
        node(1)=idepnodes(1)
        node(2)=idepnodes(3)
      else
        nnodes=4
        do k=1,4
          node(k)=idepnodes(k)
        enddo
      endif
!     
!     no displacements (e.g. first step): the start values are zero.
!     All nodes have to be checked: the mean displacement is also zero
!     if the section rotates about its center
!     
      dmax=0.d0
      do k=1,nnodes
        do l=1,3
          dmax=max(dmax,dabs(vold(l,node(k))))
        enddo
      enddo
!     
!     marking the MPC's of this knot (these are the last ones)
!     
      do i=nmpc,1,-1
        if(labmpc(i)(1:4).ne.'KNOT') exit
        index=nodempc(3,ipompc(i))
        if(nodempc(1,index).ne.irefnode) exit
        if(idim.eq.2) then
          labmpc(i)(6:6)='S'
          nodempc(2,nodempc(3,index))=1
        endif
      enddo
!     
      if(dmax.lt.1.d-20) return
!     
!     center of the section and its displacement
!     
      do l=1,3
        q(l)=0.d0
        w(l)=0.d0
        do k=1,nnodes
          q(l)=q(l)+co(l,node(k))
          w(l)=w(l)+vold(l,node(k))
        enddo
        q(l)=q(l)/nnodes
        w(l)=w(l)/nnodes
      enddo
!     
      if(nnodes.eq.2) then
!     
!     shell: line x before and line y after deformation. The rotation
!     about the line is not known: the smallest rotation from x to y
!     is taken
!     
        do l=1,3
          x(l)=co(l,node(2))-co(l,node(1))
          y(l)=x(l)+vold(l,node(2))-vold(l,node(1))
        enddo
        c=x(1)*y(1)+x(2)*y(2)+x(3)*y(3)
        rot(1)=x(2)*y(3)-x(3)*y(2)
        rot(2)=x(3)*y(1)-x(1)*y(3)
        rot(3)=x(1)*y(2)-x(2)*y(1)
        s=dsqrt(rot(1)**2+rot(2)**2+rot(3)**2)
        if(s.gt.0.d0) then
          do l=1,3
            rot(l)=datan2(s,c)*rot(l)/s
          enddo
        endif
        alpha=dsqrt((y(1)**2+y(2)**2+y(3)**2)/
     &       (x(1)**2+x(2)**2+x(3)**2))
!     
!     irefnode is not in the middle if the shell has an offset
!     
        dd=((co(1,irefnode)-q(1))*x(1)+(co(2,irefnode)-q(2))*x(2)
     &       +(co(3,irefnode)-q(3))*x(3))/
     &       (x(1)**2+x(2)**2+x(3)**2)
        do l=1,3
          vold(l,irefnode)=w(l)+dd*(y(l)-x(l))
          vold(l,irotnode)=rot(l)
        enddo
        vold(1,iexpnode)=alpha-1.d0
        return
      endif
!     
!     beam: orthonormal basis a(*,1),a(*,2) in the plane of the
!     section, a(*,3) normal to it
!     
      if(idim.eq.2) then
        do l=1,3
          a(l,1)=e1(l)
          a(l,3)=t1(l)
        enddo
        a(1,2)=a(2,3)*a(3,1)-a(3,3)*a(2,1)
        a(2,2)=a(3,3)*a(1,1)-a(1,3)*a(3,1)
        a(3,2)=a(1,3)*a(2,1)-a(2,3)*a(1,1)
      else
        do l=1,3
          a(l,1)=co(l,node(2))-co(l,node(1))
          x(l)=co(l,node(4))-co(l,node(1))
        enddo
        a(1,3)=a(2,1)*x(3)-a(3,1)*x(2)
        a(2,3)=a(3,1)*x(1)-a(1,1)*x(3)
        a(3,3)=a(1,1)*x(2)-a(2,1)*x(1)
        do j=1,3,2
          dd=dsqrt(a(1,j)**2+a(2,j)**2+a(3,j)**2)
          do l=1,3
            a(l,j)=a(l,j)/dd
          enddo
        enddo
        a(1,2)=a(2,3)*a(3,1)-a(3,3)*a(2,1)
        a(2,2)=a(3,3)*a(1,1)-a(1,3)*a(3,1)
        a(3,2)=a(1,3)*a(2,1)-a(2,3)*a(1,1)
      endif
!     
!     images f(*,1) and f(*,2) of a(*,1) and a(*,2): least squares
!     solution of y=f(*,1)*x1+f(*,2)*x2 in the corner nodes
!     
      s1=0.d0
      s2=0.d0
      s12=0.d0
      do l=1,3
        do j=1,3
          f(l,j)=0.d0
        enddo
      enddo
      do k=1,nnodes
        do l=1,3
          x(l)=co(l,node(k))-q(l)
          y(l)=x(l)+vold(l,node(k))-w(l)
        enddo
        x1=x(1)*a(1,1)+x(2)*a(2,1)+x(3)*a(3,1)
        x2=x(1)*a(1,2)+x(2)*a(2,2)+x(3)*a(3,2)
        s1=s1+x1*x1
        s2=s2+x2*x2
        s12=s12+x1*x2
        do l=1,3
          f(l,1)=f(l,1)+x1*y(l)
          f(l,2)=f(l,2)+x2*y(l)
        enddo
      enddo
      det=s1*s2-s12*s12
      do l=1,3
        x(l)=(s2*f(l,1)-s12*f(l,2))/det
        f(l,2)=(s1*f(l,2)-s12*f(l,1))/det
        f(l,1)=x(l)
      enddo
!     
!     stretch tensor in the plane of the section: U=sqrt(C), C=F^T.F.
!     For a 2x2-matrix: U=(C+sqrt(det(C))*I)/tr(U)
!     with tr(U)=sqrt(tr(C)+2*sqrt(det(C)))
!     
      c11=f(1,1)**2+f(2,1)**2+f(3,1)**2
      c22=f(1,2)**2+f(2,2)**2+f(3,2)**2
      c12=f(1,1)*f(1,2)+f(2,1)*f(2,2)+f(3,1)*f(3,2)
      det=dsqrt(c11*c22-c12*c12)
      tr=dsqrt(c11+c22+2.d0*det)
      u11=(c11+det)/tr
      u22=(c22+det)/tr
      u12=c12/tr
!     
!     rotated basis: R.a(*,1), R.a(*,2) (columns of F.U**(-1)) and
!     R.a(*,3)=R.a(*,1) x R.a(*,2)
!     
      do l=1,3
        x(l)=(u22*f(l,1)-u12*f(l,2))/det
        f(l,2)=(u11*f(l,2)-u12*f(l,1))/det
        f(l,1)=x(l)
      enddo
      f(1,3)=f(2,1)*f(3,2)-f(3,1)*f(2,2)
      f(2,3)=f(3,1)*f(1,2)-f(1,1)*f(3,2)
      f(3,3)=f(1,1)*f(2,2)-f(2,1)*f(1,2)
!     
      do i=1,3
        do j=1,3
          r(i,j)=f(i,1)*a(j,1)+f(i,2)*a(j,2)+f(i,3)*a(j,3)
        enddo
      enddo
!     
!     rotation vector (length smaller than or equal to pi) from R by
!     means of the quaternion qu; to avoid cancellation its largest
!     component, in position i, is determined first
!     
      qu(1)=1.d0+r(1,1)-r(2,2)-r(3,3)
      qu(2)=1.d0-r(1,1)+r(2,2)-r(3,3)
      qu(3)=1.d0-r(1,1)-r(2,2)+r(3,3)
      qu(4)=1.d0+r(1,1)+r(2,2)+r(3,3)
      i=1
      do j=2,4
        if(qu(j).gt.qu(i)) i=j
      enddo
      if(i.eq.4) then
        qu(1)=r(3,2)-r(2,3)
        qu(2)=r(1,3)-r(3,1)
        qu(3)=r(2,1)-r(1,2)
      else
        j=mod(i,3)+1
        k=mod(j,3)+1
        qu(j)=r(i,j)+r(j,i)
        qu(k)=r(i,k)+r(k,i)
        qu(4)=r(k,j)-r(j,k)
        if(qu(4).lt.0.d0) then
          do l=1,4
            qu(l)=-qu(l)
          enddo
        endif
      endif
      s=dsqrt(qu(1)**2+qu(2)**2+qu(3)**2)
      if(s.gt.0.d0) then
        do l=1,3
          rot(l)=2.d0*datan2(s,qu(4))*qu(l)/s
        enddo
      else
        do l=1,3
          rot(l)=0.d0
        enddo
      endif
!     
!     expansion values
!     
      umean=(u11+u22)/2.d0
      if(idim.eq.2) then
        vold(1,iexpnode)=u12
        vold(2,iexpnode)=u11-1.d0
        vold(3,iexpnode)=u22-1.d0
      else
        vold(1,iexpnode)=umean-1.d0
      endif
!     
!     translation of irefnode; it does not coincide with the center of
!     the section if the beam has an offset
!     
      do l=1,3
        x(l)=co(l,irefnode)-q(l)
      enddo
      x1=x(1)*a(1,1)+x(2)*a(2,1)+x(3)*a(3,1)
      x2=x(1)*a(1,2)+x(2)*a(2,2)+x(3)*a(3,2)
      x3=x(1)*a(1,3)+x(2)*a(2,3)+x(3)*a(3,3)
      if(idim.eq.2) then
        s1=u11*x1+u12*x2
        s2=u12*x1+u22*x2
      else
        s1=umean*x1
        s2=umean*x2
        x3=umean*x3
      endif
      do l=1,3
        vold(l,irefnode)=w(l)-x(l)+f(l,1)*s1+f(l,2)*s2+f(l,3)*x3
        vold(l,irotnode)=rot(l)
      enddo
!     
      return
      end
