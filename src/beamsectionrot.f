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
      subroutine beamsectionrot(p,y,aa,iload,c,phi)
!
!     component phi about the axis aa of the rotation of a beam
!     section and its derivatives c with respect to the displacements
!     of the four corner nodes of the section
!
!     The section rotation is the rotation matrix R which maps the
!     undeformed corner positions p_i as closely as possible (least
!     squares) onto the deformed positions y_i, i.e.
!
!         sum_i (r_i x y_i) = 0,   r_i=R.p_i                     (1)
!
!     psi is the rotation vector of R and phi=aa.psi. The variation
!     of (1) for a small extra rotation dw and displacements du_i is
!
!         K.dw = sum_i (r_i x du_i),
!         K = sum_i [(r_i.y_i)*I-r_i y_i^T]                      (2)
!
!     so that dphi = b.dw = sum_i [(K^(-1).b) x r_i].du_i.
!
!     For small rotations R=I, K is the matrix of second moments of
!     the corner nodes and phi is linear in aa: any axis can be used,
!     not only an axis of symmetry of the section.
!
!     INPUT:
!
!     p(3,1..4)          undeformed position of the corner nodes
!                        relative to their center of gravity
!     y(3,1..4)          deformed position of the corner nodes
!                        relative to their center of gravity
!     aa(3)              unit vector along the rotation axis
!     iload              0: phi is prescribed (or linear calculation)
!                        1: phi is loaded by a moment
!
!     OUTPUT:
!
!     c(3,1..4)          derivative of phi w.r.t. the displacements
!     phi                actual value of phi (radians)
!
      implicit none
!
      integer iload,i,j,k,iter,ipiv(3),info
!
      real*8 p(3,4),y(3,4),aa(3),c(3,4),phi,r(3,4),rot(3,3),dr(3,3),
     &     ak(3,3),b(3),dw(3),psi(3),v(3),th,eta,dd,ry
!
      do i=1,3
        do j=1,3
          rot(i,j)=0.d0
        enddo
        rot(i,i)=1.d0
      enddo
!
!     iterating to satisfy (1), starting from R=I
!
      do iter=1,50
        do i=1,4
          do j=1,3
            r(j,i)=rot(j,1)*p(1,i)+rot(j,2)*p(2,i)+rot(j,3)*p(3,i)
          enddo
        enddo
!
        do j=1,3
          dw(j)=0.d0
          do k=1,3
            ak(j,k)=0.d0
          enddo
        enddo
        do i=1,4
          ry=r(1,i)*y(1,i)+r(2,i)*y(2,i)+r(3,i)*y(3,i)
          dw(1)=dw(1)+r(2,i)*y(3,i)-r(3,i)*y(2,i)
          dw(2)=dw(2)+r(3,i)*y(1,i)-r(1,i)*y(3,i)
          dw(3)=dw(3)+r(1,i)*y(2,i)-r(2,i)*y(1,i)
          do j=1,3
            do k=1,3
              ak(j,k)=ak(j,k)-r(j,i)*y(k,i)
            enddo
            ak(j,j)=ak(j,j)+ry
          enddo
        enddo
!
!       converged: ak is the matrix K in (2)
!
        dd=ak(1,1)+ak(2,2)+ak(3,3)
        if((dabs(dw(1))+dabs(dw(2))+dabs(dw(3)).le.1.d-14*dabs(dd))
     &       .or.(iter.eq.50)) exit
!
!       correction of the rotation. The second moments of the
!       rotated undeformed section are used here: they are positive
!       definite for any deformation
!
        do j=1,3
          do k=1,3
            ak(j,k)=0.d0
          enddo
        enddo
        do i=1,4
          ry=r(1,i)**2+r(2,i)**2+r(3,i)**2
          do j=1,3
            do k=1,3
              ak(j,k)=ak(j,k)-r(j,i)*r(k,i)
            enddo
            ak(j,j)=ak(j,j)+ry
          enddo
        enddo
        call dgesv(3,1,ak,3,ipiv,dw,3,info)
        if(info.ne.0) then
          write(*,*) '*ERROR in beamsectionrot: the corner nodes'
          write(*,*) '       of a beam section lie on one line'
          call exit(201)
        endif
        call rotationvectorinv(dr,dw)
        do k=1,3
          do j=1,3
            v(j)=dr(j,1)*rot(1,k)+dr(j,2)*rot(2,k)+dr(j,3)*rot(3,k)
          enddo
          do j=1,3
            rot(j,k)=v(j)
          enddo
        enddo
      enddo
!
!     rotation vector (from sine and cosine: accurate for small
!     angles; the angle has to be smaller than pi)
!
      psi(1)=(rot(3,2)-rot(2,3))/2.d0
      psi(2)=(rot(1,3)-rot(3,1))/2.d0
      psi(3)=(rot(2,1)-rot(1,2))/2.d0
      dd=dsqrt(psi(1)**2+psi(2)**2+psi(3)**2)
      th=datan2(dd,(rot(1,1)+rot(2,2)+rot(3,3)-1.d0)/2.d0)
      if(dd.gt.1.d-20) then
        do j=1,3
          psi(j)=psi(j)*th/dd
        enddo
      endif
      phi=aa(1)*psi(1)+aa(2)*psi(2)+aa(3)*psi(3)
!
!     A moment about aa has to give corner forces with the resulting
!     moment aa: b=aa. If phi is prescribed the derivative of phi is
!     needed: b=T^(-T).aa, where dw=T.dpsi:
!     b=aa+(psi x aa)/2+eta*(psi x (psi x aa))
!
      do j=1,3
        b(j)=aa(j)
      enddo
      if((iload.eq.0).and.(th.gt.0.d0)) then
        if(th.gt.1.d-3) then
          eta=(1.d0-th/(2.d0*dtan(th/2.d0)))/th**2
        else
          eta=1.d0/12.d0
        endif
        v(1)=psi(2)*aa(3)-psi(3)*aa(2)
        v(2)=psi(3)*aa(1)-psi(1)*aa(3)
        v(3)=psi(1)*aa(2)-psi(2)*aa(1)
        b(1)=b(1)+v(1)/2.d0+eta*(psi(2)*v(3)-psi(3)*v(2))
        b(2)=b(2)+v(2)/2.d0+eta*(psi(3)*v(1)-psi(1)*v(3))
        b(3)=b(3)+v(3)/2.d0+eta*(psi(1)*v(2)-psi(2)*v(1))
      endif
!
      call dgesv(3,1,ak,3,ipiv,b,3,info)
      if(info.ne.0) then
        write(*,*) '*ERROR in beamsectionrot: the rotation of a'
        write(*,*) '       beam section cannot be determined'
        call exit(201)
      endif
!
      do i=1,4
        c(1,i)=b(2)*r(3,i)-b(3)*r(2,i)
        c(2,i)=b(3)*r(1,i)-b(1)*r(3,i)
        c(3,i)=b(1)*r(2,i)-b(2)*r(1,i)
      enddo
!
      return
      end
