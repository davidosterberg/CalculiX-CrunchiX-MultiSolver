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
      subroutine distributingrotations(irefnode,impc1,ipompc,nodempc,
     &     coefmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,labmpc,co,ier)
!
!     couples the rotations (dofs 4 to 6) of the reference node of a
!     *DISTRIBUTING COUPLING to the coupling nodes. The nodes i and
!     their weights w_i are taken from the MPC impc1 for dof 1, the
!     MPCs for dofs 2 and 3 follow it. With the weighted centroid c,
!     r_i=x_i-c, W=sum w_i and A=sum w_i (r_i.r_i I - r_i r_i^T), the
!     reference rotation is the weighted least-squares mean rotation
!     (linearized, cf. RBE3):
!
!        theta = A^-1 sum w_i r_i x u_i
!
!     and the reference translation is the mean translation plus the
!     rotation of the offset d=x_ref-c:
!
!        W u_ref = sum w_i u_i + W theta x d
!
!     The translational MPCs get the offset terms; three linear MPCs
!     are added for the rotations. The dependent term of each rotation
!     MPC is the largest coefficient of a dof of a coupling node which
!     is not dependent yet. Valid for small rotations of the coupling
!     nodes.
!
      implicit none
!
      character*20 labmpc(*)
!
      integer irefnode,impc1,ipompc(*),nodempc(3,*),nmpc,nmpc_,mpcfree,
     &     ikmpc(*),ilmpc(*),ier,index,n,nu,i,j,k,m,l,node,ibest,mbest,
     &     idof,id,last,mpcfreeold
!
      integer,allocatable :: nodes(:)
!
      real*8 coefmpc(*),co(3,*),totweight,c(3),r(3),a(3,3),ainv(3,3),
     &     det,trace,d(3),e(3),rxe(3),bmax,best,coef,size,dnorm,
     &     cross(3)
!
      real*8,allocatable :: w(:),b(:,:,:)
!
!     number of terms in the MPC for dof 1 (the last one is the
!     reference node)
!
      n=0
      index=ipompc(impc1)
      do
        if(nodempc(1,index).ne.irefnode) n=n+1
        index=nodempc(3,index)
        if(index.eq.0) exit
      enddo
!
      allocate(nodes(n),w(n))
!
!     unique coupling nodes with accumulated weights
!
      nu=0
      totweight=0.d0
      index=ipompc(impc1)
      do
        node=nodempc(1,index)
        if(node.ne.irefnode) then
          do i=1,nu
            if(nodes(i).eq.node) exit
          enddo
          if(i.gt.nu) then
            nu=nu+1
            nodes(nu)=node
            w(nu)=0.d0
          endif
          w(i)=w(i)+coefmpc(index)
          totweight=totweight+coefmpc(index)
        endif
        index=nodempc(3,index)
        if(index.eq.0) exit
      enddo
!
      if(totweight.le.0.d0) then
        write(*,*) '*ERROR reading *DISTRIBUTING COUPLING:'
        write(*,*) '       the sum of the weights must be positive'
        write(*,*) '       for the coupling of the rotations'
        ier=1
        deallocate(nodes,w)
        return
      endif
!
!     weighted centroid and inertia-type matrix A
!
      do j=1,3
        c(j)=0.d0
        do i=1,nu
          c(j)=c(j)+w(i)*co(j,nodes(i))
        enddo
        c(j)=c(j)/totweight
      enddo
!
      do j=1,3
        do k=1,3
          a(j,k)=0.d0
        enddo
      enddo
      size=0.d0
      do i=1,nu
        do j=1,3
          r(j)=co(j,nodes(i))-c(j)
        enddo
        dnorm=r(1)**2+r(2)**2+r(3)**2
        size=max(size,dsqrt(dnorm))
        do j=1,3
          do k=1,3
            a(j,k)=a(j,k)-w(i)*r(j)*r(k)
          enddo
          a(j,j)=a(j,j)+w(i)*dnorm
        enddo
      enddo
!
!     inverse of A; the coupling nodes must not be collinear
!
      ainv(1,1)=a(2,2)*a(3,3)-a(2,3)*a(3,2)
      ainv(1,2)=a(1,3)*a(3,2)-a(1,2)*a(3,3)
      ainv(1,3)=a(1,2)*a(2,3)-a(1,3)*a(2,2)
      ainv(2,1)=a(2,3)*a(3,1)-a(2,1)*a(3,3)
      ainv(2,2)=a(1,1)*a(3,3)-a(1,3)*a(3,1)
      ainv(2,3)=a(1,3)*a(2,1)-a(1,1)*a(2,3)
      ainv(3,1)=a(2,1)*a(3,2)-a(2,2)*a(3,1)
      ainv(3,2)=a(1,2)*a(3,1)-a(1,1)*a(3,2)
      ainv(3,3)=a(1,1)*a(2,2)-a(1,2)*a(2,1)
      det=a(1,1)*ainv(1,1)+a(1,2)*ainv(2,1)+a(1,3)*ainv(3,1)
      trace=a(1,1)+a(2,2)+a(3,3)
      if((trace.le.0.d0).or.(det.le.1.d-10*(trace/3.d0)**3)) then
        write(*,*) '*ERROR reading *DISTRIBUTING COUPLING:'
        write(*,*) '       the coupling nodes lie on a line or in a'
        write(*,*) '       point; the rotations of the reference'
        write(*,*) '       node',irefnode,' are not determined;'
        write(*,*) '       use DOF=3 to couple the translations only'
        ier=1
        deallocate(nodes,w)
        return
      endif
      do j=1,3
        do k=1,3
          ainv(j,k)=ainv(j,k)/det
        enddo
      enddo
!
!     coefficients b(k,m,i) of u(nodes(i),m) in theta_k
!
      allocate(b(3,3,nu))
      bmax=0.d0
      do i=1,nu
        do j=1,3
          r(j)=co(j,nodes(i))-c(j)
        enddo
        do m=1,3
          do j=1,3
            e(j)=0.d0
          enddo
          e(m)=1.d0
          rxe(1)=r(2)*e(3)-r(3)*e(2)
          rxe(2)=r(3)*e(1)-r(1)*e(3)
          rxe(3)=r(1)*e(2)-r(2)*e(1)
          do k=1,3
            b(k,m,i)=w(i)*(ainv(k,1)*rxe(1)+ainv(k,2)*rxe(2)+
     &           ainv(k,3)*rxe(3))
            bmax=max(bmax,dabs(b(k,m,i)))
          enddo
        enddo
      enddo
!
!     offset terms in the translational MPCs: the coefficient of
!     theta_j in the MPC for dof m is W (e_j x d)_m
!
      do j=1,3
        d(j)=co(j,irefnode)-c(j)
      enddo
      dnorm=dsqrt(d(1)**2+d(2)**2+d(3)**2)
      if(dnorm.gt.1.d-10*max(size,1.d0)) then
        do m=1,3
!
!         last term of the MPC for dof m
!
          last=ipompc(impc1+m-1)
          do
            if(nodempc(3,last).eq.0) exit
            last=nodempc(3,last)
          enddo
          do j=1,3
            do l=1,3
              e(l)=0.d0
            enddo
            e(j)=1.d0
            cross(1)=e(2)*d(3)-e(3)*d(2)
            cross(2)=e(3)*d(1)-e(1)*d(3)
            cross(3)=e(1)*d(2)-e(2)*d(1)
            coef=totweight*cross(m)
            if(dabs(coef).le.1.d-12*totweight*dnorm) cycle
            if(mpcfree.eq.0) then
              write(*,*) '*ERROR reading *DISTRIBUTING COUPLING:'
              write(*,*) '       increase memmpc_'
              ier=1
              deallocate(nodes,w,b)
              return
            endif
            nodempc(3,last)=mpcfree
            last=mpcfree
            nodempc(1,last)=irefnode
            nodempc(2,last)=3+j
            coefmpc(last)=coef
            mpcfree=nodempc(3,last)
            nodempc(3,last)=0
          enddo
        enddo
      endif
!
!     rotational MPCs: sum b(k,m,i) u(nodes(i),m) - theta_k = 0
!
      do k=1,3
!
!       dependent term: largest coefficient of a free dof
!
        best=0.d0
        ibest=0
        mbest=0
        do i=1,nu
          do m=1,3
            if(dabs(b(k,m,i)).le.best) cycle
            idof=8*(nodes(i)-1)+m
            call nident(ikmpc,idof,nmpc,id)
            if(id.gt.0) then
              if(ikmpc(id).eq.idof) cycle
            endif
            best=dabs(b(k,m,i))
            ibest=i
            mbest=m
          enddo
        enddo
        if(best.le.1.d-8*bmax) then
          write(*,*) '*ERROR reading *DISTRIBUTING COUPLING:'
          write(*,*) '       no free degree of freedom left for the'
          write(*,*) '       rotation',3+k,' of reference node',
     &         irefnode
          ier=1
          deallocate(nodes,w,b)
          return
        endif
!
        idof=8*(nodes(ibest)-1)+mbest
        call nident(ikmpc,idof,nmpc,id)
        nmpc=nmpc+1
        if(nmpc.gt.nmpc_) then
          write(*,*) '*ERROR reading *DISTRIBUTING COUPLING:'
          write(*,*) '       increase nmpc_'
          ier=1
          deallocate(nodes,w,b)
          return
        endif
        ipompc(nmpc)=mpcfree
        labmpc(nmpc)='                    '
        do j=nmpc,id+2,-1
          ikmpc(j)=ikmpc(j-1)
          ilmpc(j)=ilmpc(j-1)
        enddo
        ikmpc(id+1)=idof
        ilmpc(id+1)=nmpc
!
        do l=0,3*nu
          if(l.eq.0) then
            i=ibest
            m=mbest
          else
            i=(l-1)/3+1
            m=l-3*(i-1)
            if((i.eq.ibest).and.(m.eq.mbest)) cycle
            if(dabs(b(k,m,i)).le.1.d-14*bmax) cycle
          endif
          if(mpcfree.eq.0) then
            write(*,*) '*ERROR reading *DISTRIBUTING COUPLING:'
            write(*,*) '       increase memmpc_'
            ier=1
            deallocate(nodes,w,b)
            return
          endif
          nodempc(1,mpcfree)=nodes(i)
          nodempc(2,mpcfree)=m
          coefmpc(mpcfree)=b(k,m,i)
          mpcfree=nodempc(3,mpcfree)
        enddo
        if(mpcfree.eq.0) then
          write(*,*) '*ERROR reading *DISTRIBUTING COUPLING:'
          write(*,*) '       increase memmpc_'
          ier=1
          deallocate(nodes,w,b)
          return
        endif
        nodempc(1,mpcfree)=irefnode
        nodempc(2,mpcfree)=3+k
        coefmpc(mpcfree)=-1.d0
        mpcfreeold=mpcfree
        mpcfree=nodempc(3,mpcfree)
        nodempc(3,mpcfreeold)=0
      enddo
!
      deallocate(nodes,w,b)
!
      return
      end
