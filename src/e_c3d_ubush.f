      subroutine e_c3d_ubush(co,kon,ipkon,lakonl,s,sm,ff,nelem,
     &     ielorien,norien,orab,ielprop,prop,mi,vold,nope)
!
!     Two-node six-degree-of-freedom bushing.
!     USER SECTION constants: kx, ky, kz, krx, kry, krz.
!     In NLGEOM the element uses an objective energy in a frame attached
!     to node 1 and a logarithmic relative rotation. Its tangent is the
!     numerical Hessian with respect to the solver's spatial increments.
!
      implicit none
!
      character*8 lakonl
      integer mi(*),kon(*),ipkon(*),nelem,ielorien(mi(3),*),norien,
     &     ielprop(*),nope,index,iorien,i,j,k,group,nlgeom,
     &     sgn1,sgn2,indexe,node1,node2
      logical coincident
      real*8 co(3,*),s(60,60),sm(60,60),ff(60),orab(7,*),
     &     prop(*),axes(3,3),x0(3,2),qbase(6,2),kval(6),
     &     dx,scale,tol,value,tangent(12,12)
      real*8 vold(0:mi(2),*)
!
      nope=2
      indexe=ipkon(nelem)
      node1=kon(indexe+1)
      node2=kon(indexe+2)
      do j=1,12
        ff(j)=0.d0
        do i=1,12
          s(i,j)=0.d0
          sm(i,j)=0.d0
        enddo
      enddo
!
      index=ielprop(nelem)
      do i=1,6
        kval(i)=prop(index+i)
      enddo
      do i=1,3
        x0(i,1)=co(i,node1)
        x0(i,2)=co(i,node2)
      enddo
      iorien=0
      if(norien.gt.0) iorien=max(0,ielorien(1,nelem))
      call ubush_axes(x0(:,1),iorien,orab,axes)
!
      do i=1,6
        qbase(i,1)=vold(i,node1)
        qbase(i,2)=vold(i,node2)
      enddo
      call ccx_element_state_get_nlgeom(nlgeom)
      if(nlgeom.eq.1) then
        call ubush_hessian(x0,qbase,axes,kval,tangent)
        do i=1,12
          do j=1,12
            s(i,j)=tangent(i,j)
          enddo
        enddo
      else
        coincident=.true.
        do i=1,3
          dx=x0(i,2)-x0(i,1)
          scale=max(1.d0,dabs(x0(i,1)),dabs(x0(i,2)))
          tol=1.d-10*scale
          if(dabs(dx).gt.tol) coincident=.false.
        enddo
        if(coincident) then
          do group=0,3,3
            do i=1,3
              do j=1,3
                value=0.d0
                do k=1,3
                  value=value+kval(group+k)*axes(i,k)*axes(j,k)
                enddo
                do sgn1=1,2
                  do sgn2=1,2
                    if(sgn1.eq.sgn2) then
                      dx=1.d0
                    else
                      dx=-1.d0
                    endif
                    s(group+i+6*(sgn1-1),group+j+6*(sgn2-1))=
     &                   dx*value
                  enddo
                enddo
              enddo
            enddo
          enddo
        else
!
!         Use the zero-state tangent of the same objective energy so a
!         linear run is the initial-tangent counterpart of NLGEOM.
!
          qbase(:,:)=0.d0
          call ubush_hessian(x0,qbase,axes,kval,tangent)
          do i=1,12
            do j=1,12
              s(i,j)=tangent(i,j)
            enddo
          enddo
        endif
      endif
      return
      end
!
!     Return the local-to-global orientation at the initial position.
!
      subroutine ubush_axes(x,iorien,orab,axes)
      implicit none
      integer i,j,iorien
      real*8 x(3),orab(7,*),axes(3,3)
      if(iorien.gt.0) then
        call transformatrix(orab(1,iorien),x,axes)
      else
        axes(:,:)=0.d0
        do i=1,3
          axes(i,i)=1.d0
        enddo
      endif
      return
      end
!
!     Objective bushing energy. Rotational increments are spatial, matching
!     the multiplicative update used by add_shell: R_new=exp(dtheta)*R_old.
!
      subroutine ubush_energy(x0,qbase,axes,kval,delta,energy)
      implicit none
      integer i
      real*8 x0(3,2),qbase(6,2),axes(3,3),kval(6),delta(12),
     &     energy,xc(3,2),ra0(3,3),rb0(3,3),dra(3,3),drb(3,3),
     &     ra(3,3),rb(3,3),frame(3,3),rel(3,3),dlocal(3),
     &     phi(3),rva(3),rvb(3),dtheta(3)
      do i=1,3
        xc(i,1)=x0(i,1)+qbase(i,1)+delta(i)
        xc(i,2)=x0(i,2)+qbase(i,2)+delta(i+6)
      enddo
      rva(:)=qbase(4:6,1)
      rvb(:)=qbase(4:6,2)
      call rotationvectorinv(ra0,rva)
      call rotationvectorinv(rb0,rvb)
      dtheta(:)=delta(4:6)
      call rotationvectorinv(dra,dtheta)
      dtheta(:)=delta(10:12)
      call rotationvectorinv(drb,dtheta)
      ra=matmul(dra,ra0)
      rb=matmul(drb,rb0)
      frame=matmul(ra,axes)
      dlocal=matmul(transpose(frame),xc(:,2)-xc(:,1))
     &       -matmul(transpose(axes),x0(:,2)-x0(:,1))
      rel=matmul(matmul(transpose(axes),matmul(transpose(ra),rb)),
     &     axes)
      call rotationvector(rel,phi)
      energy=0.5d0*(kval(1)*dlocal(1)**2+
     &     kval(2)*dlocal(2)**2+kval(3)*dlocal(3)**2+
     &     kval(4)*phi(1)**2+kval(5)*phi(2)**2+
     &     kval(6)*phi(3)**2)
      return
      end
!
!     Numerical gradient and symmetric Hessian of the objective energy.
!
      subroutine ubush_hessian(x0,qbase,axes,kval,tangent)
      implicit none
      integer i,j
      real*8 x0(3,2),qbase(6,2),axes(3,3),kval(6),tangent(12,12),
     &     h(12),delta(12),energy,eplus,eminus,
     &     epp,epm,emp,emm,span
      span=sqrt(sum((x0(:,2)-x0(:,1))**2))
      do i=1,12
        if(mod(i-1,6).lt.3) then
          h(i)=1.d-5*max(1.d0,span,
     &         abs(qbase(mod(i-1,6)+1,(i-1)/6+1)))
        else
          h(i)=1.d-5*max(1.d0,abs(qbase(mod(i-1,6)+1,
     &         (i-1)/6+1)))
        endif
      enddo
      delta(:)=0.d0
      call ubush_energy(x0,qbase,axes,kval,delta,energy)
      tangent(:,:)=0.d0
      do i=1,12
        delta(i)=h(i)
        call ubush_energy(x0,qbase,axes,kval,delta,eplus)
        delta(i)=-h(i)
        call ubush_energy(x0,qbase,axes,kval,delta,eminus)
        delta(i)=0.d0
        tangent(i,i)=(eplus-2.d0*energy+eminus)/(h(i)**2)
      enddo
      do i=1,12
        do j=i+1,12
          delta(i)=h(i)
          delta(j)=h(j)
          call ubush_energy(x0,qbase,axes,kval,delta,epp)
          delta(j)=-h(j)
          call ubush_energy(x0,qbase,axes,kval,delta,epm)
          delta(i)=-h(i)
          delta(j)=h(j)
          call ubush_energy(x0,qbase,axes,kval,delta,emp)
          delta(j)=-h(j)
          call ubush_energy(x0,qbase,axes,kval,delta,emm)
          delta(i)=0.d0
          delta(j)=0.d0
          tangent(i,j)=(epp-epm-emp+emm)/(4.d0*h(i)*h(j))
          tangent(j,i)=tangent(i,j)
        enddo
      enddo
      return
      end
!
      subroutine ubush_gradient(x0,qbase,axes,kval,force)
      implicit none
      integer i
      real*8 x0(3,2),qbase(6,2),axes(3,3),kval(6),force(12),
     &     h(12),delta(12),eplus,eminus,span
      span=sqrt(sum((x0(:,2)-x0(:,1))**2))
      do i=1,12
        if(mod(i-1,6).lt.3) then
          h(i)=1.d-5*max(1.d0,span,
     &         abs(qbase(mod(i-1,6)+1,(i-1)/6+1)))
        else
          h(i)=1.d-5
        endif
      enddo
      delta(:)=0.d0
      do i=1,12
        delta(i)=h(i)
        call ubush_energy(x0,qbase,axes,kval,delta,eplus)
        delta(i)=-h(i)
        call ubush_energy(x0,qbase,axes,kval,delta,eminus)
        delta(i)=0.d0
        force(i)=(eplus-eminus)/(2.d0*h(i))
      enddo
      return
      end
!
!     Add the UBUSH internal nodal forces to the global force array.
!
      subroutine resultsmech_ubush(co,kon,ipkon,nelem,v,fn,
     &     ielorien,norien,orab,ielprop,prop,mi,calcul_fn)
      implicit none
      integer mi(*),kon(*),ipkon(*),nelem,ielorien(mi(3),*),
     &     norien,ielprop(*),calcul_fn,indexe,node1,node2,
     &     index,iorien,i,j,nlgeom
      logical coincident
      real*8 co(3,*),v(0:mi(2),*),fn(0:mi(2),*),orab(7,*),
     &     prop(*),x0(3,2),qbase(6,2),axes(3,3),kval(6),force(12),
     &     dlocal(6),tangent(12,12),qflat(12),dx,scale,tol
      if(calcul_fn.ne.1) return
      indexe=ipkon(nelem)
      node1=kon(indexe+1)
      node2=kon(indexe+2)
      index=ielprop(nelem)
      do i=1,6
        kval(i)=prop(index+i)
      enddo
      do i=1,3
        x0(i,1)=co(i,node1)
        x0(i,2)=co(i,node2)
      enddo
      iorien=0
      if(norien.gt.0) iorien=max(0,ielorien(1,nelem))
      call ubush_axes(x0(:,1),iorien,orab,axes)
      do i=1,6
        qbase(i,1)=v(i,node1)
        qbase(i,2)=v(i,node2)
      enddo
      call ccx_element_state_get_nlgeom(nlgeom)
      if(nlgeom.eq.1) then
        call ubush_gradient(x0,qbase,axes,kval,force)
      else
        coincident=.true.
        do i=1,3
          dx=x0(i,2)-x0(i,1)
          scale=max(1.d0,dabs(x0(i,1)),dabs(x0(i,2)))
          tol=1.d-10*scale
          if(dabs(dx).gt.tol) coincident=.false.
        enddo
        if(.not.coincident) then
          qbase(:,:)=0.d0
          call ubush_hessian(x0,qbase,axes,kval,tangent)
          do i=1,6
            qflat(i)=v(i,node1)
            qflat(i+6)=v(i,node2)
          enddo
          do i=1,12
            force(i)=0.d0
            do j=1,12
              force(i)=force(i)+tangent(i,j)*qflat(j)
            enddo
          enddo
        else
        do i=1,3
          dlocal(i)=0.d0
          dlocal(i+3)=0.d0
          do j=1,3
            dlocal(i)=dlocal(i)+axes(j,i)*
     &           (qbase(j,2)-qbase(j,1))
            dlocal(i+3)=dlocal(i+3)+axes(j,i)*
     &           (qbase(j+3,2)-qbase(j+3,1))
          enddo
          dlocal(i)=dlocal(i)*kval(i)
          dlocal(i+3)=dlocal(i+3)*kval(i+3)
        enddo
        do i=1,3
          force(i)=0.d0
          force(i+6)=0.d0
          force(i+3)=0.d0
          force(i+9)=0.d0
          do j=1,3
            force(i)=force(i)-axes(i,j)*dlocal(j)
            force(i+6)=force(i+6)+axes(i,j)*dlocal(j)
            force(i+3)=force(i+3)-axes(i,j)*dlocal(j+3)
            force(i+9)=force(i+9)+axes(i,j)*dlocal(j+3)
          enddo
        enddo
        endif
      endif
      do i=1,6
        fn(i,node1)=fn(i,node1)+force(i)
        fn(i,node2)=fn(i,node2)+force(i+6)
      enddo
      return
      end
