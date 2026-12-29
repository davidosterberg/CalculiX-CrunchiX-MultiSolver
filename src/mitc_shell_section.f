      subroutine mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,
     &     ielmat,ielorien,norien,orab,thick,coords,tm,nelem,
     &     sec,gd,df,rzf,xl,ql,rzl,gl)
!
!     constitutive data of the section of one native shell element: one
!     layer or a laminate, in the element axes tm (rows: local 1, local 2
!     and the shell normal). Layer 1 is at the bottom.
!
!     ielmat, ielorien: material and orientation per layer
!     thick(mi(3),*)  : layer thickness at the element nodes; laminates
!                       have a uniform thickness, so node 1 is used
!
!     sec(1:45)  in-plane moments q(3,3,k)=int(Q*x**k dx), k=0..4, with
!                x=z/h in [-1/2,1/2] and Q the plane-stress stiffness for
!                (e11,e22,g12). A=h*q0, B=h**2*q1, D=h**3*q2
!     sec(46:49) transverse shear stiffness/h for (g13,g23)
!     gd         mean in-plane shear modulus, for the drilling
!                stabilization
!     df(5,5,3)  stiffness at the bottom, the top and the midsurface for
!                (e11,e22,g12,g13,g23); the shear block is that of the
!                section, i.e. it yields the mean shear stress
!     rzf(3,3)   thickness strain e33=rzf(:,i).(e11,e22,g12) at these
!                places
!     xl(0:nlayer)     layer interfaces z/h, from the bottom
!     ql(3,3,nlayer)   plane-stress stiffness of the layers
!     rzl(3,nlayer)    thickness strain, like rzf
!     gl(2,2,0:nlayer) shear stresses (s13,s23) at the interfaces per mean
!                      shear stress (Q1,Q2)/h
!
      implicit none
!
      integer nelcon(2,*),ncmat_,ntmat_,mi(*),ielmat(*),ielorien(*),
     &     norien,nelem,nlayer,i,j,k,l,ig
!
      real*8 elcon(0:ncmat_,ntmat_,*),orab(7,*),thick(mi(3),*),
     &     coords(3),tm(3,3),sec(49),gd,df(5,5,3),rzf(3,3),h,z0,z1,
     &     xl(0:*),ql(3,3,*),rzl(3,*),gl(2,2,0:*),
     &     q(3,3),gt(2),rz(3),cs,sn,cs1,sn1,c,s,qe(3,3),qr(3,3),
     &     gs(2,2),r(2,2),t(3,3),qm(3,3,0:4),abd(6,6),bs(3,3),ds(3,3),
     &     cum(3,3),f(3,3),fl(2,2),g(2,2),cinv(2,2),sh(2,2),det,x,w,
     &     xg(3),wg(3)
!
      call mitc_layer_count(mi,ielmat,nlayer)
      h=0.d0
      do l=1,nlayer
        h=h+thick(l,1)
      enddo
!
      qm=0.d0
      abd=0.d0
      gd=0.d0
      z1=-0.5d0
      xl(0)=z1
      do l=1,nlayer
        z0=z1
        z1=z0+thick(l,1)/h
        if(l.eq.nlayer) z1=0.5d0
        call mitc_lamina(elcon,nelcon,ncmat_,ntmat_,ielmat(l),nelem,
     &       q,gt,rz)
        i=0
        if(norien.gt.0) i=max(0,ielorien(l))
        call mitc_lamina_axis(i,orab,coords,tm,cs,sn)
        if(l.eq.1) then
          cs1=cs
          sn1=sn
        endif
        gd=gd+q(3,3)*(z1-z0)
!
!       stiffness in element axes
!
        call mitc_strain_rotation(cs,sn,t)
        qe=matmul(transpose(t),matmul(q,t))
        qe=0.5d0*(qe+transpose(qe))
        do k=0,4
          qm(:,:,k)=qm(:,:,k)+qe*(z1**(k+1)-z0**(k+1))/dble(k+1)
        enddo
        rz=matmul(rz,t)
        xl(l)=z1
        ql(:,:,l)=qe
        rzl(:,l)=rz
        if(l.eq.1) then
          df(1:3,1:3,1)=qe
          rzf(:,1)=rz
        endif
        if(l.eq.nlayer) then
          df(1:3,1:3,2)=qe
          rzf(:,2)=rz
        endif
        if((z0.le.1.d-10).and.(z1.gt.1.d-10)) then
          df(1:3,1:3,3)=qe
          rzf(:,3)=rz
        endif
!
!       stiffness in the material axes of layer 1
!
        c=cs*cs1+sn*sn1
        s=sn*cs1-cs*sn1
        call mitc_strain_rotation(c,s,t)
        qr=matmul(transpose(t),matmul(q,t))
        abd(1:3,1:3)=abd(1:3,1:3)+qr*(z1-z0)
        abd(1:3,4:6)=abd(1:3,4:6)+qr*(z1**2-z0**2)/2.d0
        abd(4:6,4:6)=abd(4:6,4:6)+qr*(z1**3-z0**3)/3.d0
      enddo
      abd(4:6,1:3)=transpose(abd(1:3,4:6))
      sec(1:45)=reshape(qm,(/45/))
!
!     transverse shear stiffness: the shear stresses follow from in-plane
!     equilibrium, d(s13)/dz=-d(s11)/dx-d(s12)/dy etc., for the bending
!     moments M11(x) and M22(y) that balance the shear forces; the shear
!     strain energy then gives the flexibility. The axes of layer 1 make
!     the result independent of the element numbering.
!
      call mitc_invert(abd,6,nelem)
      bs=abd(1:3,4:6)
      ds=abd(4:6,4:6)
      xg=(/-dsqrt(0.6d0),0.d0,dsqrt(0.6d0)/)
      wg=(/5.d0,8.d0,5.d0/)/18.d0
      cum=0.d0
      fl=0.d0
      gl(:,:,0)=0.d0
      z1=-0.5d0
      do l=1,nlayer
        z0=z1
        z1=z0+thick(l,1)/h
        if(l.eq.nlayer) z1=0.5d0
        call mitc_lamina(elcon,nelcon,ncmat_,ntmat_,ielmat(l),nelem,
     &       q,gt,rz)
        i=0
        if(norien.gt.0) i=max(0,ielorien(l))
        call mitc_lamina_axis(i,orab,coords,tm,cs,sn)
        c=cs*cs1+sn*sn1
        s=sn*cs1-cs*sn1
        call mitc_strain_rotation(c,s,t)
        qr=matmul(transpose(t),matmul(q,t))
        r(1,:)=(/c,s/)
        r(2,:)=(/-s,c/)
        gs=0.d0
        gs(1,1)=1.d0/gt(1)
        gs(2,2)=1.d0/gt(2)
        cinv=matmul(transpose(r),matmul(gs,r))
        do ig=1,4
          x=z1
          if(ig.le.3) x=0.5d0*(z0+z1+xg(ig)*(z1-z0))
          f=cum+matmul(qr,bs*(x-z0)+ds*(x*x-z0*z0)/2.d0)
          g(1,1)=-f(1,1)
          g(1,2)=-f(3,2)
          g(2,1)=-f(3,1)
          g(2,2)=-f(2,2)
          if(ig.eq.4) then
            cum=f
            gl(:,:,l)=g
          else
            w=wg(ig)*(z1-z0)
            fl=fl+w*matmul(transpose(g),matmul(cinv,g))
          endif
        enddo
      enddo
      det=fl(1,1)*fl(2,2)-fl(1,2)*fl(2,1)
      sh(1,1)=fl(2,2)/det
      sh(2,2)=fl(1,1)/det
      sh(1,2)=-0.5d0*(fl(1,2)+fl(2,1))/det
      sh(2,1)=sh(1,2)
      r(1,:)=(/cs1,sn1/)
      r(2,:)=(/-sn1,cs1/)
      sh=matmul(transpose(r),matmul(sh,r))
      sh=0.5d0*(sh+transpose(sh))
      sec(46:49)=reshape(sh,(/4/))
      gl(:,:,nlayer)=0.d0
      do l=1,nlayer-1
        gl(:,:,l)=matmul(transpose(r),matmul(gl(:,:,l),r))
      enddo
      do i=1,3
        df(4:5,1:3,i)=0.d0
        df(1:3,4:5,i)=0.d0
        df(4:5,4:5,i)=sh
      enddo
!
      return
      end
!
      subroutine mitc_layer_count(mi,ielmat,nlayer)
!
!     number of layers of a native shell element
!
      implicit none
!
      integer mi(*),ielmat(*),nlayer
!
      nlayer=1
      do
        if(nlayer.ge.mi(3)) exit
        if(ielmat(nlayer+1).le.0) exit
        nlayer=nlayer+1
      enddo
!
      return
      end
!
      subroutine mitc_section_mass(rhcon,ntmat_,mi,ielmat,thick,nope,
     &     hn,rho,zcg,rrot)
!
!     hn(1:nope) total thickness at the nodes
!     rho        mean density
!     zcg        centre of mass above the midsurface, divided by h
!     rrot       rotary inertia about the centre of mass, divided by
!                rho*h**3/12 (1 for one layer)
!
      implicit none
!
      integer ntmat_,mi(*),ielmat(*),nope,nlayer,l,j
!
      real*8 rhcon(0:1,ntmat_,*),thick(mi(3),*),hn(*),rho,zcg,rrot,
     &     z0,z1,rl,r1,r2
!
      call mitc_layer_count(mi,ielmat,nlayer)
      do j=1,nope
        hn(j)=0.d0
        do l=1,nlayer
          hn(j)=hn(j)+thick(l,j)
        enddo
      enddo
      zcg=0.d0
      rrot=1.d0
      rho=rhcon(1,1,ielmat(1))
      if((nlayer.eq.1).or.(hn(1).le.0.d0)) return
!
      rho=0.d0
      r1=0.d0
      r2=0.d0
      z1=-0.5d0
      do l=1,nlayer
        z0=z1
        z1=z0+thick(l,1)/hn(1)
        rl=rhcon(1,1,ielmat(l))
        rho=rho+rl*(z1-z0)
        r1=r1+rl*(z1**2-z0**2)/2.d0
        r2=r2+rl*(z1**3-z0**3)/3.d0
      enddo
      if(rho.gt.0.d0) then
        zcg=r1/rho
        rrot=12.d0*(r2/rho-zcg*zcg)
      endif
!
      return
      end
!
      subroutine mitc_midsurface(nope,nelem,xr,hn,offset,xm,an)
!
!     nodes xm of the midsurface of a native shell and the normals an at
!     its corners: xm(i,:)=xr(i,:)-offset*hn(i)*an(:,i), xr: nodes. The
!     normals are shared by the elements of a smooth shell, see
!     mitc_normals.c, so that their midsurfaces fit together
!
      implicit none
!
      integer nope,nelem,found,i
!
      real*8 xr(nope,3),hn(*),offset,xm(nope,3),an(3,nope),dum,
     &     tm(3,3),tmg4(24,24),tmg3(18,18)
!
      call mitc_corner_normals(nelem,nope,an,dum,found)
      if(found.eq.0) then
        if(nope.eq.4) then
          call mitc4p_csys(xr,tm,tmg4)
        else
          call mitc3p_csys(xr,tm,tmg3)
        endif
        do i=1,nope
          an(:,i)=tm(3,:)
        enddo
      endif
      do i=1,nope
        xm(i,:)=xr(i,:)-offset*hn(i)*an(:,i)
      enddo
!
      return
      end
!
      subroutine mitc_arm_matrix(nope,arm,t)
!
!     displacements of points at the distance arm(:,i) from the nodes, for
!     small rotations: u+theta x arm = t*(u,theta)
!
      implicit none
!
      integer nope,i,b
!
      real*8 arm(3,nope),t(6*nope,6*nope)
!
      t=0.d0
      do i=1,6*nope
        t(i,i)=1.d0
      enddo
      do i=1,nope
        b=6*(i-1)
        t(b+1,b+5)=arm(3,i)
        t(b+1,b+6)=-arm(2,i)
        t(b+2,b+4)=-arm(3,i)
        t(b+2,b+6)=arm(1,i)
        t(b+3,b+4)=arm(2,i)
        t(b+3,b+5)=-arm(1,i)
      enddo
!
      return
      end
!
      subroutine mitc_arm_transform(nope,arm,k)
!
!     matrix k of the points at the arms, for the nodes
!
      implicit none
!
      integer nope
!
      real*8 arm(3,nope),k(6*nope,6*nope),t(6*nope,6*nope)
!
      if(maxval(dabs(arm)).eq.0.d0) return
      call mitc_arm_matrix(nope,arm,t)
      k=matmul(transpose(t),matmul(k,t))
!
      return
      end
!
      subroutine mitc_arm_state(nope,arm,ul,um,t)
!
!     like mitc_arm_matrix for finite rotations, with which the arms turn:
!     um=u+R(theta)*arm-arm and its derivative t
!
      implicit none
!
      integer nope,i,b
!
      real*8 arm(3,nope),ul(6*nope),um(6*nope),t(6*nope,6*nope),v(3),
     &     dv(3,3)
!
      call mitc_arm_matrix(nope,arm,t)
      um=ul
      if(maxval(dabs(arm)).eq.0.d0) return
      do i=1,nope
        b=6*(i-1)
        call mitc4p_director_state(arm(1,i),ul(b+4),v,dv)
        t(b+1:b+3,b+4:b+6)=dv
        um(b+1:b+3)=ul(b+1:b+3)+(v-arm(:,i))
      enddo
!
      return
      end
!
      subroutine mitc_arm_tangent(nope,arm,ul,fm,t,k)
!
!     tangent k of the points at the arms, for the nodes: t^T*k*t plus the
!     second derivative of the arms with the forces fm at these points
!
      implicit none
!
      integer nope,i,l,m,b
!
      real*8 arm(3,nope),ul(6*nope),fm(6*nope),t(6*nope,6*nope),
     &     k(6*nope,6*nope),hv(3,3,3)
!
      if(maxval(dabs(arm)).eq.0.d0) return
      k=matmul(transpose(t),matmul(k,t))
      do i=1,nope
        b=6*(i-1)
        call mitc4p_director_hessian(arm(1,i),ul(b+4),hv)
        do m=1,3
          do l=1,3
            k(b+3+l,b+3+m)=k(b+3+l,b+3+m)+
     &           dot_product(fm(b+1:b+3),hv(:,l,m))
          enddo
        enddo
      enddo
!
      return
      end
!
      subroutine mitc_inertia_load(nope,xr,arm,ucg,bodyfx,omx,p1,p2,mg,
     &     fb,kc)
!
!     nodal forces fb of body and centrifugal forces on the centre of mass
!     of the section and, for the centrifugal part, their derivative kc
!     with respect to the displacements of the centre of mass
!
!     xr(nope,3) nodes, arm(3,nope) from them to the centre of mass,
!     ucg(6*nope) displacements of the centre of mass (zero in a linear
!     analysis), mg(6*nope,6*nope) mass matrix about the centre of mass
!
      implicit none
!
      integer nope,i,j,k,l,m
!
      real*8 xr(nope,3),arm(3,nope),ucg(*),bodyfx(3),omx,p1(3),p2(3),
     &     mg(6*nope,6*nope),fb(6*nope),kc(6*nope,6*nope),
     &     acc(6*nope),q(3),pr(3,3)
!
      do k=1,3
        do l=1,3
          pr(k,l)=-omx*p2(k)*p2(l)
        enddo
        pr(k,k)=pr(k,k)+omx
      enddo
      acc=0.d0
      kc=0.d0
      do i=1,nope
        m=6*(i-1)
        do k=1,3
          q(k)=xr(i,k)+arm(k,i)+ucg(m+k)-p1(k)
        enddo
        acc(m+1:m+3)=bodyfx+matmul(pr,q)
        do j=1,nope
          l=6*(j-1)
          kc(m+1:m+3,l+1:l+3)=mg(m+1,l+1)*pr
        enddo
      enddo
      fb=matmul(mg,acc)
!
      return
      end
!
      subroutine mitc_current_mass(nope,tn,ul,mg)
!
!     mass matrix mg about the centre of mass for the additive rotation
!     vectors ul(6*(i-1)+4:6*i) of the nodes: the rotary inertia acts on
!     the velocity of the directors, d=R(theta)*tn. No change without
!     rotation.
!
      implicit none
!
      integer nope,i,j,k
!
      real*8 tn(3),ul(*),mg(6*nope,6*nope),v(3),dv(3,3,4),r
!
      do i=1,nope
        call mitc4p_director_state(tn,ul(6*i-2),v,dv(1,1,i))
      enddo
      do i=1,nope
        do j=1,nope
          r=0.d0
          do k=4,6
            r=r+0.5d0*mg(6*(i-1)+k,6*(j-1)+k)
          enddo
          mg(6*i-2:6*i,6*j-2:6*j)=
     &         r*matmul(transpose(dv(:,:,i)),dv(:,:,j))
        enddo
      enddo
!
      return
      end
!
      subroutine mitc_lamina(elcon,nelcon,ncmat_,ntmat_,imat,nelem,
     &     q,gt,rz)
!
!     elastic data of one lamina in material axes: plane-stress stiffness
!     q for (e11,e22,g12), shear moduli gt=(G13,G23) and thickness strain
!     e33=rz.(e11,e22,g12)
!
      implicit none
!
      integer nelcon(2,*),ncmat_,ntmat_,imat,nelem
!
      real*8 elcon(0:ncmat_,ntmat_,*),q(3,3),gt(2),rz(3),e,un,c(9)
!
      q=0.d0
      rz=0.d0
      if(nelcon(1,imat).eq.2) then
        e=elcon(1,1,imat)
        un=elcon(2,1,imat)
        if((e.le.0.d0).or.(un.le.-1.d0).or.(un.ge.0.5d0)) then
          write(*,*) '*ERROR in mitc_lamina: invalid elastic'
          write(*,*) '       constants in shell element ',nelem
          call exit(201)
        endif
        q(1,1)=e/(1.d0-un*un)
        q(2,2)=q(1,1)
        q(1,2)=un*q(1,1)
        q(2,1)=q(1,2)
        q(3,3)=e/(2.d0*(1.d0+un))
        gt=q(3,3)
        rz(1)=-un/(1.d0-un)
        rz(2)=rz(1)
      elseif(nelcon(1,imat).eq.9) then
!
!       1111,1122,2222,1133,2233,3333,1212,1313,2323
!
        c(1:9)=elcon(1:9,1,imat)
        if(c(6).gt.0.d0) then
          q(1,1)=c(1)-c(4)*c(4)/c(6)
          q(2,2)=c(3)-c(5)*c(5)/c(6)
          q(1,2)=c(2)-c(4)*c(5)/c(6)
          q(2,1)=q(1,2)
          q(3,3)=c(7)
          rz(1)=-c(4)/c(6)
          rz(2)=-c(5)/c(6)
        endif
        gt=c(8:9)
        if((c(6).le.0.d0).or.(minval(c(7:9)).le.0.d0).or.
     &       (q(1,1).le.0.d0).or.
     &       (q(1,1)*q(2,2)-q(1,2)*q(1,2).le.0.d0)) then
          write(*,*) '*ERROR in mitc_lamina: the orthotropic'
          write(*,*) '       constants of shell element ',nelem
          write(*,*) '       are not positive definite'
          call exit(201)
        endif
      else
        write(*,*) '*ERROR in mitc_lamina: native shells support'
        write(*,*) '       isotropic, orthotropic and engineering-'
        write(*,*) '       constants elasticity only; element ',nelem
        call exit(201)
      endif
!
      return
      end
!
      subroutine mitc_lamina_axis(iorien,orab,coords,tm,cs,sn)
!
!     direction (cs,sn) of material axis 1 in the element axes tm. Same
!     rule as for expanded shells (gen3dfrom2d): projection of the first
!     axis of the orientation, or global x, on the shell; if that axis is
!     within 0.1 degrees of the normal, projection of the third axis
!
      implicit none
!
      integer iorien
!
      real*8 orab(7,*),coords(3),tm(3,3),cs,sn,a(3,3),p(3),dd
!
      if(iorien.gt.0) then
        call transformatrix(orab(1,iorien),coords,a)
      else
        a=0.d0
        a(1,1)=1.d0
        a(2,2)=1.d0
        a(3,3)=1.d0
      endif
      p=matmul(tm,a(:,1))
      dd=dsqrt(p(1)*p(1)+p(2)*p(2))
      if(dd.lt.1.7453d-3) then
        p=matmul(tm,a(:,3))
        dd=dsqrt(p(1)*p(1)+p(2)*p(2))
      endif
      cs=p(1)/dd
      sn=p(2)/dd
!
      return
      end
!
      subroutine mitc_strain_rotation(cs,sn,t)
!
!     (e11,e22,g12) in axes turned by (cs,sn) = t*(e11,e22,g12)
!
      implicit none
!
      real*8 cs,sn,t(3,3)
!
      t(1,:)=(/cs*cs,sn*sn,cs*sn/)
      t(2,:)=(/sn*sn,cs*cs,-cs*sn/)
      t(3,:)=(/-2.d0*cs*sn,2.d0*cs*sn,cs*cs-sn*sn/)
!
      return
      end
!
      subroutine mitc_invert(a,n,nelem)
!
!     inverse of a small symmetric positive definite matrix
!
      implicit none
!
      integer n,nelem,i,j
!
      real*8 a(n,n),p,amax
!
      amax=0.d0
      do i=1,n
        amax=max(amax,a(i,i))
      enddo
      do i=1,n
        p=a(i,i)
        if(p.le.1.d-14*amax) then
          write(*,*) '*ERROR in mitc_invert: singular section'
          write(*,*) '       stiffness in shell element ',nelem
          call exit(201)
        endif
        a(i,i)=1.d0
        a(i,:)=a(i,:)/p
        do j=1,n
          if(j.eq.i) cycle
          p=a(j,i)
          a(j,i)=0.d0
          a(j,:)=a(j,:)-p*a(i,:)
        enddo
      enddo
!
      return
      end
!
      subroutine mitc_layer_stress(nope,tm,nlayer,sec,xl,ql,rzl,gl,e3,
     &     f2,st,ep)
!
!     stress and strain at the bottom and the top of every layer of an S3
!     (nope=3) or S4 (nope=4) element, in global axes: (xx,yy,zz,xy,xz,
!     yz), index 2*nope*(layer-1)+2*(point-1)+1 (bottom) or +2 (top)
!
!     e3(5,i,ip): strains (e11,e22,g12,g13,g23) at the bottom, the top and
!                 the midsurface of the section in element axes tm
!     f2(3,3,i,ip): deformation gradient at the midsurface (i=1) and its
!                 difference between the top and the bottom (i=2)
!
!     the in-plane stresses follow from the strains; the transverse shear
!     stresses are those in equilibrium with them, i.e. continuous across
!     the interfaces and zero at the faces. The transverse shear strain is
!     the mean one of the section.
!
      implicit none
!
      integer nope,nlayer,ip,l,i,m
!
      real*8 tm(3,3),sec(49),xl(0:*),ql(3,3,*),rzl(3,*),gl(2,2,0:*),
     &     e3(5,3,*),f2(3,3,2,*),st(6,*),ep(6,*),e1(5),e2(5),ev(5),
     &     sm(2),s(5),x,sl(3,3),el(3,3),f(3,3),det,sh(2,2)
!
      sh=reshape(sec(46:49),(/2,2/))
      do ip=1,nope
        e1=e3(:,2,ip)-e3(:,1,ip)
        e2=2.d0*(e3(:,1,ip)+e3(:,2,ip))-4.d0*e3(:,3,ip)
        sm=matmul(sh,e3(4:5,3,ip)+e2(4:5)/12.d0)
        do l=1,nlayer
          do i=1,2
            x=xl(l+i-2)
            ev=e3(:,3,ip)+x*e1+x*x*e2
            s(1:3)=matmul(ql(:,:,l),ev(1:3))
            s(4:5)=matmul(gl(:,:,l+i-2),sm)
            ev(4:5)=e3(4:5,3,ip)+e2(4:5)/12.d0
            sl(1,:)=(/s(1),s(3),s(4)/)
            sl(2,:)=(/s(3),s(2),s(5)/)
            sl(3,:)=(/s(4),s(5),0.d0/)
            el(1,:)=(/ev(1),0.5d0*ev(3),0.5d0*ev(4)/)
            el(2,:)=(/0.5d0*ev(3),ev(2),0.5d0*ev(5)/)
            el(3,:)=(/0.5d0*ev(4),0.5d0*ev(5),
     &           dot_product(rzl(:,l),ev(1:3))/)
            sl=matmul(transpose(tm),matmul(sl,tm))
            el=matmul(transpose(tm),matmul(el,tm))
            f=f2(:,:,1,ip)+x*f2(:,:,2,ip)
            det=f(1,1)*(f(2,2)*f(3,3)-f(2,3)*f(3,2))
     &           -f(1,2)*(f(2,1)*f(3,3)-f(2,3)*f(3,1))
     &           +f(1,3)*(f(2,1)*f(3,2)-f(2,2)*f(3,1))
            sl=matmul(f,matmul(sl,transpose(f)))/det
            m=2*nope*(l-1)+2*(ip-1)+i
            st(:,m)=(/sl(1,1),sl(2,2),sl(3,3),sl(1,2),sl(1,3),
     &           sl(2,3)/)
            ep(:,m)=(/el(1,1),el(2,2),el(3,3),el(1,2),el(1,3),
     &           el(2,3)/)
          enddo
        enddo
      enddo
!
      return
      end
!
      subroutine mitc_layer_record(e3,f3,nonlin,rec)
!
!     packs the data for mitc_layer_stress into 18 section points
!
      implicit none
!
      integer nonlin,i,j,k,ip,m
!
      real*8 e3(5,3,3),f3(3,3,3,3),rec(108)
!
      m=0
      do ip=1,3
        do i=1,3
          do j=1,5
            m=m+1
            rec(m)=e3(j,i,ip)
          enddo
        enddo
        do k=1,3
          do j=1,3
            m=m+1
            if(nonlin.eq.1) then
              rec(m)=f3(j,k,3,ip)
              rec(m+9)=f3(j,k,2,ip)-f3(j,k,1,ip)
            else
              rec(m)=0.d0
              if(j.eq.k) rec(m)=1.d0
              rec(m+9)=0.d0
            endif
          enddo
        enddo
        m=m+9
      enddo
      do i=m+1,108
        rec(i)=0.d0
      enddo
!
      return
      end
!
      subroutine mitc_layer_output(nope,stxe,co,konl,mi,ielmat,
     &     ielorien,norien,orab,elcon,nelcon,ncmat_,ntmat_,thick,nelem,
     &     st,ep)
!
!     stress and strain of all layers of one composite S3 or S4 element,
!     see mitc_layer_stress; stxe, ielmat, ielorien, thick: columns of the
!     element
!
      implicit none
!
      integer nope,konl(*),mi(*),ielmat(*),ielorien(*),norien,
     &     nelcon(2,*),ncmat_,ntmat_,nelem,nlayer,i,j,k,ip,m
!
      real*8 stxe(6,*),co(3,*),orab(7,*),elcon(0:ncmat_,ntmat_,*),
     &     thick(mi(3),*),st(6,*),ep(6,*),rec(108),e3(5,3,3),
     &     f2(3,3,2,4),xg(3,3),coords(3),tm(3,3),tmg(18,18),sec(49),gd,
     &     e4(5,3,4),xg4(4,3),tmg4(24,24),hn(4),du(3,4),rot(3,4),
     &     df(5,5,3),rzf(3,3),xl(0:mi(3)),ql(3,3,mi(3)),rzl(3,mi(3)),
     &     gl(2,2,0:mi(3)),xr3(3,3),xr4(4,3),an(3,4),offset,h3(3)
!
      call mitc_layer_count(mi,ielmat,nlayer)
      call mitc4p_set_context(nelem,ielorien(1))
      call mitc_corner_normals(nelem,nope,an,offset,i)
!
!     S4: strains and deformation gradient follow from the stored
!     displacements of the midsurface
!
      if(nope.eq.4) then
        coords=0.d0
        do j=1,4
          xr4(j,:)=co(:,konl(j))
          coords=coords+0.25d0*xr4(j,:)
          hn(j)=sum(thick(1:nlayer,j))
          du(:,j)=stxe(1:3,24+j)
          rot(:,j)=stxe(4:6,24+j)
        enddo
        call mitc_midsurface(4,nelem,xr4,hn,offset,xg4,an)
        call mitc4p_csys(xg4,tm,tmg4)
        call mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,ielmat,
     &       ielorien,norien,orab,thick,coords,tm,nelem,sec,gd,df,rzf,
     &       xl,ql,rzl,gl)
        call mitc4p_layer_state(xg4,du,rot,hn,nint(stxe(1,29)),e4,f2)
        call mitc_layer_stress(4,tm,nlayer,sec,xl,ql,rzl,gl,e4,f2,st,
     &       ep)
        return
      endif
!
      rec=reshape(stxe(1:6,19:36),(/108/))
      m=0
      do ip=1,3
        do i=1,3
          e3(:,i,ip)=rec(m+1:m+5)
          m=m+5
        enddo
        do i=1,2
          do k=1,3
            f2(:,k,i,ip)=rec(m+1:m+3)
            m=m+3
          enddo
        enddo
      enddo
      do j=1,3
        xr3(j,:)=co(:,konl(j))
        h3(j)=sum(thick(1:nlayer,j))
      enddo
      coords=(xr3(1,:)+xr3(2,:)+xr3(3,:))/3.d0
      call mitc_midsurface(3,nelem,xr3,h3,offset,xg,an)
      call mitc3p_csys(xg,tm,tmg)
      call mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,ielmat,
     &     ielorien,norien,orab,thick,coords,tm,nelem,sec,gd,df,rzf,xl,
     &     ql,rzl,gl)
      call mitc_layer_stress(3,tm,nlayer,sec,xl,ql,rzl,gl,e3,f2,st,ep)
!
      return
      end
!
      subroutine mitc_surface_frame(nope,xg,du,tm,fr)
!
!     images fr(1:3,ip), fr(4:6,ip) of the element axes 1 and 2 under the
!     deformation of the midsurface, at the in-plane section points of an
!     S3 (nope=3) or S4 (nope=4) element; du(3,nope) are the midsurface
!     displacements (zero for the reference configuration)
!
      implicit none
!
      integer nope,ip,i
!
      real*8 xg(nope,3),du(3,nope),tm(3,3),fr(6,nope),dr(4),ds(4),
     &     shp(4),r,s,gr(3),gs(3),a11,a12,a21,a22,det,d1,d2,x(3)
!
      do ip=1,nope
        if(nope.eq.3) then
          dr(1:3)=(/-1.d0,1.d0,0.d0/)
          ds(1:3)=(/-1.d0,0.d0,1.d0/)
        else
          r=dble(2*mod(ip-1,2)-1)/dsqrt(3.d0)
          s=dble(2*((ip-1)/2)-1)/dsqrt(3.d0)
          call mitc4p_shape(r,s,shp,dr,ds)
        endif
        gr=matmul(dr(1:nope),xg)
        gs=matmul(ds(1:nope),xg)
        a11=dot_product(gr,tm(1,:))
        a12=dot_product(gr,tm(2,:))
        a21=dot_product(gs,tm(1,:))
        a22=dot_product(gs,tm(2,:))
        det=a11*a22-a12*a21
        fr(:,ip)=0.d0
        do i=1,nope
          d1=(a22*dr(i)-a12*ds(i))/det
          d2=(a11*ds(i)-a21*dr(i))/det
          x=xg(i,:)+du(:,i)
          fr(1:3,ip)=fr(1:3,ip)+d1*x
          fr(4:6,ip)=fr(4:6,ip)+d2*x
        enddo
      enddo
!
      return
      end
!
      subroutine mitc_output_axes(nope,co,konl,iorien,orab,fr,a)
!
!     local axes a(i,:) of a section point for output with GLOBAL=NO:
!     1: material axis 1, turned with the surface (fr, see
!     mitc_surface_frame), 3: normal of the surface, 2: 3 x 1
!
      implicit none
!
      integer nope,konl(*),iorien,i
!
      real*8 co(3,*),orab(7,*),fr(6),a(3,3),xg4(4,3),xg3(3,3),tm(3,3),
     &     tmg4(24,24),tmg3(18,18),coords(3),cs,sn
!
      coords=0.d0
      do i=1,nope
        if(nope.eq.4) then
          xg4(i,:)=co(:,konl(i))
        else
          xg3(i,:)=co(:,konl(i))
        endif
        coords=coords+co(:,konl(i))/dble(nope)
      enddo
      if(nope.eq.4) then
        call mitc4p_csys(xg4,tm,tmg4)
      else
        call mitc3p_csys(xg3,tm,tmg3)
      endif
      call mitc_lamina_axis(iorien,orab,coords,tm,cs,sn)
      a(1,:)=cs*fr(1:3)+sn*fr(4:6)
      a(1,:)=a(1,:)/dsqrt(dot_product(a(1,:),a(1,:)))
      a(3,1)=fr(2)*fr(6)-fr(3)*fr(5)
      a(3,2)=fr(3)*fr(4)-fr(1)*fr(6)
      a(3,3)=fr(1)*fr(5)-fr(2)*fr(4)
      a(3,:)=a(3,:)/dsqrt(dot_product(a(3,:),a(3,:)))
      a(2,1)=a(3,2)*a(1,3)-a(3,3)*a(1,2)
      a(2,2)=a(3,3)*a(1,1)-a(3,1)*a(1,3)
      a(2,3)=a(3,1)*a(1,2)-a(3,2)*a(1,1)
!
      return
      end
!
      subroutine mitc_rotate_tensor(t,a,tl)
!
!     components tl of the tensor t (xx,yy,zz,xy,xz,yz) in the axes a(i,:)
!
      implicit none
!
      real*8 t(6),a(3,3),tl(6),b(3,3)
!
      b(1,:)=(/t(1),t(4),t(5)/)
      b(2,:)=(/t(4),t(2),t(6)/)
      b(3,:)=(/t(5),t(6),t(3)/)
      b=matmul(a,matmul(b,transpose(a)))
      tl=(/b(1,1),b(2,2),b(3,3),b(1,2),b(1,3),b(2,3)/)
!
      return
      end
!
      subroutine mitc_corner_weights(nope,w)
!
!     extrapolation from the in-plane section points to the corners:
!     value(corner)=w(corner,:).value(points)
!
      implicit none
!
      integer nope
!
      real*8 w(4,4),p,m
!
      w=0.d0
      if(nope.eq.3) then
        w(1,1:3)=(/-1.d0/3.d0,-1.d0/3.d0,5.d0/3.d0/)
        w(2,1:3)=(/5.d0/3.d0,-1.d0/3.d0,-1.d0/3.d0/)
        w(3,1:3)=(/-1.d0/3.d0,5.d0/3.d0,-1.d0/3.d0/)
      else
        p=0.5d0*(1.d0+dsqrt(3.d0))
        m=0.5d0*(1.d0-dsqrt(3.d0))
        w(1,:)=(/p*p,m*p,p*m,m*m/)
        w(2,:)=(/m*p,p*p,m*m,p*m/)
        w(3,:)=(/m*m,p*m,m*p,p*p/)
        w(4,:)=(/p*m,m*m,p*p,m*p/)
      endif
!
      return
      end
!
      subroutine mitc_vtu_plies(stxe,emee,st,ep,co,konl,nope,nlayer,mi,
     &     ielorien,norien,orab,istrain,q)
!
!     corner values q(2*n,nope,layer) of all plies of an element in the
!     material axes of the ply, at the bottom and then at the top:
!     istrain=0: s11,s22,s12,s13,s23 (n=5)  istrain=1: e11,e22,e12 (n=3)
!
!     st,ep: layers of a composite shell (mitc_layer_output); one layer
!     uses the section points stxe, emee
!
      implicit none
!
      integer konl(*),nope,nlayer,mi(*),ielorien(*),norien,istrain,ip,
     &     iside,j,k,l,m,n,iorien,ic(5)
!
      real*8 stxe(6,*),emee(6,*),st(6,*),ep(6,*),co(3,*),orab(7,*),
     &     q(*),a(3,3),fr(6),t(6),tl(6),w(4,4)
!
      data ic /1,2,4,5,6/
!
      n=5
      if(istrain.eq.1) n=3
      call mitc_corner_weights(nope,w)
      do k=1,2*n*nope*nlayer
        q(k)=0.d0
      enddo
      do l=1,nlayer
        iorien=0
        if(norien.gt.0) iorien=max(0,ielorien(l))
        do ip=1,nope
          fr=stxe(:,3*nope+ip)
          if(istrain.eq.1) fr=emee(:,3*nope+ip)
          call mitc_output_axes(nope,co,konl,iorien,orab,fr,a)
          do iside=1,2
            m=2*(ip-1)+iside
            if(nlayer.gt.1) then
              m=m+2*nope*(l-1)
              t=st(:,m)
              if(istrain.eq.1) t=ep(:,m)
            else
              t=stxe(:,m)
              if(istrain.eq.1) t=emee(:,m)
            endif
            call mitc_rotate_tensor(t,a,tl)
            do j=1,nope
              do k=1,n
                m=2*n*(nope*(l-1)+j-1)+n*(iside-1)+k
                q(m)=q(m)+w(j,ip)*tl(ic(k))
              enddo
            enddo
          enddo
        enddo
      enddo
!
      return
      end
!
      subroutine mitc_vtu_face(yi,iside,ie,nope,mi,q)
!
!     corner values of element ie+1 at the bottom (iside=1) or the top (2)
!     of the section in global axes, in the order of VTK: xx,yy,zz,xy,yz,xz
!
      implicit none
!
      integer iside,ie,nope,mi(*),ip,j,k,ic(6)
!
      real*8 yi(6,mi(1),*),q(6,4),w(4,4)
!
      data ic /1,2,3,4,6,5/
!
      call mitc_corner_weights(nope,w)
      do j=1,nope
        do k=1,6
          q(k,j)=0.d0
          do ip=1,nope
            q(k,j)=q(k,j)+w(j,ip)*yi(ic(k),2*(ip-1)+iside,ie+1)
          enddo
        enddo
      enddo
!
      return
      end
!
      subroutine mitc_composite_mask(inum,inumc,ipkon,kon,lakon,nk,ne,
     &     mi,ielmat,nplies,nout,nshell)
!
!     inumc: copy of inum with -1 in nodes that belong to native composite
!     shells only; their results are written with *EL VTU, not to the .frd
!
!     nplies: largest number of plies, 0 without composite shells
!     nout:   number of nodes with inumc>0
!     nshell: number of other shells with values at both faces
!
      implicit none
!
      character*8 lakon(*)
!
      integer inum(*),inumc(*),ipkon(*),kon(*),nk,ne,mi(*),
     &     ielmat(mi(3),*),nplies,nout,nshell,i,j,nope,nlayer
!
      nplies=0
      nshell=0
      nout=0
      do i=1,nk
        inumc(i)=inum(i)
      enddo
!
      do i=1,ne
        if(ipkon(i).lt.0) cycle
        if((lakon(i)(1:2).ne.'S3').and.(lakon(i)(1:2).ne.'S4')) cycle
        call mitc_layer_count(mi,ielmat(1,i),nlayer)
        if(nlayer.eq.1) cycle
        nplies=max(nplies,nlayer)
        nope=3
        if(lakon(i)(2:2).eq.'4') nope=4
        do j=1,nope
          inumc(kon(ipkon(i)+j))=-1
        enddo
      enddo
!
      if(nplies.gt.0) then
        do i=1,ne
          if(ipkon(i).lt.0) cycle
          nope=0
          if(lakon(i)(1:2).eq.'S3') then
            call mitc_layer_count(mi,ielmat(1,i),nlayer)
            if(nlayer.eq.1) nope=3
          elseif(lakon(i)(1:2).eq.'S4') then
            call mitc_layer_count(mi,ielmat(1,i),nlayer)
            if(nlayer.eq.1) nope=4
          elseif(lakon(i)(1:3).eq.'US3') then
            nope=3
          elseif(lakon(i)(1:4).eq.'US45') then
            nope=4
          endif
          if(nope.gt.0) then
            nshell=nshell+1
          elseif(lakon(i)(1:1).eq.'U') then
            nope=ichar(lakon(i)(8:8))
          elseif(lakon(i)(1:3).eq.'C3D') then
!
!           expanded 1d/2d elements: the original nodes follow
!
            if(lakon(i)(4:5).eq.'8I') then
              nope=11
              if(lakon(i)(7:7).ne.' ') nope=15
            elseif(lakon(i)(4:5).eq.'20') then
              nope=20
              if(lakon(i)(7:7).ne.' ') nope=23
              if(lakon(i)(7:7).eq.'L') nope=28
            elseif(lakon(i)(4:4).eq.'8') then
              nope=8
              if(lakon(i)(7:7).ne.' ') nope=10
              if(lakon(i)(7:7).eq.'L') nope=12
            elseif(lakon(i)(4:5).eq.'10') then
              nope=10
            elseif(lakon(i)(4:4).eq.'4') then
              nope=4
            elseif(lakon(i)(4:5).eq.'15') then
              nope=15
              if(lakon(i)(7:7).ne.' ') nope=21
            elseif(lakon(i)(4:4).eq.'6') then
              nope=6
              if(lakon(i)(7:7).ne.' ') nope=9
            endif
          endif
          do j=1,nope
            inumc(kon(ipkon(i)+j))=inum(kon(ipkon(i)+j))
          enddo
        enddo
      endif
!
      do i=1,nk
        if(inumc(i).gt.0) nout=nout+1
      enddo
!
      return
      end
