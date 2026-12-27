      subroutine mitc_shell_section(elcon,nelcon,ncmat_,ntmat_,mi,
     &     ielmat,ielorien,norien,orab,thick,coords,tm,nelem,
     &     sec,gd,df,rzf)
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
!
      implicit none
!
      integer nelcon(2,*),ncmat_,ntmat_,mi(*),ielmat(*),ielorien(*),
     &     norien,nelem,nlayer,i,j,k,l,ig
!
      real*8 elcon(0:ncmat_,ntmat_,*),orab(7,*),thick(mi(3),*),
     &     coords(3),tm(3,3),sec(49),gd,df(5,5,3),rzf(3,3),h,z0,z1,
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
          if(ig.eq.4) then
            cum=f
          else
            w=wg(ig)*(z1-z0)
            g(1,1)=-f(1,1)
            g(1,2)=-f(3,2)
            g(2,1)=-f(3,1)
            g(2,2)=-f(2,2)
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
      subroutine mitc_local_output_warning(iorien)
!
!     native shells write tensors in global axes only: in a geometrically
!     nonlinear analysis the material axes turn with the shell, which the
!     output routines do not know
!
      implicit none
!
      integer iorien
      logical warned
!
      save warned
      data warned /.false./
!
      if((iorien.le.0).or.warned) return
      write(*,*) '*WARNING: GLOBAL=NO is not supported for native S3/S4'
      write(*,*) '         shells with an *ORIENTATION: their stresses'
      write(*,*) '         and strains are written in GLOBAL axes, not'
      write(*,*) '         in material axes (GLOBAL=NO is the default'
      write(*,*) '         of *EL PRINT)'
      warned=.true.
!
      return
      end
