      subroutine mitc_lamina_section(elcon,nelcon,ncmat_,ntmat_,imat,
     &     iorien,orab,coords,tm,nelem,d,rz,gd)
!
!     constitutive data of one homogeneous lamina in the element axes tm
!     (rows: local 1, local 2 and the shell normal) for the native
!     shells:
!
!     d(5,5)  plane-stress stiffness for (e11,e22,g12,g13,g23),
!             engineering shear strains; the transverse shear block
!             contains the factor 5/6, exact for one lamina
!     rz(3)   thickness strain e33=rz(1)*e11+rz(2)*e22+rz(3)*g12
!     gd      in-plane shear modulus for the drilling stabilization
!
!     material axis 1 is the projection of the first axis of the
!     orientation on the shell surface (global x without orientation),
!     material axis 3 is the shell normal.
!
      implicit none
!
      integer nelcon(2,*),ncmat_,ntmat_,imat,iorien,nelem
!
      real*8 elcon(0:ncmat_,ntmat_,*),orab(7,*),coords(3),tm(3,3),
     &     d(5,5),rz(3),gd,e,un,c(9),q(3,3),t(3,3),gs(2,2),r(2,2),
     &     a(3,3),p(3),cs,sn,dd
!
      d=0.d0
!
      if(nelcon(1,imat).eq.2) then
        e=elcon(1,1,imat)
        un=elcon(2,1,imat)
        if((e.le.0.d0).or.(un.le.-1.d0).or.(un.ge.0.5d0)) then
          write(*,*) '*ERROR in mitc_lamina_section: invalid elastic'
          write(*,*) '       constants in shell element ',nelem
          call exit(201)
        endif
        d(1,1)=e/(1.d0-un*un)
        d(2,2)=d(1,1)
        d(1,2)=un*d(1,1)
        d(2,1)=d(1,2)
        gd=e/(2.d0*(1.d0+un))
        d(3,3)=gd
        d(4,4)=5.d0*gd/6.d0
        d(5,5)=d(4,4)
        rz(1)=-un/(1.d0-un)
        rz(2)=rz(1)
        rz(3)=0.d0
        return
      elseif(nelcon(1,imat).ne.9) then
        write(*,*) '*ERROR in mitc_lamina_section: native shells'
        write(*,*) '       support isotropic, orthotropic and'
        write(*,*) '       engineering-constants elasticity only;'
        write(*,*) '       element ',nelem
        call exit(201)
      endif
!
!     1111,1122,2222,1133,2233,3333,1212,1313,2323
!
      c(1:9)=elcon(1:9,1,imat)
      q=0.d0
      if(c(6).gt.0.d0) then
        q(1,1)=c(1)-c(4)*c(4)/c(6)
        q(2,2)=c(3)-c(5)*c(5)/c(6)
        q(1,2)=c(2)-c(4)*c(5)/c(6)
        q(2,1)=q(1,2)
        q(3,3)=c(7)
      endif
      if((c(6).le.0.d0).or.(minval(c(7:9)).le.0.d0).or.
     &     (q(1,1).le.0.d0).or.
     &     (q(1,1)*q(2,2)-q(1,2)*q(1,2).le.0.d0)) then
        write(*,*) '*ERROR in mitc_lamina_section: the orthotropic'
        write(*,*) '       constants of shell element ',nelem
        write(*,*) '       are not positive definite'
        call exit(201)
      endif
      gd=c(7)
!
      if(iorien.gt.0) then
        call transformatrix(orab(1,iorien),coords,a)
        p=matmul(tm,a(:,1))
      else
        p=tm(:,1)
      endif
      dd=dsqrt(p(1)*p(1)+p(2)*p(2))
      if(dd.lt.0.02d0) then
        write(*,*) '*ERROR in mitc_lamina_section: material axis 1'
        write(*,*) '       is normal to shell element ',nelem
        write(*,*) '       use an *ORIENTATION with its first axis'
        write(*,*) '       along the shell surface'
        call exit(201)
      endif
      cs=p(1)/dd
      sn=p(2)/dd
!
!     engineering strains in material axes = t * those in element axes
!
      t(1,:)=(/cs*cs,sn*sn,cs*sn/)
      t(2,:)=(/sn*sn,cs*cs,-cs*sn/)
      t(3,:)=(/-2.d0*cs*sn,2.d0*cs*sn,cs*cs-sn*sn/)
      r(1,:)=(/cs,sn/)
      r(2,:)=(/-sn,cs/)
      gs=0.d0
      gs(1,1)=5.d0*c(8)/6.d0
      gs(2,2)=5.d0*c(9)/6.d0
      d(1:3,1:3)=matmul(transpose(t),matmul(q,t))
      d(4:5,4:5)=matmul(transpose(r),matmul(gs,r))
      d=0.5d0*(d+transpose(d))
      rz=-(c(4)*t(1,:)+c(5)*t(2,:))/c(6)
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
