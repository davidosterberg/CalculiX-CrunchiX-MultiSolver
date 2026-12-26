      program mitc4p_kernel_probe
      implicit none
      real*8 x(4,3),dm(3,3),db(3,3),ds(2,2)
      real*8 km(24,24),kb(24,24),ks(24,24),kt(24,24)
      real*8 k6(24,24),kd(24,24),energy,expected,shgam,area
      real*8 dtest(3,3),gamma
      real*8 rot(3,3),rxm(3,3),rym(3,3),tmap(24,24)
      real*8 xrot(4,3),kl(24,24),kg(24,24),ke(24,24)
      real*8 xperm(4,3),kp(24,24),perm(24,24)
      real*8 cx,sx,cy,sy,roterr,omega(3),disp(3),gscale
      real*8 k5(20,20),u(24),r(24),u5(20),r5(20),error,scale
      real*8 du4(3,4),rot4(3,4),estr(6),bmat(6,24),ang
      real*8 v0(3),vn(3),dvn(3,3),hvn(3,3,3),rvec(3),vp(3)
      real*8 vm(3),dvp(3,3),dvm(3,3),fdiff
      real*8 hstr(6,24,24),bp(6,24),bm(6,24),du_save(3,4)
      real*8 rot_save(3,4),epsh
      real*8 fint24(24),kt24(24,24),ktbase(24,24),energy24,symerr
      real*8 hn4(4),hlocal
      real*8 mgconst(24,24),mgvar(24,24),masscheck
      real*8 stres4(6,8),kgconst(24,24)
      real*8 cgconst(24,24),cgvar(24,24)
      real*8 str4(6,8),ep4(6,8),str4n(6,8),ep4n(6,8)
      real*8 fbase24(24),kbase24(24,24),ebase24,fdscale
      real*8 fdrill(24),edrill
      real*8 xpert(4,3),fpres(24),fplus(24),fminus(24)
      real*8 kpres(24,24),epsp
      integer i,j,k,p,icase
      hn4=(/1.d0,2.d0,4.d0,3.d0/)
      call mitc4p_thickness(-1.d0,-1.d0,hn4,hlocal)
      if(abs(hlocal-1.d0).gt.1.d-14) stop 20
      call mitc4p_thickness(1.d0,-1.d0,hn4,hlocal)
      if(abs(hlocal-2.d0).gt.1.d-14) stop 21
      call mitc4p_thickness(1.d0,1.d0,hn4,hlocal)
      if(abs(hlocal-4.d0).gt.1.d-14) stop 22
      call mitc4p_thickness(-1.d0,1.d0,hn4,hlocal)
      if(abs(hlocal-3.d0).gt.1.d-14) stop 23
      call mitc4p_thickness(0.d0,0.d0,hn4,hlocal)
      if(abs(hlocal-2.5d0).gt.1.d-14) stop 24
      dm=0.d0
      dm(1,1)=230769.230769d0
      dm(2,2)=230769.230769d0
      dm(1,2)=69230.769231d0
      dm(2,1)=69230.769231d0
      dm(3,3)=80769.230769d0
      db=dm*0.01d0
      ds=0.d0
      ds(1,1)=500.d0
      ds(2,2)=500.d0
      dtest=0.d0
      dtest(1,1)=4.d0
      dtest(2,2)=4.d0
      dtest(3,3)=8.d0
      dtest(1,2)=2.d0
      dtest(2,1)=2.d0
      call mitc4p_drillcoef(dtest,gamma)
      if(abs(gamma-2.d0).gt.1.d-12) stop 16
      do icase=1,2
        x(1,:)=(/0.d0,0.d0,0.d0/)
        x(2,:)=(/2.d0,0.d0,0.d0/)
        x(3,:)=(/2.d0,1.d0,0.d0/)
        x(4,:)=(/0.d0,1.d0,0.d0/)
        if(icase.eq.2) then
          x(3,3)=0.25d0
          x(4,3)=0.10d0
        endif
        call mitc4p_kmem(x,dm,km)
        call mitc4p_kbend(x,db,kb)
        call mitc4p_kshear(x,ds,ks)
        call mitc4p_k5(x,dm,db,ds,k5)
        call mitc4p_k6(x,dm,db,ds,k6)
        kt=km+kb+ks
        error=0.d0
        scale=0.d0
        do i=1,24
          do j=1,24
            error=max(error,abs(kt(i,j)-kt(j,i)))
            scale=max(scale,abs(kt(i,j)))
          enddo
        enddo
        if(error.gt.1.d-10*max(1.d0,scale)) stop 1
        do j=1,3
          u=0.d0
          do i=1,4
            u(6*(i-1)+j)=1.d0
          enddo
          r=matmul(kt,u)
          if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 2
        enddo
        if(icase.eq.1) then
          ! Arbitrarily rotated global geometry must reproduce T^T*Klocal*T.
          cx=cos(0.37d0)
          sx=sin(0.37d0)
          cy=cos(-0.61d0)
          sy=sin(-0.61d0)
          rxm=0.d0
          rxm(1,1)=1.d0
          rxm(2,2)=cx
          rxm(2,3)=-sx
          rxm(3,2)=sx
          rxm(3,3)=cx
          rym=0.d0
          rym(1,1)=cy
          rym(1,3)=sy
          rym(2,2)=1.d0
          rym(3,1)=-sy
          rym(3,3)=cy
          rot=matmul(rxm,rym)
          do i=1,4
            xrot(i,:)=matmul(rot,x(i,:))
          enddo
          call mitc4p_k6(x,dm,db,ds,kl)
          call mitc4p_kglobal(xrot,dm,db,ds,kg)
          tmap=0.d0
          do i=1,4
            do j=0,3,3
              do k=1,3
                do p=1,3
                  tmap(6*(i-1)+j+k,6*(i-1)+j+p)=rot(p,k)
                enddo
              enddo
            enddo
          enddo
          ke=matmul(transpose(tmap),matmul(kl,tmap))
          roterr=maxval(abs(kg-ke))
          if(roterr.gt.1.d-10*max(1.d0,maxval(abs(ke)))) stop 17
          gscale=max(1.d0,maxval(abs(kg)))
          do j=1,3
            omega=0.d0
            omega(j)=1.d0
            u=0.d0
            do i=1,4
              disp(1)=omega(2)*xrot(i,3)-omega(3)*xrot(i,2)
              disp(2)=omega(3)*xrot(i,1)-omega(1)*xrot(i,3)
              disp(3)=omega(1)*xrot(i,2)-omega(2)*xrot(i,1)
              u(6*(i-1)+1:6*(i-1)+3)=disp
              u(6*(i-1)+4:6*(i-1)+6)=omega
            enddo
            r=matmul(kg,u)
            if(maxval(abs(r)).gt.1.d-9*gscale) stop 18
          enddo
          ! A cyclic node renumbering must only permute global DOFs.
          do i=1,4
            xperm(i,:)=xrot(mod(i,4)+1,:)
          enddo
          call mitc4p_kglobal(xperm,dm,db,ds,kp)
          perm=0.d0
          do i=1,4
            do j=1,6
              perm(6*(i-1)+j,6*mod(i,4)+j)=1.d0
            enddo
          enddo
          ke=matmul(perm,matmul(kg,transpose(perm)))
          roterr=maxval(abs(kp-ke))
          if(roterr.gt.1.d-9*max(1.d0,maxval(abs(ke)))) stop 19
          ! Targeted stiffening challenge: affine simple shear with drilling
          ! rotations fixed at zero must add exactly the HB penalty energy.
          shgam=1.d-4
          call mitc4p_kdrill(x,dm(3,3),kd)
          u=0.d0
          do i=1,4
            u(6*(i-1)+2)=shgam*x(i,1)
          enddo
          energy=0.5d0*DOT_PRODUCT(u,MATMUL(kd,u))
          area=2.d0
          expected=0.5d0*dm(3,3)*(shgam/2.d0)**2*area
          if(abs(energy-expected).gt.1.d-10*expected) stop 14
          ! Let the drilling DOFs follow the constant in-plane spin: the
          ! coupled drilling contribution must then vanish.
          do i=1,4
            u(6*(i-1)+6)=shgam/2.d0
          enddo
          energy=0.5d0*DOT_PRODUCT(u,MATMUL(kd,u))
          if(energy.gt.1.d-10*expected) stop 15
          ! Six-DOF Hughes-Brezzi realization retains six rigid modes.
          do j=1,3
            u=0.d0
            do i=1,4
              u(6*(i-1)+j)=1.d0
            enddo
            r=matmul(k6,u)
            if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 10
          enddo
          u=0.d0
          do i=1,4
            u(6*(i-1)+3)=x(i,2)
            u(6*(i-1)+4)=1.d0
          enddo
          r=matmul(k6,u)
          if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 11
          u=0.d0
          do i=1,4
            u(6*(i-1)+3)=-x(i,1)
            u(6*(i-1)+5)=1.d0
          enddo
          r=matmul(k6,u)
          if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 12
          u=0.d0
          do i=1,4
            u(6*(i-1)+1)=-x(i,2)
            u(6*(i-1)+2)= x(i,1)
            u(6*(i-1)+6)=1.d0
          enddo
          r=matmul(k6,u)
          if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 13
          ! Five natural DOFs must retain exactly six rigid-body modes.
          do j=1,3
            u5=0.d0
            do i=1,4
              u5(5*(i-1)+j)=1.d0
            enddo
            r5=matmul(k5,u5)
            if(maxval(abs(r5)).gt.1.d-9*max(1.d0,scale)) stop 6
          enddo
          u5=0.d0
          do i=1,4
            u5(5*(i-1)+3)=x(i,2)
            u5(5*(i-1)+4)=1.d0
          enddo
          r5=matmul(k5,u5)
          if(maxval(abs(r5)).gt.1.d-9*max(1.d0,scale)) stop 7
          u5=0.d0
          do i=1,4
            u5(5*(i-1)+3)=-x(i,1)
            u5(5*(i-1)+5)=1.d0
          enddo
          r5=matmul(k5,u5)
          if(maxval(abs(r5)).gt.1.d-9*max(1.d0,scale)) stop 8
          u5=0.d0
          do i=1,4
            u5(5*(i-1)+1)=-x(i,2)
            u5(5*(i-1)+2)= x(i,1)
          enddo
          r5=matmul(k5,u5)
          if(maxval(abs(r5)).gt.1.d-9*max(1.d0,scale)) stop 9
          ! Rigid rotation about local x: w=y and rx=1.
          u=0.d0
          do i=1,4
            u(6*(i-1)+3)=x(i,2)
            u(6*(i-1)+4)=1.d0
          enddo
          r=matmul(kt,u)
          if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 3
          ! Rigid rotation about local y: w=-x and ry=1.
          u=0.d0
          do i=1,4
            u(6*(i-1)+3)=-x(i,1)
            u(6*(i-1)+5)=1.d0
          enddo
          r=matmul(kt,u)
          if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 4
          ! Rigid rotation about local z, including drilling rotation.
          u=0.d0
          do i=1,4
            u(6*(i-1)+1)=-x(i,2)
            u(6*(i-1)+2)= x(i,1)
            u(6*(i-1)+6)=1.d0
          enddo
          r=matmul(kt,u)
          if(maxval(abs(r)).gt.1.d-9*max(1.d0,scale)) stop 5
        endif
        if(icase.eq.2) then
          ! Warped geometry must transform covariantly under rigid rotation.
          cx=cos(0.37d0)
          sx=sin(0.37d0)
          cy=cos(-0.61d0)
          sy=sin(-0.61d0)
          rxm=0.d0
          rxm(1,1)=1.d0
          rxm(2,2)=cx
          rxm(2,3)=-sx
          rxm(3,2)=sx
          rxm(3,3)=cx
          rym=0.d0
          rym(1,1)=cy
          rym(1,3)=sy
          rym(2,2)=1.d0
          rym(3,1)=-sy
          rym(3,3)=cy
          rot=matmul(rxm,rym)
          do i=1,4
            xrot(i,:)=matmul(rot,x(i,:))
          enddo
          call mitc4p_kglobal(x,dm,db,ds,kp)
          call mitc4p_kglobal(xrot,dm,db,ds,kg)
          tmap=0.d0
          do i=1,4
            do j=0,3,3
              do k=1,3
                do p=1,3
                  tmap(6*(i-1)+j+k,6*(i-1)+j+p)=rot(p,k)
                enddo
              enddo
            enddo
          enddo
          ke=matmul(transpose(tmap),matmul(kp,tmap))
          roterr=maxval(abs(kg-ke))
          if(roterr.gt.1.d-9*max(1.d0,maxval(abs(ke)))) stop 20
        endif
      enddo
      ! Total-current-state shell strain must vanish under a finite rigid
      ! rotation; the small-strain limit must recover the membrane extension.
      x(1,:)=(/0.d0,0.d0,0.d0/)
      x(2,:)=(/2.d0,0.d0,0.d0/)
      x(3,:)=(/2.d0,1.d0,0.d0/)
      x(4,:)=(/0.d0,1.d0,0.d0/)
C     Linear stiffness profile preserves the uniform MITC4+ kernel.
      dtest=0.d0
      dtest(1,1)=210000.d0/(1.d0-0.3d0**2)
      dtest(1,2)=0.3d0*dtest(1,1)
      dtest(2,1)=dtest(1,2)
      dtest(2,2)=dtest(1,1)
      dtest(3,3)=210000.d0/(2.d0*(1.d0+0.3d0))
      dm=2.d0*dtest
      db=(2.d0**3/12.d0)*dtest
      ds=0.d0
      ds(1,1)=5.d0*dtest(3,3)*2.d0/6.d0
      ds(2,2)=ds(1,1)
      hn4=2.d0
      call mitc4p_kglobal(x,dm,db,ds,kgconst)
      call mitc4p_kglobal_nodal(x,hn4,210000.d0,0.3d0,kg)
      if(maxval(abs(kgconst-kg)).gt.
     &     1.d-11*maxval(abs(kgconst))) stop 33
      hn4=(/1.d0,2.d0,4.d0,3.d0/)
      call mitc4p_kglobal_nodal(x,hn4,210000.d0,0.3d0,kg)
      if(maxval(abs(kgconst-kg)).lt.
     &     1.d-8*maxval(abs(kgconst))) stop 34
      do i=1,24
        u(i)=sin(dble(i))
      enddo
      call mitc4p_recover(x,dtest,u,2.d0,str4,ep4)
      hn4=2.d0
      call mitc4p_recover_nodal(x,dtest,u,hn4,str4n,ep4n)
      if(maxval(abs(str4-str4n)).gt.
     &     1.d-12*maxval(abs(str4))) stop 35
      if(maxval(abs(ep4-ep4n)).gt.
     &     1.d-12*maxval(abs(ep4))) stop 36
      hn4=(/1.d0,2.d0,4.d0,3.d0/)
      call mitc4p_recover_nodal(x,dtest,u,hn4,str4n,ep4n)
      if(maxval(abs(str4-str4n)).lt.
     &     1.d-8*maxval(abs(str4))) stop 37
C     Nodal mass integration preserves the constant-thickness operator and
C     integrates variable thickness to its area-weighted mean.
      hn4=2.d0
      call mitc4p_mglobal(x,7.d0,2.d0,mgconst)
      call mitc4p_mglobal_nodal(x,7.d0,hn4,mgvar)
      if(maxval(abs(mgconst-mgvar)).gt.
     &     1.d-12*maxval(abs(mgconst))) stop 25
      hn4=(/1.d0,2.d0,4.d0,3.d0/)
      call mitc4p_mglobal_nodal(x,7.d0,hn4,mgvar)
      masscheck=0.d0
      do i=1,4
        do j=1,4
          masscheck=masscheck+mgvar(6*(i-1)+1,6*(j-1)+1)
        enddo
      enddo
      if(abs(masscheck-35.d0).gt.1.d-10) stop 26
      stres4=0.d0
      stres4(1,:)=3.d0
      stres4(2,:)=-1.d0
      stres4(4,:)=0.4d0
      hn4=2.d0
      call mitc4p_kg(x,stres4,2.d0,kgconst)
      call mitc4p_kg_nodal(x,stres4,hn4,kg)
      if(maxval(abs(kgconst-kg)).gt.
     &     1.d-12*maxval(abs(kgconst))) stop 27
      hn4=(/1.d0,2.d0,4.d0,3.d0/)
      call mitc4p_kg_nodal(x,stres4,hn4,kg)
      if(maxval(abs(kgconst-kg)).lt.
     &     1.d-8*maxval(abs(kgconst))) stop 28
      if(maxval(abs(kg-transpose(kg))).gt.
     &     1.d-12*maxval(abs(kg))) stop 29
      hn4=2.d0
      call mitc4p_offset_matrix(x,2.d0,0.25d0,kgconst)
      call mitc4p_offset_matrix_nodal(x,hn4,0.25d0,kg)
      if(maxval(abs(kgconst-kg)).gt.1.d-14) stop 30
      hn4=2.d0
      cgconst=0.d0
      call mitc4p_coriolis(x,7.d0,2.d0,4.d0,
     &     (/0.d0,0.d0,1.d0/),0.d0,cgconst)
      cgvar=0.d0
      call mitc4p_coriolis_nodal(x,7.d0,hn4,4.d0,
     &     (/0.d0,0.d0,1.d0/),0.d0,cgvar)
      if(maxval(abs(cgconst-cgvar)).gt.
     &     1.d-12*maxval(abs(cgconst))) stop 31
      hn4=(/1.d0,2.d0,4.d0,3.d0/)
      cgvar=0.d0
      call mitc4p_coriolis_nodal(x,7.d0,hn4,4.d0,
     &     (/0.d0,0.d0,1.d0/),0.d0,cgvar)
      if(maxval(abs(cgconst-cgvar)).lt.
     &     1.d-8*maxval(abs(cgconst))) stop 32
      ang=0.43d0
      du4=0.d0
      rot4=0.d0
      do i=1,4
        du4(1,i)=cos(ang)*x(i,1)-sin(ang)*x(i,2)-x(i,1)
        du4(2,i)=sin(ang)*x(i,1)+cos(ang)*x(i,2)-x(i,2)
        rot4(3,i)=ang
      enddo
      call mitc4p_tl_assumed_current(x,du4,rot4,0.1d0,
     &     0.d0,0.d0,0.d0,estr,bmat)
      if(maxval(abs(estr)).gt.1.d-10) stop 21
      du4=0.d0
      rot4=0.d0
      do i=1,4
        du4(1,i)=1.d-6*x(i,1)
      enddo
      call mitc4p_tl_assumed_current(x,du4,rot4,0.1d0,
     &     0.d0,0.d0,0.d0,estr,bmat)
      if(abs(estr(1)-1.d-6).gt.1.d-11) stop 22
      if(maxval(abs(estr(2:6))).gt.1.d-11) stop 23
      v0=(/0.d0,0.d0,1.d0/)
      rvec=(/0.21d0,-0.17d0,0.31d0/)
      call mitc4p_director_state(v0,rvec,vn,dvn)
      call mitc4p_director_hessian(v0,rvec,hvn)
      fdiff=0.d0
      do j=1,3
        rvec(j)=rvec(j)+1.d-6
        call mitc4p_director_state(v0,rvec,vp,dvp)
        rvec(j)=rvec(j)-2.d-6
        call mitc4p_director_state(v0,rvec,vm,dvm)
        rvec(j)=rvec(j)+1.d-6
        do i=1,3
          fdiff=max(fdiff,maxval(abs((dvp(:,i)-dvm(:,i))/2.d-6-
     &         hvn(:,i,j))))
        enddo
      enddo
      if(fdiff.gt.2.d-8) stop 24
      du_save=0.d0
      rot_save=0.d0
      do i=1,4
        du_save(1,i)=2.d-4*x(i,1)
        du_save(3,i)=1.d-4*x(i,2)
        rot_save(1,i)=2.d-3*x(i,2)
        rot_save(2,i)=-1.d-3*x(i,1)
      enddo
      call mitc4p_tl_assumed_hessian(x,du_save,rot_save,0.1d0,
     &     0.23d0,-0.31d0,0.4d0,hstr)
      fdiff=0.d0
      epsh=1.d-6
      do j=1,24
        i=(j-1)/6+1
        k=mod(j-1,6)+1
        if(k.le.3) then
          du_save(k,i)=du_save(k,i)+epsh
          call mitc4p_tl_assumed_current(x,du_save,rot_save,0.1d0,
     &         0.23d0,-0.31d0,0.4d0,estr,bp)
          du_save(k,i)=du_save(k,i)-2.d0*epsh
          call mitc4p_tl_assumed_current(x,du_save,rot_save,0.1d0,
     &         0.23d0,-0.31d0,0.4d0,estr,bm)
          du_save(k,i)=du_save(k,i)+epsh
        else
          rot_save(k-3,i)=rot_save(k-3,i)+epsh
          call mitc4p_tl_assumed_current(x,du_save,rot_save,0.1d0,
     &         0.23d0,-0.31d0,0.4d0,estr,bp)
          rot_save(k-3,i)=rot_save(k-3,i)-2.d0*epsh
          call mitc4p_tl_assumed_current(x,du_save,rot_save,0.1d0,
     &         0.23d0,-0.31d0,0.4d0,estr,bm)
          rot_save(k-3,i)=rot_save(k-3,i)+epsh
        endif
        fdiff=max(fdiff,maxval(abs((bp-bm)/(2.d0*epsh)-
     &       hstr(:,:,j))))
      enddo
      if(fdiff.gt.2.d-7) then
        print *, 'MITC4 assumed strain Hessian error ',fdiff
        stop 25
      endif
      call mitc4p_tl_integral(x,du_save,rot_save,0.1d0,
     &     210000.d0,0.3d0,energy24,fint24,kt24)
      ebase24=energy24
      fbase24=fint24
      kbase24=kt24
      hn4=0.1d0
      call mitc4p_tl_integral_nodal(x,du_save,rot_save,hn4,
     &     210000.d0,0.3d0,energy24,fint24,kt24)
      if(abs(energy24-ebase24).gt.1.d-10*max(1.d0,ebase24))
     &     stop 38
      if(maxval(abs(fint24-fbase24)).gt.
     &     1.d-10*max(1.d0,maxval(abs(fbase24)))) stop 39
      if(maxval(abs(kt24-kbase24)).gt.
     &     1.d-10*max(1.d0,maxval(abs(kbase24)))) stop 40
      hn4=(/0.05d0,0.1d0,0.15d0,0.2d0/)
      call mitc4p_tl_integral_nodal(x,du_save,rot_save,hn4,
     &     210000.d0,0.3d0,energy24,fint24,kt24)
      if(abs(energy24-ebase24).lt.1.d-8*max(1.d0,ebase24))
     &     stop 41
      energy24=ebase24
      fint24=fbase24
      kt24=kbase24
      call mitc4p_recover_nl(x,du_save,rot_save,0.1d0,
     &     210000.d0,0.3d0,str4,ep4)
      hn4=0.1d0
      call mitc4p_recover_nl_nodal(x,du_save,rot_save,hn4,
     &     210000.d0,0.3d0,str4n,ep4n)
      if(maxval(abs(str4-str4n)).gt.
     &     1.d-10*max(1.d0,maxval(abs(str4)))) then
         print *, 'constant/nodal recovery difference ',
     &        maxval(abs(str4-str4n))
         stop 42
       endif
      symerr=maxval(abs(kt24-transpose(kt24)))
      if(symerr.gt.1.d-8*max(1.d0,maxval(abs(kt24)))) stop 26
      if(energy24.le.0.d0.or.maxval(abs(fint24)).le.0.d0) stop 27
      ktbase=kt24
      fdiff=0.d0
      fdscale=max(1.d0,maxval(abs(kt24)))
      epsh=1.d-7
      do j=1,24
        i=(j-1)/6+1
        k=mod(j-1,6)+1
        if(k.le.3) then
          du_save(k,i)=du_save(k,i)+epsh
          call mitc4p_tl_integral(x,du_save,rot_save,0.1d0,
     &         210000.d0,0.3d0,energy24,fplus,kt24)
          du_save(k,i)=du_save(k,i)-2.d0*epsh
          call mitc4p_tl_integral(x,du_save,rot_save,0.1d0,
     &         210000.d0,0.3d0,energy24,fminus,kt24)
          du_save(k,i)=du_save(k,i)+epsh
        else
          rot_save(k-3,i)=rot_save(k-3,i)+epsh
          call mitc4p_tl_integral(x,du_save,rot_save,0.1d0,
     &         210000.d0,0.3d0,energy24,fplus,kt24)
          rot_save(k-3,i)=rot_save(k-3,i)-2.d0*epsh
          call mitc4p_tl_integral(x,du_save,rot_save,0.1d0,
     &         210000.d0,0.3d0,energy24,fminus,kt24)
          rot_save(k-3,i)=rot_save(k-3,i)+epsh
        endif
        fdiff=max(fdiff,maxval(abs((fplus-fminus)/(2.d0*epsh)-
     &       ktbase(:,j))))
      enddo
      if(fdiff.gt.2.d-5*fdscale) then
        print *, 'MITC4 integrated force/tangent error ',fdiff,
     &       ' scaled ',fdiff/fdscale
        stop 32
      endif
      kt24=ktbase
      call mitc4p_tl_incremental_map(rot_save,fint24,kt24)
      symerr=maxval(abs(kt24-transpose(kt24)))
      if(symerr.gt.1.d-5*max(1.d0,maxval(abs(kt24)))) then
        print *, 'MITC4 incremental tangent asymmetry ',symerr
        stop 30
      endif
      du_save=0.d0
      rot_save=0.d0
      do i=1,4
        du_save(1,i)=cos(ang)*x(i,1)-sin(ang)*x(i,2)-x(i,1)
        du_save(2,i)=sin(ang)*x(i,1)+cos(ang)*x(i,2)-x(i,2)
        rot_save(3,i)=ang
      enddo
      call mitc4p_tl_integral(x,du_save,rot_save,0.1d0,
     &     210000.d0,0.3d0,energy24,fint24,kt24)
      if(energy24.gt.1.d-14.or.maxval(abs(fint24)).gt.1.d-8) stop 28
      call mitc4p_tl_drilling_energy(x,du_save,rot_save,8076.923d0,
     &     edrill)
      call mitc4p_tl_drilling_force(x,du_save,rot_save,8076.923d0,
     &     fdrill)
      if(edrill.gt.1.d-14.or.maxval(abs(fdrill)).gt.1.d-7) stop 29
      xpert=x
      call mitc4p_follower_pressure(xpert,2.3d0,fpres,kpres)
      epsp=1.d-6
      fdiff=0.d0
      do j=1,12
        i=(j-1)/3+1
        k=mod(j-1,3)+1
        xpert(i,k)=xpert(i,k)+epsp
        call mitc4p_follower_pressure(xpert,2.3d0,fplus,kt24)
        xpert(i,k)=xpert(i,k)-2.d0*epsp
        call mitc4p_follower_pressure(xpert,2.3d0,fminus,kt24)
        xpert(i,k)=xpert(i,k)+epsp
        fdiff=max(fdiff,maxval(abs((fplus-fminus)/(2.d0*epsp)-
     &       kpres(:,6*(i-1)+k))))
      enddo
      if(fdiff.gt.1.d-8) then
        print *, 'MITC4 pressure tangent error ',fdiff
        stop 31
      endif
      call check_mitc4p_total_response
      call check_mitc4p_reciprocal_basis
      print *, 'PASS MITC4+ local/global and drilling kernel checks'
      print *, 'PASS MITC4+ finite rigid-rotation objectivity and linear limit'
      print *, 'PASS MITC4+ analytical director Hessian'
      print *, 'PASS MITC4+ analytical assumed-strain Hessian'
      print *, 'PASS MITC4+ StVK material/geometric integral'
      print *, 'PASS MITC4+ integrated force/tangent finite difference'
      print *, 'PASS MITC4+ objective drilling under finite rigid rotation'
      print *, 'PASS MITC4+ consistent follower-pressure tangent'
      end

      subroutine check_mitc4p_reciprocal_basis
C     Independent affine-strain check plus D4 node-order invariance on a
C     skew element. A transposed reciprocal basis passes axis-aligned and
C     energy/force finite-difference tests, but fails these checks.
      implicit none
      real*8 x(4,3),xp(4,3),xr(4,3),du(3,4),up(3,4)
      real*8 rv(3,4),rp(3,4),hn(4),hp(4),h,e,nu,g
      real*8 st(6,8),ep(6,8),sp(6,8),epp(6,8),exact(6),sig(6)
      real*8 f(24),fp(24),kt(24,24),kp(24,24),energy,energy_p
      real*8 tm(3,3),tmg(24,24),points(3,4),ppoints(3,4)
      real*8 errf,errk,errs,erre,dist,best
      integer i,j,c,d,mode,shift,reverse,perm(4),idx,base
      integer ip,jp,match,side,other,islot,jslot
      h=0.1d0
      e=210000.d0
      nu=0.3d0
      g=e/(2.d0*(1.d0+nu))
      x(1,:)=(/-10.d0,-10.d0,0.d0/)
      x(2,:)=(/-22.6776695297d0,-22.6776695297d0,0.d0/)
      x(3,:)=(/0.d0,-30.d0,0.d0/)
      x(4,:)=(/0.d0,-10.d0,0.d0/)
      do i=1,4
        du(1,i)=0.001d0*x(i,1)+0.0002d0*x(i,2)
        du(2,i)=-0.0003d0*x(i,1)+0.0007d0*x(i,2)
        du(3,i)=0.0004d0*x(i,1)-0.0005d0*x(i,2)
      enddo
      rv=0.d0
C     E_GL = (F^T F - I)/2, with tensor shear in slots xy,xz,yz.
      exact(1)=0.001d0+0.5d0*(0.001d0**2+0.0003d0**2+
     &     0.0004d0**2)
      exact(2)=0.0007d0+0.5d0*(0.0002d0**2+0.0007d0**2+
     &     0.0005d0**2)
      exact(3)=-nu*(exact(1)+exact(2))/(1.d0-nu)
      exact(4)=0.5d0*(1.001d0*0.0002d0-
     &     0.0003d0*1.0007d0-0.0004d0*0.0005d0)
      exact(5)=0.5d0*0.0004d0
      exact(6)=-0.5d0*0.0005d0
      sig(1)=e/(1.d0-nu**2)*(exact(1)+nu*exact(2))
      sig(2)=e/(1.d0-nu**2)*(exact(2)+nu*exact(1))
      sig(3)=0.d0
      sig(4)=2.d0*g*exact(4)
      sig(5:6)=5.d0*g*exact(5:6)/3.d0
      hn=h
      do mode=1,2
        if(mode.eq.1) then
          call mitc4p_recover_nl(x,du,rv,h,e,nu,st,ep)
        else
          call mitc4p_recover_nl_nodal(x,du,rv,hn,e,nu,st,ep)
        endif
        do i=1,8
          if(maxval(abs(st(:,i)-sig)).gt.1.d-8.or.
     &       maxval(abs(ep(:,i)-exact)).gt.1.d-12) then
            print *, 'MITC4 skew affine recovery error, mode ',mode
            print *, 'stress ',st(:,i),' expected ',sig
            print *, 'strain ',ep(:,i),' expected ',exact
            stop 43
          endif
        enddo
      enddo
C     Tilt the actual annular trapezoid; use arbitrary total translations
C     and rotations so all three global stress/shear components are tested.
      do i=1,4
        xr(i,:)=(/x(i,1)+3.d0,0.8d0*x(i,2)-2.d0,
     &       0.6d0*x(i,2)+4.d0/)
        do j=1,3
          du(j,i)=0.03d0*sin(dble(3*i+j))
          rv(j,i)=0.08d0*cos(dble(2*i+j))
        enddo
      enddo
      x=xr
      hn=(/0.05d0,0.10d0,0.15d0,0.20d0/)
      call mitc4p_probe_gauss_points(x,points)
      do mode=1,2
        if(mode.eq.1) then
          call mitc4p_tl_integral(x,du,rv,h,e,nu,energy,f,kt)
          call mitc4p_recover_nl(x,du,rv,h,e,nu,st,ep)
        else
          call mitc4p_tl_integral_nodal(x,du,rv,hn,e,nu,
     &         energy,f,kt)
          call mitc4p_recover_nl_nodal(x,du,rv,hn,e,nu,st,ep)
        endif
        call mitc4p_csys(x,tm,tmg)
        f=matmul(transpose(tmg),f)
        kt=matmul(transpose(tmg),matmul(kt,tmg))
        do reverse=0,1
          do shift=0,3
            do i=1,4
              idx=mod(i-1+shift,4)
              if(reverse.eq.1) idx=mod(4-idx,4)
              perm(i)=idx+1
              xp(i,:)=x(perm(i),:)
              up(:,i)=du(:,perm(i))
              rp(:,i)=rv(:,perm(i))
              hp(i)=hn(perm(i))
            enddo
            if(mode.eq.1) then
              call mitc4p_tl_integral(xp,up,rp,h,e,nu,
     &             energy_p,fp,kp)
              call mitc4p_recover_nl(xp,up,rp,h,e,nu,sp,epp)
            else
              call mitc4p_tl_integral_nodal(xp,up,rp,hp,e,nu,
     &             energy_p,fp,kp)
              call mitc4p_recover_nl_nodal(xp,up,rp,hp,e,nu,sp,epp)
            endif
            call mitc4p_csys(xp,tm,tmg)
            fp=matmul(transpose(tmg),fp)
            kp=matmul(transpose(tmg),matmul(kp,tmg))
            errf=0.d0
            errk=0.d0
            do i=1,4
              do c=1,6
                idx=6*(i-1)+c
                base=6*(perm(i)-1)+c
                errf=max(errf,abs(fp(idx)-f(base)))
                do j=1,4
                  do d=1,6
                    errk=max(errk,abs(kp(idx,6*(j-1)+d)-
     &                   kt(base,6*(perm(j)-1)+d)))
                  enddo
                enddo
              enddo
            enddo
C           Match Gauss sites by world position, swapping section faces
C           when the element's normal is reversed.
            call mitc4p_probe_gauss_points(xp,ppoints)
            errs=0.d0
            erre=0.d0
            do ip=1,4
              best=huge(1.d0)
              match=0
              do jp=1,4
                dist=sum((ppoints(:,ip)-points(:,jp))**2)
                if(dist.lt.best) then
                  best=dist
                  match=jp
                endif
              enddo
              if(best.gt.1.d-20) stop 44
              do side=1,2
                other=side
                if(reverse.eq.1) other=3-side
                islot=2*(ip-1)+side
                jslot=2*(match-1)+other
                errs=max(errs,maxval(abs(sp(:,islot)-st(:,jslot))))
                erre=max(erre,maxval(abs(epp(:,islot)-ep(:,jslot))))
              enddo
            enddo
            if(abs(energy_p-energy).gt.1.d-10*max(1.d0,energy)
     &       .or.errf.gt.1.d-9*max(1.d0,maxval(abs(f)))
     &       .or.errk.gt.1.d-9*max(1.d0,maxval(abs(kt)))
     &       .or.errs.gt.1.d-9*max(1.d0,maxval(abs(st)))
     &       .or.erre.gt.1.d-10) then
              print *, 'MITC4 skew node-order invariance error ',
     &             mode,reverse,shift
              print *, 'energy,force,tangent,stress,strain ',
     &             energy_p-energy,errf,errk,errs,erre
              stop 45
            endif
          enddo
        enddo
      enddo
      print *, 'PASS MITC4+ skew affine stress/strain recovery'
      print *, 'PASS MITC4+ skew energy/force/tangent/recovery',
     &     ' cyclic/reversed-node invariance; constant/nodal thickness'
      end

      subroutine mitc4p_probe_gauss_points(x,points)
      implicit none
      real*8 x(4,3),points(3,4),q(2),r,s,n(4)
      integer i,j,ip,k
      q=(/-1.d0/sqrt(3.d0),1.d0/sqrt(3.d0)/)
      do j=1,2
        do i=1,2
          r=q(i)
          s=q(j)
          n=(/(1.d0-r)*(1.d0-s),(1.d0+r)*(1.d0-s),
     &         (1.d0+r)*(1.d0+s),(1.d0-r)*(1.d0+s)/)/4.d0
          ip=i+2*(j-1)
          points(:,ip)=0.d0
          do k=1,4
            points(:,ip)=points(:,ip)+n(k)*x(k,:)
          enddo
        enddo
      enddo
      end

      subroutine check_mitc4p_total_response
      implicit none
      real*8 x(4,3),xr(4,3),du(3,4),rv(3,4),up(3,4),rp(3,4)
      real*8 f(24),fp(24),fm(24),kt(24,24),dummy(24,24)
      real*8 energy
      real*8 eps,err,scale,h,g,dm(3,3),db(3,3),ds(2,2),kl(24,24)
      real*8 stress(6,8),strain(6,8)
      integer i,j,c,n,icase
      h=0.1d0
      g=210000.d0/(2.d0*1.3d0)
      x(1,:)=(/0.d0,0.d0,0.d0/)
      x(2,:)=(/2.d0,0.d0,0.d0/)
      x(3,:)=(/2.d0,1.d0,0.d0/)
      x(4,:)=(/0.d0,1.d0,0.d0/)
      du=0.d0
      rv=0.d0
      call mitc4p_tl_integral(x,du,rv,h,210000.d0,0.3d0,
     &     energy,f,kt)
      dm=0.d0
      dm(1,1)=210000.d0/(1.d0-0.3d0**2)*h
      dm(2,2)=dm(1,1)
      dm(1,2)=0.3d0*dm(1,1)
      dm(2,1)=dm(1,2)
      dm(3,3)=g*h
      db=dm*h*h/12.d0
      ds=0.d0
      ds(1,1)=5.d0*g*h/6.d0
      ds(2,2)=ds(1,1)
      call mitc4p_kglobal(x,dm,db,ds,kl)
C     Transverse translation columns exclude membrane/drilling terms.
C     Check the physical shear scale, not just force/tangent consistency.
      do i=3,24,6
        if(maxval(abs(kt(:,i)-kl(:,i))).gt.1.d-8*
     &       maxval(abs(kl))) stop 33
      enddo
      du(3,:)=1.d-4*x(:,1)
      call mitc4p_recover_nl(x,du,rv,h,210000.d0,0.3d0,
     &     stress,strain)
      if(maxval(abs(stress(5,:)-5.d0*g*1.d-4/6.d0)).gt.
     &     1.d-8) then
        print *, 'MITC4 recovered shear ',stress(5,:),
     &       ' expected ',5.d0*g*1.d-4/6.d0
        stop 35
      endif
      if(maxval(abs(strain(5,:)-0.5d-4)).gt.1.d-12) stop 36
      do icase=1,2
        if(icase.eq.2) then
          x(3,:)=(/2.3d0,1.2d0,0.d0/)
          x(4,:)=(/-0.2d0,0.9d0,0.d0/)
        endif
C       Tilt and translate the element so local/global confusion is visible.
        do i=1,4
          xr(i,:)=(/x(i,1)+3.d0,0.8d0*x(i,2)-2.d0,
     &         0.6d0*x(i,2)+4.d0/)
          do j=1,3
            du(j,i)=0.03d0*sin(dble(3*i+j))
            rv(j,i)=0.08d0*cos(dble(2*i+j))
          enddo
        enddo
        call mitc4p_probe_response(xr,du,rv,h,f,kt)
        scale=max(1.d0,maxval(abs(kt)))
        err=0.d0
        eps=1.d-5
        do j=1,24
          n=(j-1)/6+1
          c=mod(j-1,6)+1
          up=du
          rp=rv
          if(c.le.3) then
            up(c,n)=du(c,n)+eps
          else
            rp(c-3,n)=rv(c-3,n)+eps
          endif
          call mitc4p_probe_response(xr,up,rp,h,fp,dummy)
          if(c.le.3) then
            up(c,n)=du(c,n)-eps
          else
            rp(c-3,n)=rv(c-3,n)-eps
          endif
          call mitc4p_probe_response(xr,up,rp,h,fm,dummy)
          err=max(err,maxval(abs((fp-fm)/(2.d0*eps)-kt(:,j))))
        enddo
        if(err.gt.2.d-5*scale) then
          print *, 'MITC4 total global response error ',err/scale
          stop 34
        endif
      enddo
      print *, 'PASS MITC4+ physical transverse shear linear limit'
      print *, 'PASS MITC4+ global tangent including drilling Hessian'
      end

      subroutine mitc4p_probe_response(x,du,rv,h,f,kt)
      implicit none
      real*8 x(4,3),du(3,4),rv(3,4),h,f(24),kt(24,24)
      real*8 tm(3,3),tmg(24,24),kd(24,24),fd(24),energy,gamma
      real*8 aoff(24,24),state(6,4),uoff(24),um(3,4),rm(3,4)
      gamma=210000.d0/(2.d0*1.3d0)*h
      call mitc4p_offset_matrix(x,h,0.35d0,aoff)
      state(1:3,:)=du
      state(4:6,:)=rv
      uoff=matmul(aoff,reshape(state,(/24/)))
      state=reshape(uoff,(/6,4/))
      um=state(1:3,:)
      rm=state(4:6,:)
      call mitc4p_tl_integral(x,um,rm,h,210000.d0,0.3d0,
     &     energy,f,kt)
      call mitc4p_csys(x,tm,tmg)
      f=matmul(transpose(tmg),f)
      kt=matmul(transpose(tmg),matmul(kt,tmg))
      call mitc4p_tl_drilling_force(x,um,rm,gamma,fd)
      call mitc4p_tl_drilling_tangent(x,um,rm,gamma,kd)
      f=matmul(transpose(aoff),f+fd)
      kt=matmul(transpose(aoff),matmul(kt+kd,aoff))
      end
