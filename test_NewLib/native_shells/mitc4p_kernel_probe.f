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
      real*8 fint24(24),kt24(24,24),energy24,symerr
      real*8 fdrill(24),edrill
      real*8 xpert(4,3),fpres(24),fplus(24),fminus(24)
      real*8 kpres(24,24),epsp
      integer i,j,k,p,icase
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
      symerr=maxval(abs(kt24-transpose(kt24)))
      if(symerr.gt.1.d-8*max(1.d0,maxval(abs(kt24)))) stop 26
      if(energy24.le.0.d0.or.maxval(abs(fint24)).le.0.d0) stop 27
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
      print *, 'PASS MITC4+ local/global and drilling kernel checks'
      print *, 'PASS MITC4+ finite rigid-rotation objectivity and linear limit'
      print *, 'PASS MITC4+ analytical director Hessian'
      print *, 'PASS MITC4+ analytical assumed-strain Hessian'
      print *, 'PASS MITC4+ StVK material/geometric integral'
      print *, 'PASS MITC4+ objective drilling under finite rigid rotation'
      print *, 'PASS MITC4+ consistent follower-pressure tangent'
      end
