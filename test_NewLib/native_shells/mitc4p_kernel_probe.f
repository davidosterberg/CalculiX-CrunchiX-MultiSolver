      program mitc4p_kernel_probe
      implicit none
      real*8 x(4,3),dm(3,3),db(3,3),ds(2,2)
      real*8 km(24,24),kb(24,24),ks(24,24),kt(24,24)
      real*8 u(24),r(24),error,scale
      integer i,j,icase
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
      enddo
      print *, 'PASS MITC4+ membrane, bending and shear kernel checks'
      end
