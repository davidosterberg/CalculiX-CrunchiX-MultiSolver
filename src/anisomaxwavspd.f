!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2007 Guido Dhondt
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
      subroutine anisomaxwavspd(stiff,rho,iorth,wavspd)
!
!     Calculates the propagation wave speed in a material, up to its 21 
!     constants. Subroutine for calcmatwavsps.f
!
!     Based on the procedure in:
!     C. Lane. The Development of a 2D Ultrasonic Array Inspection 
!     for Single Crystal Turbine Blades.
!     Switzerland: Springer International Publishing, 2014.
!
!      CARLO MONJARAZ TEC (CMT)
!
!       INPUT:
!       
!       stiff: double(21) - The elasticity vector, containing 21 entries. 
!             If the material is orthotropic, only the first 9 are
!             used, in the order of the orthotropic material card.
!             
!        rho: double - Density of the material
!        
!       iorth: INTEGER - if the value is 1: material is orthotropic
!                        for other values: material is fully anisotropic
!                        
!       OUTPUT:
!       
!       wavspd
!
      implicit none
!     
      integer i,j,k,im,imin,jm,jmin,iorth,l,m,ntheta,iter,ndim,matz,
     &       ier
!
      real*8 stiff(21),c(3,3,3,3),rho,xi(-1:1,-1:1),et(-1:1,-1:1),
     &       wavspd,d1,distmin,a,pi,h,phi,theta,xn(3),g(3,3),al(3),
     &       alz(3,3),b1,b2,b3,rhoc2
!     
!     filling matrix c; orthotropic: stiff(7)=C1212, stiff(8)=C1313,
!     stiff(9)=C2323
!       
      if(iorth.eq.1)then
         call orthotropic(stiff,c)
      else
         call anisotropic(stiff,c)
      endif
!
      d1=1.d0
!
      xi(0,0)=0.d0
      et(0,0)=0.d0
      call inversewavspd(xi(0,0),et(0,0),c,rho,a)
      distmin=a
      imin=0
      jmin=0
!
      do k=1,8
!
!     initialisation
!
         d1=d1/10.d0
!     
         do i=-1,1
            do j=-1,1
               if((i.eq.0).and.(j.eq.0)) cycle
!
               xi(i,j)=xi(0,0)+i*d1
               et(i,j)=et(0,0)+j*d1
!
!              check whether inside the (-1,1)x(-1,1) domain
!
               if((xi(i,j).le.1.d0).and.
     &              (xi(i,j).ge.-1.d0).and.
     &              (et(i,j).le.1.d0).and.
     &              (et(i,j).ge.-1.d0)) then
                  call inversewavspd(xi(i,j),et(i,j),c,rho,a)
!     
!                 checking for smallest initial distance
!     
                  if(a.lt.distmin) then
                     distmin=a
                     imin=i
                     jmin=j
                  endif
               endif
!
            enddo
         enddo
!     
!     minimizing the distance from the face to the node
!     
         do
!     
!     exit if minimum found
!     
            if((imin.eq.0).and.(jmin.eq.0)) exit
!
!           new center of 3x3 matrix
!
            xi(0,0)=xi(imin,jmin)
            et(0,0)=et(imin,jmin)
!
            im=imin
            jm=jmin
!
            imin=0
            jmin=0
!     
            do i=-1,1
               do j=-1,1
                  if((i+im.lt.-1).or.(i+im.gt.1).or.
     &                 (j+jm.lt.-1).or.(j+jm.gt.1)) then
!
                     xi(i,j)=xi(0,0)+i*d1
                     et(i,j)=et(0,0)+j*d1
!
!              check whether inside the (-1,1)x(-1,1) domain
!
                     if((xi(i,j).le.1.d0).and.
     &                  (xi(i,j).ge.-1.d0).and.
     &                  (et(i,j).le.1.d0).and.
     &                  (et(i,j).ge.-1.d0)) then
                        call inversewavspd(xi(i,j),et(i,j),c,rho,a)
!
!                       check for new minimum
!
                        if(a.lt.distmin) then
                           distmin=a
                           imin=i
                           jmin=j
                        endif
                     endif
!
                  endif
               enddo
            enddo
         enddo
      enddo
!
      call inversewavspd(xi(0,0),et(0,0),c,rho,a)
!
      wavspd=1.d0/a
!
!     The search above climbs from the global x-direction to the
!     nearest maximum, which need not be the largest one. Therefore,
!     all directions are checked:
!
!     G_ik(n)=n_j*C_ijkl*n_l (Christoffel); M=rho*c**2 is the maximum
!     of G_ik(n)*p_i*p_k over all unit vectors n and p. Let it be
!     reached for n0,p0. For fixed p0 this is a nonnegative quadratic
!     form in n with largest eigenvalue M and eigenvector n0, so
!
!        largest eigenvalue of G(n) >= M*cos(n,n0)**2
!
!     The grid below has for each n0 a direction n (or -n) with
!     cos(n,n0) >= 1-h**2/4 = 0.99901. So if G(n) has no eigenvalue
!     above rho*wavspd**2 on the grid, wavspd is less than 0.1 % below
!     the largest wave speed.
!
!     If there is one, its eigenvector p is the next direction: due to
!     the symmetry of C, n and p can be exchanged and the largest
!     eigenvalue of G(p) is not smaller than the one of G(n).
!
      pi=4.d0*datan(1.d0)
      h=pi/50.d0
      ndim=3
      matz=1
!
      do i=1,25
        phi=(i-0.5d0)*h
        ntheta=int(2.d0*pi*dsin(i*h)/h)+1
        do j=1,ntheta
          theta=2.d0*pi*j/ntheta
          xn(1)=dcos(theta)*dsin(phi)
          xn(2)=dsin(theta)*dsin(phi)
          xn(3)=dcos(phi)
!
!         a gain of less than 1.d-8 is no reason to leave the result
!         of the search above
!
          rhoc2=rho*wavspd**2*(1.d0+1.d-8)
          do iter=1,1000
            do k=1,3
              do l=1,k
                g(k,l)=0.d0
                do m=1,3
                  g(k,l)=g(k,l)+xn(m)*(c(k,m,l,1)*xn(1)+
     &                 c(k,m,l,2)*xn(2)+c(k,m,l,3)*xn(3))
                enddo
                g(l,k)=g(k,l)
              enddo
            enddo
!
!           no eigenvalue above rhoc2 <=> rhoc2*I-G is positive
!           definite <=> its leading minors are positive
!
            b1=rhoc2-g(1,1)
            b2=b1*(rhoc2-g(2,2))-g(2,1)**2
            b3=(rhoc2-g(3,3))*b2-b1*g(3,2)**2
     &           -(rhoc2-g(2,2))*g(3,1)**2-2.d0*g(2,1)*g(3,1)*g(3,2)
            if(.not.((b1.le.0.d0).or.(b2.le.0.d0).or.
     &           (b3.le.0.d0))) exit
!
            call eigsymd(ndim,g,al,matz,alz,ier)
            wavspd=dsqrt(al(3)/rho)
            rhoc2=al(3)*(1.d0+1.d-12)
            do k=1,3
              xn(k)=alz(k,3)
            enddo
          enddo
        enddo
      enddo
!     
      return
      end
      
