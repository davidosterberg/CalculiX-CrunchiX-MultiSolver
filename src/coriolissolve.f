!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2015 Guido Dhondt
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
      subroutine coriolissolve(cc,nev,a,b,x,eiga,eigb,eigcorio,iter,d,
     &  temp,nevcomplex)
!
!     solves for the complex eigenfrequencies w due to Coriolis 
!     forces:
!
!        (D - w**2 I + i w C) x = 0 ,  D=diag(d) ,  C=cc=-C^T
!
!     with l=i*w (motion exp(l*t)), z1=sqrt|D| x and z2=l x this is
!     a standard real eigenvalue problem of order 2*nev:
!
!        |     0           sqrt|D| | |z1|     |z1|
!        |                         | |  | = l |  |
!        | -sgn(D)sqrt|D|    -C    | |z2|     |z2|
!
!     solved by one call of LAPACK routine dgeev. If all d>=0 the
!     matrix is skew-symmetric, i.e. all frequencies w are real.
!
!     iter and temp are not used any more
!
      implicit none
!
      integer nev,iter(*),n2,i,j,k,m,nreal,kzero,jmin,nevcomplex,
     &  nevcomplexmax,lwork,info
!
!     a and b: complexfreq.c allocates 4*nev*nev real*8 words for each
!     of them, which is the size of a real (2*nev,2*nev) field
!
      real*8 cc(nev,*),d(*),a(2*nev,*),b(2*nev,*),eiga(*),eigb(*),
     &  temp(*),scale,size,dummy(1)
      real*8, dimension(:), allocatable :: work
!
      complex*16 x(nev,*),eigcorio(*),xmax
!
      n2=2*nev
      nevcomplexmax=nevcomplex
      nevcomplex=min(nevcomplexmax,nev)
!
!     all frequencies are divided by scale
!
      scale=0.d0
      do i=1,nev
         scale=max(scale,dsqrt(dabs(d(i))))
         do j=1,nev
            scale=max(scale,dabs(cc(i,j)))
         enddo
      enddo
      if(scale.eq.0.d0) scale=1.d0
!
!     setting up the matrix (C has a zero diagonal)
!
      do j=1,n2
         do i=1,n2
            a(i,j)=0.d0
         enddo
      enddo
      do i=1,nev
         a(i,nev+i)=dsqrt(dabs(d(i)))/scale
         a(nev+i,i)=-dsign(a(i,nev+i),d(i))
         do j=1,nev
            if(j.ne.i) a(nev+i,nev+j)=-cc(i,j)/scale
         enddo
      enddo
!
!     solving: l/scale=eiga+i*eigb, eigenvectors in b
!
      lwork=4*n2
      allocate(work(lwork))
      call dgeev('N','V',n2,a,n2,eiga,eigb,dummy,1,b,n2,work,lwork,
     &     info)
      deallocate(work)
      if(info.ne.0) then
         write(*,*) '*ERROR in coriolissolve: fatal error'
         write(*,*) '       in dgeev; info=',info
         call exit(201)
      endif
!
!     w and -conjg(w) describe the same real motion: one of them is
!     kept, i.e. the one with Re(w)=eigb>0 or, for the values with
!     Re(w)=0, the half which grows most. Exactly nev values are
!     left; eigb(j)=-1 means that value j is not (or no longer)
!     available
!
      nreal=0
      do j=1,n2
         if(eigb(j).eq.0.d0) nreal=nreal+1
      enddo
      do i=1,nreal/2
         jmin=0
         do j=1,n2
            if(eigb(j).ne.0.d0) cycle
            if(jmin.eq.0) jmin=j
            if(eiga(j).lt.eiga(jmin)) jmin=j
         enddo
         eigb(jmin)=-1.d0
      enddo
!
!     storing the nevcomplex values with the smallest |w|
!
      kzero=0
      do m=1,nevcomplex
         size=1.d30
         do j=1,n2
            if(eigb(j).ge.0.d0)
     &           size=min(size,cdabs(dcmplx(eiga(j),eigb(j))))
         enddo
!
!        for equal |w| the growing motion comes first
!
         jmin=0
         do j=1,n2
            if(eigb(j).lt.0.d0) cycle
            if(cdabs(dcmplx(eiga(j),eigb(j))).gt.size*(1.d0+1.d-8))
     &           cycle
            if(jmin.eq.0) jmin=j
            if(eiga(j).gt.eiga(jmin)) jmin=j
         enddo
!
!        w=-i*l; eigenvector x=z2 (for a complex value the imaginary
!        part is in the next column)
!
         eigcorio(m)=dcmplx(eigb(jmin),-eiga(jmin))*scale
         do k=1,nev
            if(eigb(jmin).gt.0.d0) then
               x(k,m)=dcmplx(b(nev+k,jmin),b(nev+k,jmin+1))
            else
               x(k,m)=b(nev+k,jmin)
            endif
         enddo
         eigb(jmin)=-1.d0
!
!        w=0 (z2=0) belongs to a mode without stiffness: each of
!        these modes is used once
!
         if(size.lt.1.d-12) then
            do i=kzero+1,nev
               if(d(i).ne.0.d0) cycle
               kzero=i
               eigcorio(m)=(0.d0,0.d0)
               do k=1,nev
                  x(k,m)=(0.d0,0.d0)
               enddo
               x(i,m)=(1.d0,0.d0)
               exit
            enddo
         endif
!
!        normalization: largest component = 1
!
         xmax=(0.d0,0.d0)
         do k=1,nev
            if(cdabs(x(k,m)).gt.cdabs(xmax)) xmax=x(k,m)
         enddo
         do k=1,nev
            x(k,m)=x(k,m)/xmax
         enddo
      enddo
!
!     growing motions (unstable) should not be left out silently
!
      do j=1,n2
         if((eigb(j).ge.0.d0).and.(eiga(j).gt.1.d-5)) then
            write(*,*) '*WARNING in coriolissolve: unstable'
            write(*,*) '         eigenfrequency not stored:',
     &           eigb(j)*scale,-eiga(j)*scale
            write(*,*) '         request more eigenfrequencies'
            write(*,*)
         endif
      enddo
!
      if(nevcomplex.lt.nevcomplexmax) then
         write(*,*) '*WARNING in coriolissolve: not all requested'
         write(*,*) '         eigenvalues found'
         write(*,*) '         number of requested eigenvalues:',
     &       nevcomplexmax
         write(*,*) '         number of eigenvalues found:',nevcomplex
         write(*,*)
      endif
!     
      return
      end
      
