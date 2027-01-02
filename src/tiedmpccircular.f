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
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the 
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine tiedmpccircular(node,idir,nodef,ratio,nnodelem,ipompc,
     &     nodempc,coefmpc,labmpc,nmpc,ikmpc,ilmpc,nmpc1,nmpc2,
     &     icircular)
!
!     checks a tied equation
!
!       u(node,idir) = sum ratio(k)*u(nodef(k),idir)
!
!     before it is generated. Each side is expressed by independent
!     degrees of freedom with the help of the existing linear MPC's.
!
!     icircular=1: a degree of freedom occurs on both sides. The
!                  coefficient of the dependent term may vanish
!     icircular=0: the sides are independent of each other
!
!     nmpc1>=0: a circular equation is only reported if an MPC with
!               nmpc1 < number of the MPC <= nmpc2 was used
!
      implicit none
!
      character*20 labmpc(*)
!
      integer node,idir,nodef(*),nnodelem,ipompc(*),nodempc(3,*),nmpc,
     &     ikmpc(*),ilmpc(*),nmpc1,nmpc2,icircular,i,k,nleft,nall,iused
!
      integer,allocatable::list(:),itmp(:)
!
      real*8 ratio(*),coefmpc(*)
!
      allocate(list(100))
      iused=0
      if(nmpc1.lt.0) iused=1
!
!     degrees of freedom of the left side
!
      nall=0
      call add(8*(node-1)+idir,1)
      call expand(1)
      nleft=nall
!
!     degrees of freedom of the right side
!
      do k=1,nnodelem
        if(dabs(ratio(k)).lt.1.d-10) cycle
        call add(8*(nodef(k)-1)+idir,nleft+1)
      enddo
      call expand(nleft+1)
!
!     common degrees of freedom
!
      icircular=0
      if(iused.eq.1) then
        do k=nleft+1,nall
          do i=1,nleft
            if(list(k).eq.list(i)) icircular=1
          enddo
        enddo
      endif
!
      deallocate(list)
      return
!
      contains
!
!     adds a degree of freedom, unless it is already in list(i1..nall)
!
      subroutine add(idof,i1)
      integer idof,i1,ii
      do ii=i1,nall
        if(list(ii).eq.idof) return
      enddo
      if(nall.eq.size(list)) then
        allocate(itmp(2*nall))
        itmp(1:nall)=list(1:nall)
        call move_alloc(itmp,list)
      endif
      nall=nall+1
      list(nall)=idof
      end subroutine add
!
!     adds the independent terms of the MPC's of all dependent degrees
!     of freedom in list(i1..nall); each one is treated once
!
      subroutine expand(i1)
      integer i1,ii,id,impc,index
      ii=i1
      do
        if(ii.gt.nall) exit
        call nident(ikmpc,list(ii),nmpc,id)
        impc=0
        if(id.gt.0) then
          if(ikmpc(id).eq.list(ii)) impc=ilmpc(id)
        endif
        if(impc.gt.0) then
          if(labmpc(impc).ne.'                    ') impc=0
        endif
        if(impc.gt.0) then
          if((impc.gt.nmpc1).and.(impc.le.nmpc2)) iused=1
          index=nodempc(3,ipompc(impc))
          do
            if(index.eq.0) exit
            if(dabs(coefmpc(index)).gt.1.d-10) then
              call add(8*(nodempc(1,index)-1)+nodempc(2,index),i1)
            endif
            index=nodempc(3,index)
          enddo
        endif
        ii=ii+1
      enddo
      end subroutine expand
!
      end
