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
      subroutine slavesize(ntie,tieset,nset,set,istartset,iendset,
     &     ialset,nk,ipoface,nodface,maxface,maxnoel)
!
!     upper bounds for the number of slave faces (maxface) and the
!     number of slave nodes of these faces (maxnoel), summed over all
!     contact pairs, as stored by tiefaccont.f
!
      implicit none
!
      character*81 tieset(3,*),set(*),slavset
!
      integer ntie,nset,istartset(*),iendset(*),ialset(*),nk,
     &     ipoface(*),nodface(5,*),maxface,maxnoel,i,j,k,l,id,
     &     index1,islav,ipos,nface,nodal
!
      integer,dimension(:),allocatable::nfacenode
!
!     nfacenode(i): number of external faces to which node i belongs
!     (as in tiefaccont.f at most four nodes of a face are considered)
!
      allocate(nfacenode(nk))
      nfacenode=0
      do i=1,nk
        index1=ipoface(i)
        do while(index1.ne.0)
          nfacenode(i)=nfacenode(i)+1
          do k=1,3
            j=nodface(k,index1)
            if(j.gt.0) nfacenode(j)=nfacenode(j)+1
          enddo
          index1=nodface(5,index1)
        enddo
      enddo
!
      maxface=0
      maxnoel=0
!
      do i=1,ntie
        if((tieset(1,i)(81:81).ne.'C').and.
     &       (tieset(1,i)(81:81).ne.'-')) cycle
        slavset=tieset(2,i)
        ipos=index(slavset,' ')-1
!
!       nodal or facial slave surface
!
        nodal=1
        islav=nset+1
        call cident81(set,slavset,nset,id)
        if(id.gt.0) then
          if(slavset.eq.set(id)) islav=id
        endif
        if(islav.gt.nset) then
          nodal=0
          do j=1,nset
            if((set(j)(1:ipos-1).eq.slavset(1:ipos-1)).and.
     &           (set(j)(ipos:ipos).eq.'T')) then
              islav=j
              exit
            endif
          enddo
        elseif(slavset(ipos:ipos).eq.'T') then
          nodal=0
        endif
        if(islav.gt.nset) cycle
!
        nface=0
        do j=istartset(islav),iendset(islav)
          if(ialset(j).gt.0) then
            nface=nface+1
            if(nodal.eq.1) maxnoel=maxnoel+nfacenode(ialset(j))
          else
            l=ialset(j-2)
            do
              l=l-ialset(j)
              if(l.ge.ialset(j-1)) exit
              nface=nface+1
              if(nodal.eq.1) maxnoel=maxnoel+nfacenode(l)
            enddo
          endif
        enddo
        if(nodal.eq.0) then
          maxface=maxface+nface
          maxnoel=maxnoel+8*nface
        endif
      enddo
!
!     each node of a nodal slave surface adds at most the faces to
!     which it belongs
!
      maxface=maxface+maxnoel
!
      deallocate(nfacenode)
!
      return
      end
