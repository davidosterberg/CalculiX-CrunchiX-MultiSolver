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
      subroutine gen3dexplicit(ipompc,nodempc,coefmpc,nmpc,nmpc_,
     &     mpcfree,ikmpc,ilmpc,labmpc,nk,nk_,co,vold,veold,mi,node,
     &     knod,nc)
!
!     explicit dynamics: node "node" of a shell, membrane, beam or
!     truss element is connected to the nc corner nodes n_k of the
!     expanded section by (nc=2: nodes 1 and 3 in knod; nc=4: nodes
!     1 to 4)
!
!        u(n_1)+..+u(n_nc)=nc*u(node)                              (1)
!
!     Eliminating u(n_1) yields off-diagonal terms in the mass matrix,
!     which are dropped in explicit calculations: the mass would be
!     wrong. Therefore, the displacements of the section are replaced
!     by their mean value and nc-1 differences d_j (one new node for
!     each j):
!
!        u(n_k)=u(node)+sum_j s(j,k)*d_j,   s(j,k)=+1 or -1        (2)
!
!     The rows of s are orthogonal to each other and to (1,..,1). If
!     all nodes n_k have the mass m, the kinetic energy is
!     nc*m/2*(v(node)**2+sum_j v(d_j)**2): the mass matrix is
!     diagonal. (2) is equivalent to (1); it suffices to generate (2)
!     for k=2,..,nc: (1) and (2) then yield (2) for k=1.
!
      implicit none
!
      character*20 labmpc(*)
!
      integer ipompc(*),nodempc(3,*),nmpc,nmpc_,mpcfree,ikmpc(*),
     &     ilmpc(*),nk,nk_,mi(*),node,knod(*),nc,idir,idof,id,j,k,l,
     &     n(4),is(3,4),nsum,index,new
!
      real*8 coefmpc(*),co(3,*),vold(0:mi(2),*),veold(0:mi(2),*),
     &     coefnode
!
      data is /1,1,1,-1,1,-1,-1,-1,1,1,-1,-1/
!
      do k=1,nc
        n(k)=knod(k)
      enddo
      if(nc.eq.2) n(2)=knod(3)
!
      new=0
      loop: do idir=1,3
!
!       looking for equation (1)
!
        idof=8*(n(1)-1)+idir
        call nident(ikmpc,idof,nmpc,id)
        if(id.eq.0) cycle
        if(ikmpc(id).ne.idof) cycle
        if(labmpc(ilmpc(id)).ne.'                    ') cycle
        nsum=0
        coefnode=0.d0
        index=ipompc(ilmpc(id))
        do
          if(index.eq.0) exit
          if(nodempc(2,index).ne.idir) cycle loop
          if(nodempc(1,index).eq.node) then
            coefnode=coefmpc(index)
          else
            do k=1,nc
              if(nodempc(1,index).eq.n(k)) exit
            enddo
            if(k.gt.nc) cycle loop
            if(dabs(coefmpc(index)-1.d0).gt.1.d-10) cycle loop
            nsum=nsum+1
          endif
          index=nodempc(3,index)
        enddo
        if(nsum.ne.nc) cycle
!
!       no other node of the section may be dependent
!
        do k=2,nc
          idof=8*(n(k)-1)+idir
          call nident(ikmpc,idof,nmpc,id)
          if(id.gt.0) then
            if(ikmpc(id).eq.idof) cycle loop
          endif
        enddo
!
!       nodes for the differences d_j
!
        if(new.eq.0) then
          new=nk+1
          nk=nk+nc-1
          if(nk.gt.nk_) then
            write(*,*) '*ERROR in gen3dexplicit: increase nk_'
            call exit(201)
          endif
          do j=0,nc-2
            do l=1,3
              co(l,new+j)=co(l,node)
              vold(l,new+j)=0.d0
              veold(l,new+j)=0.d0
            enddo
          enddo
        endif
!
!       actual values of d_j (nonzero if the explicit step is not the
!       first step)
!
        do j=1,nc-1
          do k=1,nc
            vold(idir,new+j-1)=vold(idir,new+j-1)+
     &           is(j,k)*vold(idir,n(k))/nc
            veold(idir,new+j-1)=veold(idir,new+j-1)+
     &           is(j,k)*veold(idir,n(k))/nc
          enddo
        enddo
!
!       equation (2)
!
        do k=2,nc
          idof=8*(n(k)-1)+idir
          call nident(ikmpc,idof,nmpc,id)
          nmpc=nmpc+1
          if(nmpc.gt.nmpc_) then
            write(*,*) '*ERROR in gen3dexplicit: increase nmpc_'
            call exit(201)
          endif
          labmpc(nmpc)='                    '
          ipompc(nmpc)=mpcfree
          do l=nmpc,id+2,-1
            ikmpc(l)=ikmpc(l-1)
            ilmpc(l)=ilmpc(l-1)
          enddo
          ikmpc(id+1)=idof
          ilmpc(id+1)=nmpc
!
!         terms: n_k, node, d_1,..,d_(nc-1)
!
          do j=-1,nc-1
            index=mpcfree
            if(j.eq.-1) then
              nodempc(1,index)=n(k)
              coefmpc(index)=1.d0
            elseif(j.eq.0) then
              nodempc(1,index)=node
              coefmpc(index)=coefnode/nc
            else
              nodempc(1,index)=new+j-1
              coefmpc(index)=-is(j,k)
            endif
            nodempc(2,index)=idir
            mpcfree=nodempc(3,index)
            if(mpcfree.eq.0) then
              write(*,*) '*ERROR in gen3dexplicit: increase memmpc_'
              call exit(201)
            endif
          enddo
          nodempc(3,index)=0
        enddo
      enddo loop
!
      return
      end
