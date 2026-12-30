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
!     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the 
!     GNU General Public License for more details.
!
!     You should have received a copy of the GNU General Public License
!     along with this program; if not, write to the Free Software
!     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.
!
      subroutine rotdofnodes(ne,ipkon,kon,lakon,ielform,nk,irotdof)
!
!     flags the nodes of elements with genuine nodal rotational degrees
!     of freedom: native shells, user elements with at least six
!     degrees of freedom per node (e.g. UBUSH, U1, US3) and the
!     reference node of a rotational distributing coupling. Such elements
!     are not expanded; if they share a node with an expanded beam or
!     shell, a knot is generated in that node and its rotations are
!     exposed on the nodal degrees of freedom 4 to 6 (gen3drotmpc).
!
      implicit none
!
      character*8 lakon(*)
!
      integer ne,ipkon(*),kon(*),ielform(*),nk,irotdof(*),i,j,
     &     nope,node
!
      do i=1,nk
        irotdof(i)=0
      enddo
!
      do i=1,ne
        if(ipkon(i).lt.0) cycle
        nope=0
        if((lakon(i)(1:1).eq.'S').and.(ielform(i).gt.0)) then
          if(lakon(i)(2:2).eq.'3') then
            nope=3
          elseif(lakon(i)(2:2).eq.'4') then
            nope=4
          endif
        elseif(lakon(i)(1:1).eq.'U') then
          if(ichar(lakon(i)(7:7)).ge.6) nope=ichar(lakon(i)(8:8))
        elseif((lakon(i)(1:7).eq.'DCOUP3D').and.
     &         (lakon(i)(8:8).eq.'R')) then
!
!         reference node of a *DISTRIBUTING COUPLING,ROTATIONAL
!
          nope=1
        endif
        do j=1,nope
          node=kon(ipkon(i)+j)
          if((node.gt.0).and.(node.le.nk)) irotdof(node)=1
        enddo
      enddo
!
      return
      end
!
      subroutine gen3drotmpc(nk,irotdof,rig,ipompc,nodempc,coefmpc,
     &     nmpc,nmpc_,mpcfree,ikmpc,ilmpc,labmpc)
!
!     exposes the rotations of the knot in node i on the degrees of
!     freedom 4 to 6 of node i, for nodes shared by expanded elements
!     and elements with genuine rotational degrees of freedom:
!
!        u(i,3+k) - u(rig(i),k) = 0,  k=1,2,3
!
!     Like the rotation node of a rigid body, the rotation node of a
!     knot carries the total rotation vector; the equations are linear
!     total-value MPCs (blank label) in linear and nonlinear analyses.
!     User SPCs, MPCs and loads on degrees of freedom 4 to 6 of a knot
!     node are redirected to the rotation node by gen3dboun, gen3dmpc and
!     gen3dforc; gen3dmpc recognizes and skips these equations.
!
      implicit none
!
      character*20 labmpc(*)
!
      integer nk,irotdof(*),rig(*),ipompc(*),nodempc(3,*),nmpc,nmpc_,
     &     mpcfree,ikmpc(*),ilmpc(*),i,k,l,idof,id,mpcfreeold,nadded
!
      real*8 coefmpc(*)
!
      nadded=0
      do i=1,nk
        if(irotdof(i).eq.0) cycle
        if(rig(i).le.0) cycle
        do k=1,3
          idof=8*(i-1)+3+k
          call nident(ikmpc,idof,nmpc,id)
          if(id.gt.0) then
            if(ikmpc(id).eq.idof) then
              write(*,*) '*ERROR in gen3drotmpc: rotational degree'
              write(*,*) '       of freedom',3+k,' in node',i
              write(*,*) '       is already dependent in a MPC'
              call exit(201)
            endif
          endif
          nmpc=nmpc+1
          if(nmpc.gt.nmpc_) then
            write(*,*) '*ERROR in gen3drotmpc: increase nmpc_'
            call exit(201)
          endif
          ipompc(nmpc)=mpcfree
          labmpc(nmpc)='                    '
          do l=nmpc,id+2,-1
            ikmpc(l)=ikmpc(l-1)
            ilmpc(l)=ilmpc(l-1)
          enddo
          ikmpc(id+1)=idof
          ilmpc(id+1)=nmpc
          nodempc(1,mpcfree)=i
          nodempc(2,mpcfree)=3+k
          coefmpc(mpcfree)=1.d0
          mpcfree=nodempc(3,mpcfree)
          if(mpcfree.eq.0) then
            write(*,*) '*ERROR in gen3drotmpc: increase memmpc_'
            call exit(201)
          endif
          nodempc(1,mpcfree)=rig(i)
          nodempc(2,mpcfree)=k
          coefmpc(mpcfree)=-1.d0
          mpcfreeold=mpcfree
          mpcfree=nodempc(3,mpcfree)
          if(mpcfree.eq.0) then
            write(*,*) '*ERROR in gen3drotmpc: increase memmpc_'
            call exit(201)
          endif
          nodempc(3,mpcfreeold)=0
        enddo
        nadded=nadded+1
        write(27,*) 'the rotations of the KNOT in node ',i
        write(27,*) '       are exposed on its rotational dofs'
        write(27,*)
      enddo
      if(nadded.gt.0) then
        write(*,*) '*INFO in gen3drotmpc: knot rotations exposed in',
     &       nadded,' nodes shared with elements'
        write(*,*) '      with rotational degrees of freedom'
        write(*,*)
      endif
!
      return
      end
!
      logical function isrotdofmpc(impc,ipompc,nodempc,rig,
     &     iponoel2dmax)
!
!     true if MPC impc is a knot-rotation equation generated by
!     gen3drotmpc: u(i,3+k) - u(rig(i),k) = 0
!
      implicit none
!
      integer impc,ipompc(*),nodempc(3,*),rig(*),iponoel2dmax,index,
     &     node,idir
!
      isrotdofmpc=.false.
      index=ipompc(impc)
      node=nodempc(1,index)
      idir=nodempc(2,index)
      if((node.le.0).or.(node.gt.iponoel2dmax)) return
      if((idir.lt.4).or.(idir.gt.6)) return
      if(rig(node).le.0) return
      index=nodempc(3,index)
      if(index.eq.0) return
      if(nodempc(1,index).ne.rig(node)) return
      if(nodempc(2,index).ne.idir-3) return
      if(nodempc(3,index).ne.0) return
      isrotdofmpc=.true.
!
      return
      end
