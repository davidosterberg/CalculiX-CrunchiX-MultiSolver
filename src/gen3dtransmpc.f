!     
!     CalculiX - A 3-dimensional finite element program
!     Copyright (C) 1998-2026 Guido Dhondt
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
      subroutine gen3dtransmpc(ipompc,nodempc,coefmpc,labmpc,nmpc,
     &     nmpc_,mpcfree,ikmpc,ilmpc,iponoel2d,inoel2d,iponoel2dmax,
     &     ipkon,lakon,iponor,knor,rig,inotr,trab,co,ikboun,ilboun,
     &     nboun,xboun,nam,iamboun)
!     
!     models with *TIE: SPC in a local direction (*TRANSFORM) in a
!     corner node of a quadratic shell
!     
!     The SPC is an MPC in the shell node m, a_1*u_1+a_2*u_2+a_3*u_3=ub
!     (ub: extra node inotr(2,m), cf. bounadd.f). gen3dmpc.f connects m
!     to the mean of the outer nodes n_1 and n_3 only. As for an SPC in
!     a global direction (gen3dboun.f) the prescribed value must also be
!     met in the node n_2 on the midsurface: the same equation is
!     generated for n_2.
!     
      implicit none
!     
      character*8 lakon(*)
      character*20 labmpc(*)
!     
      integer ipompc(*),nodempc(3,*),nmpc,nmpc_,mpcfree,ikmpc(*),
     &     ilmpc(*),iponoel2d(*),inoel2d(3,*),iponoel2dmax,ipkon(*),
     &     iponor(2,*),knor(*),rig(*),inotr(2,*),ikboun(*),ilboun(*),
     &     nboun,nam,iamboun(*),i,j,node,index,ielem,indexk,idof,id,
     &     nodes(4),idirs(4),isol
!     
      real*8 coefmpc(*),xboun(*),trab(7,*),co(3,*),a(3,3),coefs(4)
!     
      loop: do node=1,iponoel2dmax
        if(inotr(1,node).eq.0) cycle
        if((inotr(2,node).eq.0).or.(rig(node).ne.0)) cycle
!     
!     element to which the node belongs
!     
        index=iponoel2d(node)
        do
          if(index.eq.0) cycle loop
          ielem=inoel2d(1,index)
          if(ipkon(ielem).ge.0) exit
          index=inoel2d(3,index)
        enddo
        j=inoel2d(2,index)
        indexk=iponor(2,ipkon(ielem)+j)
!     
!     corner node of a quadratic shell?
!     
        if(lakon(ielem)(7:7).ne.'L') cycle
        if(lakon(ielem)(4:5).eq.'20') then
          if(j.gt.4) cycle
        elseif(lakon(ielem)(4:5).eq.'15') then
          if(j.gt.3) cycle
        else
          cycle
        endif
!     
        call transformatrix(trab(1,inotr(1,node)),co(1,node),a)
        do i=1,3
          idof=8*(inotr(2,node)-1)+i
          call nident(ikboun,idof,nboun,id)
          if(id.eq.0) cycle
          if(ikboun(id).ne.idof) cycle
          do j=1,3
            nodes(j)=knor(indexk+2)
            idirs(j)=j
            coefs(j)=a(j,i)
          enddo
          nodes(4)=inotr(2,node)
          idirs(4)=i
          coefs(4)=-1.d0
          call mpcinsert(nodes,idirs,coefs,4,knor(indexk+1),3,node,0,1,
     &         ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,mpcfree,
     &         ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,nam,iamboun,isol)
          if(isol.eq.-1) then
            write(*,*) '*ERROR in gen3dtransmpc: the boundary condition'
            write(*,*) '       in node ',node,' in local direction ',i
            write(*,*) '       contradicts a tie (or another linear'
            write(*,*) '       equation): all other nodes of this'
            write(*,*) '       equation have prescribed values too, and'
            write(*,*) '       they do not satisfy it (or have other'
            write(*,*) '       amplitudes)'
            call exit(201)
          endif
        enddo
      enddo loop
!     
      return
      end
