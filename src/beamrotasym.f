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
      subroutine beamrotasym(ipompc,nodempc,labmpc,nmpc,ikboun,nboun,
     &     nodeforc,xforc,nforc,nasym)
!
!     checks whether a beam section is loaded by a moment. If so, the
!     stiffness matrix is asymmetric: nasym=1
!
!     Reason: the axis of a moment applied to a beam section is fixed
!     in space. If the section is turned by dw this moment does not
!     change, but the work it does depends on the order of the
!     rotations (rotations do not commute), i.e. there is no potential
!     and the derivative dc/du in beamrotstiff.f is not symmetric. The
!     asymmetric part is not small: leaving it out yields an error
!     which is multiplied in every iteration by about
!
!         0.5*M*L/sqrt(E*I*G*J)
!
!     for a cantilever beam (length L, stiffness E*I about the axis
!     orthogonal to M and to the beam, torsional stiffness G*J).
!
!     INPUT:
!
!     nodeforc,xforc     node and value of the point loads
!
!     OUTPUT:
!
!     nasym              set to 1 if a beam section is loaded by a
!                        moment, else unchanged
!
      implicit none
!
      character*20 labmpc(*)
!
      integer ipompc(*),nodempc(3,*),nmpc,ikboun(*),nboun,
     &     nodeforc(2,*),nforc,nasym,i,j,index,noderot,idof,id
!
      real*8 xforc(*)
!
      do i=1,nmpc
        if(labmpc(i)(1:10).ne.'MEANROTBSB') cycle
!
!       rotation node: term 13 of the MPC
!
        index=ipompc(i)
        do j=1,12
          index=nodempc(3,index)
        enddo
        noderot=nodempc(1,index)
!
!       a moment has no effect if the rotation is prescribed
!
        idof=8*(noderot-1)+1
        call nident(ikboun,idof,nboun,id)
        if(id.gt.0) then
          if(ikboun(id).eq.idof) cycle
        endif
!
        do j=1,nforc
          if((nodeforc(1,j).eq.noderot).and.(xforc(j).ne.0.d0)) then
            nasym=1
            return
          endif
        enddo
      enddo
!
      return
      end
