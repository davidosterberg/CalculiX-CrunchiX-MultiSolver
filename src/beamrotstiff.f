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
      subroutine beamrotstiff(co,vold,ipompc,nodempc,coefmpc,
     &     nodempcref,labmpc,nmpc,ikboun,nboun,fmpc,fext,xmom,ad,au,
     &     nactdof,jq,irow,nzs,nasym,mi)
!
!     geometric stiffness of the mean rotation MPC's of beam sections
!     (contribution to the tangent stiffness matrix)
!
!     Let phi(u) be the rotation of the beam section and c=dphi/du
!     its derivative with respect to the displacements of the four
!     corner nodes (beamsectionrot.f). A moment M belonging to phi
!     leads to the following forces in the corner nodes:
!
!         F = M*c(u)
!
!     If the section rotates these forces change by M*(dc/du)*du.
!     This is not covered by the stiffness of the elements. So
!
!         K = -M*dc/du
!
!     has to be added to the stiffness matrix. Without this term the
!     equilibrium iterations diverge as soon as M is large enough,
!     no matter how small the increment is.
!
!     dc/du is determined by central differences. All corner nodes
!     belong to one and the same element: no new terms are created in
!     the matrix.
!
!     If phi is prescribed, dc/du is the matrix of second derivatives
!     of phi and symmetric. A moment about an axis fixed in space is
!     not conservative and dc/du is not symmetric (cf. beamrotasym.f).
!     If the equation system is symmetric (nasym=0) the symmetric part
!     is taken.
!
!     INPUT:
!
!     nodempc,coefmpc    actual MPC's (cascaded, if necessary)
!     nodempcref         MPC's before cascading
!     fmpc               force in the MPC's
!     fext               external forces
!     nasym              0: symmetric matrix, 1: asymmetric matrix
!
!     OUTPUT:
!
!     ad,au              stiffness matrix
!     xmom               work field: moment in the rotation nodes
!
      implicit none
!
      character*20 labmpc(*)
!
      integer mi(*),ipompc(*),nodempc(3,*),nodempcref(3,*),nmpc,
     &     ikboun(*),nboun,nactdof(0:mi(2),*),jq(*),irow(*),nzs(3),
     &     nasym,i,j,k,l,m,n,index,node(4),noderot,idof,id,iload,
     &     idof1,idof2,index1,index2,ist1,ist2,i0
!
      real*8 co(3,*),vold(0:mi(2),*),coefmpc(*),fmpc(*),fext(*),
     &     xmom(*),ad(*),au(*),p(3,4),y(3,4),yh(3,4),aa(3),cg(3),cu(3),
     &     c1(3,4),c2(3,4),dc(12,12),phi,h,dd,val,coef1,coef2,value
!
      i0=0
      ist1=0
      ist2=0
!
!     initialization of the moments in the rotation nodes
!
      n=0
      do i=1,nmpc
        if(labmpc(i)(1:10).ne.'MEANROTBSB') cycle
        n=n+1
        index=ipompc(i)
        do j=1,12
          index=nodempcref(3,index)
        enddo
        xmom(nodempcref(1,index))=0.d0
      enddo
      if(n.eq.0) return
!
!     moment in the rotation nodes: due to the cascading a rotation
!     node may be part of several MPC's. Direction 1 of this node is
!     the rotation (2 is the nonhomogeneous term)
!
      do i=1,nmpc
        index=ipompc(i)
        if(nodempc(2,index).gt.3) cycle
        do
          index=nodempc(3,index)
          if(index.eq.0) exit
          if(nodempc(2,index).ne.1) cycle
          noderot=nodempc(1,index)
          xmom(noderot)=xmom(noderot)-coefmpc(index)*fmpc(i)
        enddo
      enddo
!
      do i=1,nmpc
        if(labmpc(i)(1:10).ne.'MEANROTBSB') cycle
!
!       corner nodes and rotation node
!
        index=ipompc(i)
        do k=1,4
          node(k)=nodempcref(1,index)
          do j=1,3
            index=nodempcref(3,index)
          enddo
        enddo
        noderot=nodempcref(1,index)
!
!       iload=0: rotation prescribed; iload=1: moment (cf.
!       umpc_mean_rot.f)
!
        iload=1
        idof=8*(noderot-1)+1
        call nident(ikboun,idof,nboun,id)
        if(id.gt.0) then
          if(ikboun(id).eq.idof) iload=0
        endif
!
!       if the moment is given it is not taken from the MPC forces:
!       these are not in equilibrium with it at the start of an
!       increment
!
        if((iload.eq.1).and.(nactdof(1,noderot).gt.0)) then
          xmom(noderot)=fext(nactdof(1,noderot))
        endif
        if(xmom(noderot).eq.0.d0) cycle
!
!       undeformed and deformed position relative to the center of
!       gravity
!
        dd=dsqrt(co(1,noderot)**2+co(2,noderot)**2+co(3,noderot)**2)
        do j=1,3
          aa(j)=co(j,noderot)/dd
          cg(j)=0.d0
          cu(j)=0.d0
          do k=1,4
            cg(j)=cg(j)+co(j,node(k))/4.d0
            cu(j)=cu(j)+vold(j,node(k))/4.d0
          enddo
        enddo
        dd=0.d0
        do k=1,4
          do j=1,3
            p(j,k)=co(j,node(k))-cg(j)
            y(j,k)=p(j,k)+vold(j,node(k))-cu(j)
            dd=dd+p(j,k)**2
          enddo
        enddo
        h=1.d-5*dsqrt(dd)
!
!       change of c for a displacement +-h of node k in direction j
!
        do k=1,4
          do j=1,3
            do n=1,2
              do m=1,4
                do l=1,3
                  yh(l,m)=y(l,m)
                enddo
                yh(j,m)=yh(j,m)-h/4.d0
              enddo
              yh(j,k)=yh(j,k)+h
              if(n.eq.1) then
                call beamsectionrot(p,yh,aa,iload,c1,phi)
              else
                call beamsectionrot(p,yh,aa,iload,c2,phi)
              endif
              h=-h
            enddo
            do m=1,4
              do l=1,3
                dc(3*m-3+l,3*k-3+j)=(c1(l,m)-c2(l,m))/(2.d0*h)
              enddo
            enddo
          enddo
        enddo
!
!       adding -M*dc/du to the stiffness matrix; a dependent dof is
!       replaced by the independent terms of its MPC (loops over index1
!       and index2). Dofs in SPC's do not contribute.
!
        do m=1,12
          do n=1,12
            val=-xmom(noderot)*dc(m,n)
            if(nasym.eq.0) val=(val-xmom(noderot)*dc(n,m))/2.d0
!
            index1=0
            idof1=nactdof(mod(m-1,3)+1,node((m+2)/3))
            if((idof1.lt.0).and.(mod(-idof1,2).eq.1)) then
              ist1=ipompc((-idof1+1)/2)
              index1=nodempc(3,ist1)
            endif
            coef1=1.d0
!
            do
              if(index1.gt.0) then
                idof1=nactdof(nodempc(2,index1),nodempc(1,index1))
                coef1=-coefmpc(index1)/coefmpc(ist1)
              endif
!
              index2=0
              idof2=nactdof(mod(n-1,3)+1,node((n+2)/3))
              if((idof2.lt.0).and.(mod(-idof2,2).eq.1)) then
                ist2=ipompc((-idof2+1)/2)
                index2=nodempc(3,ist2)
              endif
              coef2=1.d0
!
              do
                if(index2.gt.0) then
                  idof2=nactdof(nodempc(2,index2),nodempc(1,index2))
                  coef2=-coefmpc(index2)/coefmpc(ist2)
                endif
!
                if((idof1.gt.0).and.(idof2.gt.0)) then
                  value=coef1*coef2*val
                  if(nasym.eq.1) then
                    call add_sm_st_as(au,ad,jq,irow,idof1,idof2,
     &                   value,i0,i0,nzs)
                  elseif(idof1.ge.idof2) then
                    call add_sm_st(au,ad,jq,irow,idof1,idof2,
     &                   value,i0,i0)
                  endif
                endif
!
                if(index2.eq.0) exit
                index2=nodempc(3,index2)
                if(index2.eq.0) exit
              enddo
!
              if(index1.eq.0) exit
              index1=nodempc(3,index1)
              if(index1.eq.0) exit
            enddo
          enddo
        enddo
      enddo
!
      return
      end
