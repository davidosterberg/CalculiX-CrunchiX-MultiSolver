!     
!     CalculiX - A 3-dimensional finite element program
!     Copyright (C) 1998-2017 Guido Dhondt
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
      subroutine gen3dboun(ikboun,ilboun,nboun,nboun_,nodeboun,ndirboun,
     &     xboun,iamboun,typeboun,iponoel2d,inoel2d,iponoel2dmax,kon,
     &     veold,
     &     ipkon,
     &     lakon,ne,iponor,xnor,knor,ipompc,nodempc,coefmpc,nmpc,nmpc_,
     &     mpcfree,ikmpc,ilmpc,labmpc,rig,ntrans,inotr,trab,nam,nk,nk_,
     &     co,nmethod,iperturb,istep,vold,mi,ne2boun,itied)
!     
!     connects nodes of 1-D and 2-D elements, for which SPC's were
!     defined, to the nodes of their expanded counterparts
!     
      implicit none
!     
      logical fixed,single
!     
      character*1 type,typeboun(*)
      character*8 lakon(*)
      character*20 labmpc(*),label
!     
      integer ikboun(*),ilboun(*),nboun,nboun_,nodeboun(*),nodeact,
     &     ndirboun(*),idim,lstart,lend,linc,nnodes,
     &     iamboun(*),iponoel2d(*),inoel2d(3,*),iponoel2dmax,kon(*),
     &     ipkon(*),
     &     iponor(2,*),knor(*),ipompc(*),nodempc(3,*),nmpc,nmpc_,
     &     ikmpc(*),ilmpc(*),rig(*),ntrans,inotr(2,*),nbounold,i,node,
     &     index,ielem,j,indexe,indexk,idir,iamplitude,irotnode,nk,nk_,
     &     newnode,idof,id,mpcfreenew,k,nam,nmethod,iperturb(*),
     &     idepnodes(80),l,iexpnode,indexx,irefnode,imax,isol,
     &     nod,impc,istep,mi(*),itr,idirref,nnode,
     &     ne2boun(2,*),node1,ne,mpcfree,ndepnodes,
     &     midfix(3,4),mpcfreeold,ialeatoric,itied,nang,iang(3),
     &     nodeang,nfix,ifree
!     
      real*8 xboun(*),xnor(*),coefmpc(*),trab(7,*),val,co(3,*),
     &     xnoref(3),dmax,d(3,3),e(3,3,3),xn(3),
     &     veold(0:mi(2),*),
     &     dd,c1,c2,vold(0:mi(2),*),a(3,3),
     &     e1(3),e2(3),t1(3),fv1(3),dot,
     &     fv2(3),cmid,xi1,xi2,xi3,xnode,dot1
!     
      data d /1.d0,0.d0,0.d0,0.d0,1.d0,0.d0,0.d0,0.d0,1.d0/
      data e /0.d0,0.d0,0.d0,0.d0,0.d0,-1.d0,0.d0,1.d0,0.d0,
     &     0.d0,0.d0,1.d0,0.d0,0.d0,0.d0,-1.d0,0.d0,0.d0,
     &     0.d0,-1.d0,0.d0,1.d0,0.d0,0.d0,0.d0,0.d0,0.d0/
      data midfix /5,1,2,6,2,3,7,3,4,8,4,1/
!     
!     nonlinear dynamics: plane knots get the components of the stretch
!     tensor as expansion values (cf. knotini.f) instead of an angle
!     xi1 and two principal values xi2, xi3 (cf. nonlinmpc.f): the angle
!     is not defined for equal principal values and then has no mass,
!     i.e. the motion in the plane of the section is wrong. The stretch
!     and its rate (zero after a static step) do not change:
!     
!     u11=(xi2*cos(xi1))**2+(xi3*sin(xi1))**2
!     u22=(xi2*sin(xi1))**2+(xi3*cos(xi1))**2
!     u12=(xi2**2-xi3**2)*sin(xi1)*cos(xi1)
!     
      if((nmethod.eq.4).and.(iperturb(1).gt.1)) then
        iexpnode=0
        do i=1,nmpc
          if(labmpc(i)(1:6).ne.'KNOT2 ') cycle
          labmpc(i)(6:6)='S'
          index=nodempc(3,nodempc(3,ipompc(i)))
          nodempc(2,index)=1
          if(nodempc(1,index).eq.iexpnode) cycle
          iexpnode=nodempc(1,index)
          c1=dcos(vold(1,iexpnode))
          c2=dsin(vold(1,iexpnode))
          xi2=1.d0+vold(2,iexpnode)
          xi3=1.d0+vold(3,iexpnode)
          dd=xi2**2-xi3**2
          vold(1,iexpnode)=dd*c1*c2
          vold(2,iexpnode)=(xi2*c1)**2+(xi3*c2)**2-1.d0
          vold(3,iexpnode)=(xi2*c2)**2+(xi3*c1)**2-1.d0
!     
!     rates: xi1 is replaced by dd*(d xi1/dt), xi2 and xi3 by the
!     rates of their squares
!     
          xi1=dd*veold(1,iexpnode)
          xi2=2.d0*xi2*veold(2,iexpnode)
          xi3=2.d0*xi3*veold(3,iexpnode)
          veold(1,iexpnode)=(xi2-xi3)*c1*c2+xi1*(c1*c1-c2*c2)
          veold(2,iexpnode)=xi2*c1*c1+xi3*c2*c2-2.d0*xi1*c1*c2
          veold(3,iexpnode)=xi2*c2*c2+xi3*c1*c1+2.d0*xi1*c1*c2
        enddo
      endif
!     
      label='                    '
      fixed=.false.
!     
!     remove any rotational value applied to shells
!     
!     ne2boun(1..2,i) contains the nodes of the angle dofs of the
!     (at most two) mean rotation MPC's in shell node i. The SPC's
!     on these dofs are looked up in ikboun: their number changes
!     (or they disappear) if OP=NEW is used on a *BOUNDARY card
!     
      do i=1,iponoel2dmax
        do j=1,2
          if(ne2boun(j,i).eq.0) cycle
          idof=8*(ne2boun(j,i)-1)+1
          call nident(ikboun,idof,nboun,id)
          if(id.gt.0) then
            if(ikboun(id).eq.idof) xboun(ilboun(id))=0.d0
          endif
        enddo
      enddo
!     
!     global loop over all boundary conditions
!     
      nbounold=nboun
      loop: do i=1,nbounold
        node=nodeboun(i)
        if(node.gt.iponoel2dmax) then
          cycle
        endif
        index=iponoel2d(node)
!
!     next loop is needed, since an element may have
!     been deactivated
!
        do
          if(index.eq.0) cycle loop
          ielem=inoel2d(1,index)
          indexe=ipkon(ielem)
          if(indexe.ge.0) exit
          index=inoel2d(3,index)
        enddo
!          
        j=inoel2d(2,index)
        indexk=iponor(2,indexe+j)
        idir=ndirboun(i)
        val=xboun(i)
        if(nam.gt.0) iamplitude=iamboun(i)
!     
!     rotation of a beam: if a mean rotation MPC was created in a
!     previous step, ilboun points to the SPC on its angle; this SPC
!     (and not SPC i) contains the actual value
!     
        if(idir.gt.3) then
          idof=8*(node-1)+idir
          call nident(ikboun,idof,nboun,id)
          val=xboun(ilboun(id))
          if(nam.gt.0) iamplitude=iamboun(ilboun(id))
        endif
!     
        if(rig(node).ne.0) then
!     
!     existing knot
!     
          if(idir.gt.3) then
            if(rig(node).lt.0) then
              write(*,*) '*ERROR in gen3dboun: in node ',node
              write(*,*) '       a rotational DOF is constrained'
              write(*,*) '       by a SPC; however, the elements'
              write(*,*) '       to which this node belongs do not'
              write(*,*) '       have rotational DOFs'
              call exit(201)
            endif
            j=idir-3
            irotnode=rig(node)
            type='B'
            call bounadd(irotnode,j,j,val,nodeboun,
     &           ndirboun,xboun,nboun,nboun_,iamboun,
     &           iamplitude,nam,ipompc,nodempc,coefmpc,
     &           nmpc,nmpc_,mpcfree,inotr,trab,ntrans,
     &           ikboun,ilboun,ikmpc,ilmpc,co,nk,nk_,labmpc,
     &           type,typeboun,nmethod,iperturb,fixed,vold,
     &           irotnode,mi,label)
          endif
        else
!     
!     1. no existing knot
!     rotational dof
!     dynamics
!     => knot is created
!     
!     check for rotational DOFs defined in any but the first step
!     
!     nonlinear dynamic case and/or beams: creation of knots
!     
!     knots (expandable rigid bodies) can take rotational
!     values arbitrarily exceeding 90 degrees
!
          if((idir.gt.3).and.((nmethod.eq.4).and.(iperturb(1).gt.1))
     &         ) then
!     
!     create a knot: determine the knot
!     
            ndepnodes=0
            if(lakon(ielem)(7:7).eq.'L') then
              do k=1,3
                ndepnodes=ndepnodes+1
                idepnodes(ndepnodes)=knor(indexk+k)
              enddo
              idim=1
            elseif(lakon(ielem)(7:7).eq.'B') then
              do k=1,8
                ndepnodes=ndepnodes+1
                idepnodes(ndepnodes)=knor(indexk+k)
              enddo
              idim=3
            else
              write(*,*) 
     &             '*ERROR in gen3dboun: a rotational DOF was applied'
              write(*,*) 
     &             '*      to node',node,' without rotational DOFs'
              call exit(201)
            endif
!     
!     remove all MPC's in which the knot nodes are
!     dependent nodes
!     
            do k=1,ndepnodes
              nod=idepnodes(k)
              do l=1,3
                idof=8*(nod-1)+l
                call nident(ikmpc,idof,nmpc,id)
                if(id.gt.0) then
                  if(ikmpc(id).eq.idof) then
                    impc=ilmpc(id)
                    call mpcrem(impc,mpcfree,nodempc,nmpc,
     &                   ikmpc,ilmpc,labmpc,coefmpc,ipompc)
                  endif
                endif
              enddo
            enddo
!     
!     generate a rigid body knot
!     
            irefnode=node
            nk=nk+1
            if(nk.gt.nk_) then
              write(*,*) '*ERROR in gen3dboun: increase nk_'
              call exit(201)
            endif
            irotnode=nk
            rig(node)=irotnode
            if(ntrans.gt.0) inotr(1,irotnode)=inotr(1,node)
            write(27,*) 'a KNOT was generated in node ',node
            write(27,*)
            nk=nk+1
            if(nk.gt.nk_) then
              write(*,*) '*ERROR in gen3dboun: increase nk_'
              call exit(201)
            endif
            iexpnode=nk
            do k=1,ndepnodes
              call knotmpc(ipompc,nodempc,coefmpc,irefnode,
     &             irotnode,iexpnode,
     &             labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,nk,nk_,
     &             nodeboun,ndirboun,ikboun,ilboun,nboun,nboun_,
     &             iamboun,nam,
     &             idepnodes,typeboun,co,xboun,istep,k,ndepnodes,
     &             idim,e1,e2,t1)
            enddo
!     
!     determine the start values of the knot from the actual
!     displacements of the section
!     
            call knotini(idepnodes,ndepnodes,idim,irefnode,
     &           irotnode,iexpnode,e1,t1,co,vold,mi,labmpc,
     &           ipompc,nodempc,nmpc)
!     
!     apply the boundary condition
!     
            idir=idir-3
            type='B'
            call bounadd(irotnode,idir,idir,val,nodeboun,
     &           ndirboun,xboun,nboun,nboun_,iamboun,
     &           iamplitude,nam,ipompc,nodempc,coefmpc,
     &           nmpc,nmpc_,mpcfree,inotr,trab,ntrans,
     &           ikboun,ilboun,ikmpc,ilmpc,co,nk,nk_,labmpc,
     &           type,typeboun,nmethod,iperturb,fixed,vold,
     &           irotnode,mi,label)
!     
!     check for shells whether the rotation about the normal
!     on the shell has been eliminated
!     
            if(lakon(ielem)(7:7).eq.'L') then
              indexx=iponor(1,indexe+j)
              do j=1,3
                xnoref(j)=xnor(indexx+j)
              enddo
              dmax=0.d0
              imax=0
              do j=1,3
                if(dabs(xnoref(j)).gt.dmax) then
                  dmax=dabs(xnoref(j))
                  imax=j
                endif
              enddo
!     
!     check whether a SPC suffices
!     
              if(dabs(1.d0-dmax).lt.1.d-3) then
                val=0.d0
                if(nam.gt.0) iamplitude=0
                type='R'
                call bounadd(irotnode,imax,imax,val,nodeboun,
     &               ndirboun,xboun,nboun,nboun_,iamboun,
     &               iamplitude,nam,ipompc,nodempc,coefmpc,
     &               nmpc,nmpc_,mpcfree,inotr,trab,ntrans,
     &               ikboun,ilboun,ikmpc,ilmpc,co,nk,nk_,labmpc,
     &               type,typeboun,nmethod,iperturb,fixed,vold,
     &               irotnode,mi,label)
              else
!     
!     check for an unused rotational DOF
!     
                isol=0
                do l=1,3
                  idof=8*(node-1)+3+imax
                  call nident(ikboun,idof,nboun,id)
                  if((id.gt.0).and.(ikboun(id).eq.idof)) then
                    imax=imax+1
                    if(imax.gt.3) imax=imax-3
                    cycle
                  endif
                  isol=1
                  exit
                enddo
!     
!     if one of the rotational dofs was not used so far,
!     it can be taken as dependent side for fixing the
!     rotation about the normal. If all dofs were used,
!     no additional equation is needed.
!     
                if(isol.eq.1) then
                  idof=8*(irotnode-1)+imax
                  call nident(ikmpc,idof,nmpc,id)
                  nmpc=nmpc+1
                  if(nmpc.gt.nmpc_) then
                    write(*,*) 
     &                   '*ERROR in gen3dboun: increase nmpc_'
                    call exit(201)
                  endif
!     
                  ipompc(nmpc)=mpcfree
                  labmpc(nmpc)='                    '
!     
                  do l=nmpc,id+2,-1
                    ikmpc(l)=ikmpc(l-1)
                    ilmpc(l)=ilmpc(l-1)
                  enddo
                  ikmpc(id+1)=idof
                  ilmpc(id+1)=nmpc
!     
                  nodempc(1,mpcfree)=irotnode
                  nodempc(2,mpcfree)=imax
                  coefmpc(mpcfree)=xnoref(imax)
                  mpcfree=nodempc(3,mpcfree)
                  imax=imax+1
                  if(imax.gt.3) imax=imax-3
                  nodempc(1,mpcfree)=irotnode
                  nodempc(2,mpcfree)=imax
                  coefmpc(mpcfree)=xnoref(imax)
                  mpcfree=nodempc(3,mpcfree)
                  imax=imax+1
                  if(imax.gt.3) imax=imax-3
                  nodempc(1,mpcfree)=irotnode
                  nodempc(2,mpcfree)=imax
                  coefmpc(mpcfree)=xnoref(imax)
                  mpcfreeold=mpcfree
                  mpcfree=nodempc(3,mpcfree)
                  nodempc(3,mpcfreeold)=0
                endif
              endif
            endif
            cycle
          endif
!     
!     2. no existing knot
!     rotational dof
!     no dynamics
!     => mean rotation MPC is created
!     
!     all cases except nonlinear dynamic case: creation
!     of meanrotation MPC's
!     
          if((idir.gt.3).and.((nmethod.ne.4).or.(iperturb(1).le.1)))
     &         then
!     
!     create a mean rotation MPC
!     advantage: more accurate since less constraining
!     disadvantage: cannot exceed 90 degrees rotation
!     
!     if a mean rotation MPC has already been created 
!     for idof, ilboun(id) contains the index of the
!     SPC created for the angle value
!     
            idof=8*(node-1)+idir
            call nident(ikboun,idof,nboun,id)
            if(ilboun(id).ne.i) cycle

            idirref=idir-3
!     
            if(lakon(ielem)(7:7).eq.'L') then
              lstart=3
              lend=1
              linc=-2
!     
!     calculating the normal vector =
!     vector along the drilling direction
!     
              do j=1,3
                xn(j)=co(j,knor(indexk+3))-co(j,knor(indexk+1))
              enddo
              dd=dsqrt(xn(1)*xn(1)+xn(2)*xn(2)+xn(3)*xn(3))
              do j=1,3
                xn(j)=xn(j)/dd
              enddo
              ialeatoric=0
!     
            elseif(lakon(ielem)(7:7).eq.'B') then
              lstart=4
              lend=1
              linc=-1
              ialeatoric=1
            else
!
!     plane stress, plane strain and axisymmetric elements
!     have no rotational DOFs: there is nothing to constrain
!
              write(*,*) '*WARNING in gen3dboun: in node ',node
              write(*,*) '         rotational DOF ',idir,' is'
              write(*,*) '         constrained by a SPC; however,'
              write(*,*) '         the elements to which this node'
              write(*,*) '         belongs do not have rotational'
              write(*,*) '         DOFs; the SPC is ignored'
              write(*,*)
              cycle
            endif
!     
!     check for transformations
!     
            if(ntrans.le.0) then
              itr=0
            elseif(inotr(1,node).eq.0) then
              itr=0
            else
              itr=inotr(1,node)
            endif
!     
!     determine a unit vector on the rotation axis
!     
            if(itr.eq.0) then
              do j=1,3
                do k=1,3
                  a(j,k)=0.d0
                enddo
                a(j,j)=1.d0
              enddo
            else
              call transformatrix(trab(1,itr),co(1,node),a)
            endif
!     
!     check whether the rotation vector does not
!     have a component along the drilling direction
!     
            if(lakon(ielem)(7:7).eq.'L') then
              dot=a(1,idirref)*xn(1)+a(2,idirref)*xn(2)+
     &             a(3,idirref)*xn(3)
!     
!     rotation vectors along the drilling direction 
!     are not taken into account
!     
!     in general, rotation vectors are projected onto
!     the shell surface
!     
              if(dabs(dot).gt.0.999d0) cycle
!     
!     the rotations applied in this node are taken into account
!     by one or two mean rotation MPC's about axes in the shell
!     plane. The nodes of their angle dofs are stored in
!     ne2boun(1..2,node), the coordinates of these nodes are the
!     components of the axes.
!     
!     one MPC (single=.true.) is needed if
!     - only one rotation is applied
!     - exactly two rotations are applied and the axis a(.,ifree)
!     of the third, free rotation lies in the shell plane (e.g. a
!     symmetry plane which is crossed by the shell). The rotation
!     vector is th=val1*a1+val2*a2+c*a(.,ifree) with c unknown,
!     so only the rotation about xn x a(.,ifree) is known; a
!     second MPC would suppress c.
!     
!     If the free axis is inclined by more than about 37 degrees
!     (sine 0.6) to the shell plane it is considered to be the
!     drilling direction (no rotation about this axis) and both
!     rotations in the shell plane are prescribed
!     
              nfix=0
              ifree=0
              do k=1,3
                idof=8*(node-1)+3+k
                call nident(ikboun,idof,nboun,l)
                if(l.gt.0) then
                  if(ikboun(l).eq.idof) then
                    nfix=nfix+1
                    cycle
                  endif
                endif
                ifree=k
              enddo
              single=(nfix.eq.1)
              if(nfix.eq.2) then
                single=(dabs(a(1,ifree)*xn(1)+a(2,ifree)*xn(2)+
     &               a(3,ifree)*xn(3)).le.0.6d0)
              endif
!     
!     axis of the first MPC: projection of the applied rotation
!     on the shell plane or xn x a(.,ifree)
!     
              do k=1,3
                e1(k)=a(k,idirref)-dot*xn(k)
              enddo
              if(single.and.(nfix.eq.2)) then
                e1(1)=xn(2)*a(3,ifree)-xn(3)*a(2,ifree)
                e1(2)=xn(3)*a(1,ifree)-xn(1)*a(3,ifree)
                e1(3)=xn(1)*a(2,ifree)-xn(2)*a(1,ifree)
                dot1=a(1,idirref)*e1(1)+a(2,idirref)*e1(2)+
     &               a(3,idirref)*e1(3)
                if(dot1.lt.0.d0) then
                  do k=1,3
                    e1(k)=-e1(k)
                  enddo
                endif
              endif
              dd=dsqrt(e1(1)*e1(1)+e1(2)*e1(2)+e1(3)*e1(3))
              do k=1,3
                e1(k)=e1(k)/dd
              enddo
!     
!     mean rotation MPC's which were not generated here (moment, cf.
!     gen3dforc.f) are used as well: a further MPC in the shell plane
!     would depend on them
!     
              if(ne2boun(2,node).eq.0) then
                call meanrotnodes(knor(indexk+1),3,ipompc,nodempc,
     &               nmpc,ikmpc,ilmpc,labmpc,nang,iang)
                do k=1,nang
                  if(ne2boun(1,node).eq.0) then
                    ne2boun(1,node)=iang(k)
                  elseif(ne2boun(1,node).ne.iang(k)) then
                    ne2boun(2,node)=iang(k)
                  endif
                enddo
              endif
!     
!     MPC's from a previous step: if one MPC is needed it has to
!     be about axis e1
!     
              if(single.and.(ne2boun(1,node).ne.0)) then
                call shellrotaxis(e1,xn,ne2boun(1,node),node,idirref,
     &               knor(indexk+1),co,ipompc,nodempc,coefmpc,labmpc,
     &               nmpc,nmpc_,mpcfree,ikmpc,ilmpc,nk,nk_,nodeboun,
     &               ndirboun,ikboun,ilboun,nboun,nboun_,xboun,
     &               typeboun,iperturb,vold,mi)
              endif
!     
              do l=1,2
                if((l.eq.2).and.single) exit
!     
!     create the MPC, if needed. The axis of the second one is
!     n x (axis of the first one)
!     
                if(ne2boun(l,node).eq.0) then
                  if(l.eq.2) then
                    node1=ne2boun(1,node)
                    e1(1)=xn(2)*co(3,node1)-xn(3)*co(2,node1)
                    e1(2)=xn(3)*co(1,node1)-xn(1)*co(3,node1)
                    e1(3)=xn(1)*co(2,node1)-xn(2)*co(1,node1)
                  endif
                  call shellrotmpc(e1,ne2boun(l,node),node,idirref,
     &                 knor(indexk+1),co,ipompc,nodempc,coefmpc,
     &                 labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,nk,nk_,
     &                 nodeboun,ndirboun,ikboun,ilboun,nboun,nboun_,
     &                 xboun,typeboun,iperturb,vold,mi)
                  if(ne2boun(l,node).eq.0) exit
                endif
!     
!     contribution of the applied rotation to the angle SPC. In a
!     later step the SPC may be missing because of OP=NEW
!     
                node1=ne2boun(l,node)
                dot1=val*(a(1,idirref)*co(1,node1)
     &               +a(2,idirref)*co(2,node1)
     &               +a(3,idirref)*co(3,node1))
                idof=8*(node1-1)+1
                call nident(ikboun,idof,nboun,id)
                if(id.gt.0) then
                  if(ikboun(id).eq.idof) then
                    xboun(ilboun(id))=xboun(ilboun(id))+dot1
                    cycle
                  endif
                endif
                idir=1
                type='B'
                call bounadd(node1,idir,idir,dot1,nodeboun,
     &               ndirboun,xboun,nboun,nboun_,iamboun,
     &               iamplitude,nam,ipompc,nodempc,coefmpc,
     &               nmpc,nmpc_,mpcfree,inotr,trab,ntrans,
     &               ikboun,ilboun,ikmpc,ilmpc,co,nk,nk_,labmpc,
     &               type,typeboun,nmethod,iperturb,fixed,vold,
     &               node1,mi,label)
              enddo
              cycle
            endif
!     
!     beams     
!     
!     a mean rotation MPC about the same axis generated in a previous
!     step is still active: the SPC is applied to its angle node
!     
            call meanrotnodes(knor(indexk+1),4,ipompc,nodempc,
     &           nmpc,ikmpc,ilmpc,labmpc,nang,iang)
            nodeang=0
            do k=1,nang
              dot=a(1,idirref)*co(1,iang(k))+a(2,idirref)*co(2,iang(k))+
     &             a(3,idirref)*co(3,iang(k))
              if(dabs(dot).gt.0.9999d0) then
                nodeang=iang(k)
                val=val*dot
              endif
            enddo
!     
            if(nodeang.eq.0) then
!     
!     specific label for mean rotations for beams
!     
              label='MEANROTBSB          '
              write(27,*) 'a MEAN ROTATION MPC was generated in node ',
     &             node
              write(27,*) '                about the axis (',
     &             a(1,idirref),',',a(2,idirref),',',a(3,idirref),')'
              write(27,*)
              nnodes=0
              do j=lstart,lend,linc
                nodeact=knor(indexk+j)
                do k=1,3
                  nnodes=nnodes+1
                  call usermpc(ipompc,nodempc,coefmpc,
     &                 labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &                 nk,nk_,nodeboun,ndirboun,ikboun,ilboun,
     &                 nboun,nboun_,nnodes,nodeact,co,label,
     &                 typeboun,iperturb,node,idirref,xboun,
     &                 ialeatoric)
                enddo
              enddo
!     
!     rotation value term
!     
              nodeact=nk+1
              do k=1,3
                co(k,nodeact)=a(k,idirref)
              enddo
              nnodes=nnodes+1
              call usermpc(ipompc,nodempc,coefmpc,
     &             labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &             nk,nk_,nodeboun,ndirboun,ikboun,ilboun,
     &             nboun,nboun_,nnodes,nodeact,co,label,
     &             typeboun,iperturb,node,idirref,xboun,
     &             ialeatoric)
!     
!     inhomogeneous term
!     
              nodeact=0
              call usermpc(ipompc,nodempc,coefmpc,
     &             labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &             nk,nk_,nodeboun,ndirboun,ikboun,ilboun,
     &             nboun,nboun_,nnodes,nodeact,co,label,
     &             typeboun,iperturb,node,idirref,xboun,
     &             ialeatoric)
!     
!     end meanrotationmpc
!     
              if(nodeact.ne.-1) then
                nodeang=nk
                call beamrotini(nodeang,knor(indexk+1),co,vold,mi)
              endif
            endif
!     
!     SPC angle term
!     
            if(nodeang.ne.0) then
              idir=1
              type='B'
              call bounadd(nodeang,idir,idir,val,nodeboun,
     &             ndirboun,xboun,nboun,nboun_,iamboun,
     &             iamplitude,nam,ipompc,nodempc,coefmpc,
     &             nmpc,nmpc_,mpcfree,inotr,trab,ntrans,
     &             ikboun,ilboun,ikmpc,ilmpc,co,nk,nk_,labmpc,
     &             type,typeboun,nmethod,iperturb,fixed,vold,
     &             nodeang,mi,label)
!     
!     storing the index of the SPC with the angle
!     value in ilboun(id)
!     
              idof=8*(nodeang-1)+1
              call nident(ikboun,idof,nboun,j)
              ilboun(id)=ilboun(j)
            endif
!     
!     for quadratic beams: fixing the middle nodes in between the
!     end nodes
!     
!     the middle node is an affine function of the corner nodes:
!     
!     x_mid-x_c=cmid*((x_1+x_2)/2-x_c), x_c=(x_1+x_2+x_3+x_4)/4
!     
!     1,2: corner nodes next to the middle node; 3,4: opposite ones.
!     cmid=1 for a rectangular section. The corners of a circular
!     section are at t/(2*sqrt(2)), its middle nodes at t/2 (cf.
!     gen3dfrom1d.f), hence cmid=sqrt(2):
!     
!     2*u_mid=(1+cmid)/2*(u_1+u_2)+(1-cmid)/2*(u_3+u_4)
!     
            if((lakon(ielem)(7:7).eq.'B').and.
     &           (lakon(ielem)(4:4).eq.'2')) then
              cmid=1.d0
              if(lakon(ielem)(8:8).eq.'C') cmid=dsqrt(2.d0)
              do k=1,4
                newnode=knor(indexk+midfix(1,k))
                do idir=1,3
                  idof=8*(newnode-1)+idir
                  call nident(ikmpc,idof,nmpc,id)
                  if((id.le.0).or.(ikmpc(id).ne.idof)) then
                    nmpc=nmpc+1
                    if(nmpc.gt.nmpc_) then
                      write(*,*) 
     &                     '*ERROR in gen3dboun: increase nmpc_'
                      call exit(201)
                    endif
                    labmpc(nmpc)='                    '
                    ipompc(nmpc)=mpcfree
                    do j=nmpc,id+2,-1
                      ikmpc(j)=ikmpc(j-1)
                      ilmpc(j)=ilmpc(j-1)
                    enddo
                    ikmpc(id+1)=idof
                    ilmpc(id+1)=nmpc
                    nodempc(1,mpcfree)=newnode
                    nodempc(2,mpcfree)=idir
                    coefmpc(mpcfree)=2.d0
                    mpcfree=nodempc(3,mpcfree)
                    if(mpcfree.eq.0) then
                      write(*,*) 
     &                     '*ERROR in gen3dboun: increase memmpc_'
                      call exit(201)
                    endif
!     
!     opposite corner nodes (circular section only)
!     
                    if(lakon(ielem)(8:8).eq.'C') then
                      do j=2,3
                        nodempc(1,mpcfree)=
     &                       knor(indexk+midfix(j,mod(k+1,4)+1))
                        nodempc(2,mpcfree)=idir
                        coefmpc(mpcfree)=-(1.d0-cmid)/2.d0
                        mpcfree=nodempc(3,mpcfree)
                        if(mpcfree.eq.0) then
                          write(*,*) 
     &                         '*ERROR in gen3dboun: increase memmpc_'
                          call exit(201)
                        endif
                      enddo
                    endif
!     
                    nodempc(1,mpcfree)=knor(indexk+midfix(2,k))
                    nodempc(2,mpcfree)=idir
                    coefmpc(mpcfree)=-(1.d0+cmid)/2.d0
                    mpcfree=nodempc(3,mpcfree)
                    if(mpcfree.eq.0) then
                      write(*,*) 
     &                     '*ERROR in gen3dboun: increase memmpc_'
                      call exit(201)
                    endif
                    nodempc(1,mpcfree)=knor(indexk+midfix(3,k))
                    nodempc(2,mpcfree)=idir
                    coefmpc(mpcfree)=-(1.d0+cmid)/2.d0
                    mpcfreenew=nodempc(3,mpcfree)
                    if(mpcfreenew.eq.0) then
                      write(*,*) 
     &                     '*ERROR in gen3dboun: increase memmpc_'
                      call exit(201)
                    endif
                    nodempc(3,mpcfree)=0
                    mpcfree=mpcfreenew
                  endif
                enddo
              enddo
            endif
!     
            cycle
          endif
!     
!     3. no existing knot
!     translational dof
!     
!     a) 2d shell element: generate MPC's
!     
!     u(n_1)+u(n_3)=2*u(n)
!     
          if(lakon(ielem)(7:7).eq.'L') then
            newnode=knor(indexk+1)
            idof=8*(newnode-1)+idir
            call nident(ikmpc,idof,nmpc,id)
            if((id.le.0).or.(ikmpc(id).ne.idof)) then
              nmpc=nmpc+1
              if(nmpc.gt.nmpc_) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase nmpc_'
                call exit(201)
              endif
              labmpc(nmpc)='                    '
              ipompc(nmpc)=mpcfree
              do j=nmpc,id+2,-1
                ikmpc(j)=ikmpc(j-1)
                ilmpc(j)=ilmpc(j-1)
              enddo
              ikmpc(id+1)=idof
              ilmpc(id+1)=nmpc
              nodempc(1,mpcfree)=newnode
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=1.d0
              mpcfree=nodempc(3,mpcfree)
              if(mpcfree.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase memmpc_'
                call exit(201)
              endif
              nodempc(1,mpcfree)=knor(indexk+3)
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=1.d0
              mpcfree=nodempc(3,mpcfree)
              if(mpcfree.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase memmpc_'
                call exit(201)
              endif
              nodempc(1,mpcfree)=node
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=-2.d0
              mpcfreenew=nodempc(3,mpcfree)
              if(mpcfreenew.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase memmpc_'
                call exit(201)
              endif
              nodempc(3,mpcfree)=0
              mpcfree=mpcfreenew
            elseif(itied.eq.2) then
!     
!     tied node: other dependent term
!     
              call gen3dtielink(0,knor(indexk+1),3,node,idir,0,
     &            ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,
     &            mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &            nam,iamboun)
            endif
!     
!     u(n_2)=u(n)
!     
            newnode=knor(indexk+2)
            idof=8*(newnode-1)+idir
            call nident(ikmpc,idof,nmpc,id)
            if((id.le.0).or.(ikmpc(id).ne.idof)) then
              nmpc=nmpc+1
              if(nmpc.gt.nmpc_) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase nmpc_'
                call exit(201)
              endif
              labmpc(nmpc)='                    '
              ipompc(nmpc)=mpcfree
              do j=nmpc,id+2,-1
                ikmpc(j)=ikmpc(j-1)
                ilmpc(j)=ilmpc(j-1)
              enddo
              ikmpc(id+1)=idof
              ilmpc(id+1)=nmpc
              nodempc(1,mpcfree)=newnode
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=1.d0
              mpcfree=nodempc(3,mpcfree)
              if(mpcfree.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase memmpc_'
                call exit(201)
              endif
              nodempc(1,mpcfree)=node
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=-1.d0
              mpcfreenew=nodempc(3,mpcfree)
              if(mpcfreenew.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase memmpc_'
                call exit(201)
              endif
              nodempc(3,mpcfree)=0
              mpcfree=mpcfreenew
            elseif(itied.eq.2) then
!     
!     tied node: other dependent term
!     
              call gen3dtielink(2,knor(indexk+1),3,node,idir,0,
     &            ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,
     &            mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &            nam,iamboun)
            endif
!     
!     fixing the temperature degrees of freedom
!     
            if(idir.eq.0) then
!     
!     t(n_3)=t(n)
!     
              newnode=knor(indexk+3)
              idof=8*(newnode-1)+idir
              call nident(ikmpc,idof,nmpc,id)
              if((id.le.0).or.(ikmpc(id).ne.idof)) then
                nmpc=nmpc+1
                if(nmpc.gt.nmpc_) then
                  write(*,*) 
     &                 '*ERROR in gen3dboun: increase nmpc_'
                  call exit(201)
                endif
                labmpc(nmpc)='                    '
                ipompc(nmpc)=mpcfree
                do j=nmpc,id+2,-1
                  ikmpc(j)=ikmpc(j-1)
                  ilmpc(j)=ilmpc(j-1)
                enddo
                ikmpc(id+1)=idof
                ilmpc(id+1)=nmpc
                nodempc(1,mpcfree)=newnode
                nodempc(2,mpcfree)=idir
                coefmpc(mpcfree)=1.d0
                mpcfree=nodempc(3,mpcfree)
                if(mpcfree.eq.0) then
                  write(*,*) 
     &                 '*ERROR in gen3dboun: increase memmpc_'
                  call exit(201)
                endif
                nodempc(1,mpcfree)=node
                nodempc(2,mpcfree)=idir
                coefmpc(mpcfree)=-1.d0
                mpcfreenew=nodempc(3,mpcfree)
                if(mpcfreenew.eq.0) then
                  write(*,*) 
     &                 '*ERROR in gen3dboun: increase memmpc_'
                  call exit(201)
                endif
                nodempc(3,mpcfree)=0
                mpcfree=mpcfreenew
              elseif(itied.eq.2) then
!     
!     tied node: other dependent term
!     
                call gen3dtielink(3,knor(indexk+1),3,node,idir,0,
     &              ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,
     &              mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &              nam,iamboun)
              endif
            endif
          elseif(lakon(ielem)(7:7).eq.'B') then
!     
!     b) 1d beam element: generate MPC's
!     
!     u(n_1)+u(n_2)+u(n_3)+u(n_4)=4*u(n)
!     
            nnode=4
            xnode=4.d0
            newnode=knor(indexk+1)
            idof=8*(newnode-1)+idir
            call nident(ikmpc,idof,nmpc,id)
            if((id.le.0).or.(ikmpc(id).ne.idof)) then
              nmpc=nmpc+1
              if(nmpc.gt.nmpc_) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase nmpc_'
                call exit(201)
              endif
              labmpc(nmpc)='                    '
              ipompc(nmpc)=mpcfree
              do j=nmpc,id+2,-1
                ikmpc(j)=ikmpc(j-1)
                ilmpc(j)=ilmpc(j-1)
              enddo
              ikmpc(id+1)=idof
              ilmpc(id+1)=nmpc
              nodempc(1,mpcfree)=newnode
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=1.d0
              mpcfree=nodempc(3,mpcfree)
              if(mpcfree.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase memmpc_'
                call exit(201)
              endif
              do k=2,nnode
                nodempc(1,mpcfree)=knor(indexk+k)
                nodempc(2,mpcfree)=idir
                coefmpc(mpcfree)=1.d0
                mpcfree=nodempc(3,mpcfree)
                if(mpcfree.eq.0) then
                  write(*,*) 
     &                 '*ERROR in gen3dboun: increase memmpc_'
                  call exit(201)
                endif
              enddo
              nodempc(1,mpcfree)=node
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=-xnode
              mpcfreenew=nodempc(3,mpcfree)
              if(mpcfreenew.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dboun: increase memmpc_'
                call exit(201)
              endif
              nodempc(3,mpcfree)=0
              mpcfree=mpcfreenew
            elseif(itied.eq.2) then
!     
!     tied node: other dependent term
!     
              call gen3dtielink(0,knor(indexk+1),4,node,idir,0,
     &            ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,
     &            mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &            nam,iamboun)
            endif
!     
!     fixing the temperature degrees of freedom
!     
            if(idir.eq.0) then
              do k=2,4
!     
!     t(n_k)=t(n), k=2,4
!     
                newnode=knor(indexk+k)
                idof=8*(newnode-1)+idir
                call nident(ikmpc,idof,nmpc,id)
                if((id.le.0).or.(ikmpc(id).ne.idof)) then
                  nmpc=nmpc+1
                  if(nmpc.gt.nmpc_) then
                    write(*,*) 
     &                   '*ERROR in gen3dboun: increase nmpc_'
                    call exit(201)
                  endif
                  labmpc(nmpc)='                    '
                  ipompc(nmpc)=mpcfree
                  do j=nmpc,id+2,-1
                    ikmpc(j)=ikmpc(j-1)
                    ilmpc(j)=ilmpc(j-1)
                  enddo
                  ikmpc(id+1)=idof
                  ilmpc(id+1)=nmpc
                  nodempc(1,mpcfree)=newnode
                  nodempc(2,mpcfree)=idir
                  coefmpc(mpcfree)=1.d0
                  mpcfree=nodempc(3,mpcfree)
                  if(mpcfree.eq.0) then
                    write(*,*) 
     &                   '*ERROR in gen3dboun: increase memmpc_'
                    call exit(201)
                  endif
                  nodempc(1,mpcfree)=node
                  nodempc(2,mpcfree)=idir
                  coefmpc(mpcfree)=-1.d0
                  mpcfreenew=nodempc(3,mpcfree)
                  if(mpcfreenew.eq.0) then
                    write(*,*) 
     &                   '*ERROR in gen3dboun: increase memmpc_'
                    call exit(201)
                  endif
                  nodempc(3,mpcfree)=0
                  mpcfree=mpcfreenew
                elseif(itied.eq.2) then
!     
!     tied node: other dependent term
!     
                  call gen3dtielink(k,knor(indexk+1),4,node,idir,0,
     &                ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,
     &                mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &                nam,iamboun)
                endif
              enddo
            endif
          else
!     
!     c)       2d plane stress, plane strain or axisymmetric
!     element: MPC in all but z-direction
!     
            newnode=knor(indexk+2)
            idof=8*(newnode-1)+idir
            call nident(ikmpc,idof,nmpc,id)
            if(((id.le.0).or.(ikmpc(id).ne.idof)).and.
     &           (idir.ne.3)) then
              nmpc=nmpc+1
              if(nmpc.gt.nmpc_) then
                write(*,*) 
     &               '*ERROR in gen3dmpc: increase nmpc_'
                call exit(201)
              endif
              labmpc(nmpc)='                    '
              ipompc(nmpc)=mpcfree
              do j=nmpc,id+2,-1
                ikmpc(j)=ikmpc(j-1)
                ilmpc(j)=ilmpc(j-1)
              enddo
              ikmpc(id+1)=idof
              ilmpc(id+1)=nmpc
              nodempc(1,mpcfree)=newnode
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=1.d0
              mpcfree=nodempc(3,mpcfree)
              if(mpcfree.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dmpc: increase memmpc_'
                call exit(201)
              endif
              nodempc(1,mpcfree)=node
              nodempc(2,mpcfree)=idir
              coefmpc(mpcfree)=-1.d0
              mpcfreenew=nodempc(3,mpcfree)
              if(mpcfreenew.eq.0) then
                write(*,*) 
     &               '*ERROR in gen3dmpc: increase memmpc_'
                call exit(201)
              endif
              nodempc(3,mpcfree)=0
              mpcfree=mpcfreenew
            elseif((itied.eq.2).and.(idir.ne.3)) then
!     
!     tied node: other dependent term
!     
              call gen3dtielink(2,knor(indexk+1),3,node,idir,0,
     &            ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,
     &            mpcfree,ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,
     &            nam,iamboun)
            endif
          endif
        endif
      enddo loop
!     
      return
      end


