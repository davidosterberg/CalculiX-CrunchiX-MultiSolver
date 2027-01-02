!     
!     CalculiX - A 3-dimensional finite element program
!     Copyright (C) 1998-2015 Guido Dhondt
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
      subroutine rigidbodys(inpc,textpart,set,istartset,iendset,
     &     ialset,nset,nset_,nalset,nalset_,ipompc,nodempc,coefmpc,
     &     labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,lakon,ipkon,kon,nk,nk_,
     &     nodeboun,ndirboun,ikboun,ilboun,nboun,nboun_,iperturb,ne_,
     &     ctrl,typeboun,istep,istat,n,iline,ipol,inl,ipoinp,inp,co,
     &     ipoinpc,ier)
!     
!     reading the input deck: *RIGID BODY
!     
      implicit none
!     
      character*1 typeboun(*),inpc(*)
      character*8 lakon(*)
      character*20 labmpc(*)
      character*81 set(*),elset,noset
      character*132 textpart(16)
!     
      integer istartset(*),iendset(*),ialset(*),ipompc(*),
     &     nodempc(3,*),
     &     nset,nset_,nalset,nalset_,nmpc,nmpc_,mpcfree,nk,nk_,ikmpc(*),
     &     ilmpc(*),ipkon(*),kon(*),inoset,ielset,i,node,ielement,id,
     &     indexe,nope,istep,istat,n,irefnode,irotnode,ne_,
     &     j,idof,k,l,mpcfreeold,nodeboun(*),ndirboun(*),ikboun(*),
     &     ilboun(*),
     &     nboun,nboun_,key,iperturb(*),ipos,iline,ipol,inl,ipoinp(2,*),
     &     inp(3,*),ipoinpc(0:*),jmin,jmax,ier
!     
      real*8 coefmpc(*),ctrl(*),co(3,*)
!     
      jmin=1
      jmax=3
!     
      if(istep.gt.0) then
        write(*,*) 
     &       '*ERROR reading *RIGID BODY: *RIGID BODY should be placed'
        write(*,*) '  before all step definitions'
        ier=1
        return
      endif
!     
!     *RIGID BODY does not change the procedure or enable NLGEOM.
!     
      if(iperturb(1).eq.1) then
        write(*,*) '*ERROR reading *RIGID BODY: the *RIGID BODY option'
        write(*,*) '       cannot be used in a perturbation step'
        ier=1
        return
      endif
!     
      elset='
     &'
      noset='
     &'
      irefnode=0
      irotnode=0
!     
      do i=2,n
        if(textpart(i)(1:6).eq.'ELSET=') then
          if(noset(1:1).eq.' ') then
            elset(1:80)=textpart(i)(7:86)
            ipos=index(elset,' ')
            elset(ipos:ipos)='E'
          else
            write(*,*) '*ERROR reading *RIGID BODY: either NSET or'
            write(*,*) '       ELSET can be specified, not both'
            ier=1
            return
          endif
        elseif(textpart(i)(1:8).eq.'PINNSET=') then
          if(elset(1:1).eq.' ') then
            noset(1:80)=textpart(i)(9:88)
            ipos=index(noset,' ')
            noset(ipos:ipos)='N'
          else
            write(*,*) '*ERROR reading *RIGID BODY: either NSET or'
            write(*,*) '       ELSET can be specified, not both'
            ier=1
            return
          endif
        elseif(textpart(i)(1:5).eq.'NSET=') then
          if(elset(1:1).eq.' ') then
            noset(1:80)=textpart(i)(6:85)
            ipos=index(noset,' ')
            noset(ipos:ipos)='N'
          else
            write(*,*) '*ERROR reading *RIGID BODY: either NSET or'
            write(*,*) '       ELSET can be specified, not both'
            ier=1
            return
          endif
        elseif(textpart(i)(1:8).eq.'REFNODE=') then
          read(textpart(i)(9:18),'(i10)',iostat=istat) irefnode
          if(istat.gt.0) then
            call inputerror(inpc,ipoinpc,iline,
     &           "*RIGID BODY%",ier)
            return
          endif
          if(irefnode.gt.nk) then
            write(*,*) '*ERROR reading *RIGID BODY: ref node',
     &           irefnode
            write(*,*) '       has not been defined'
            ier=1
            return
          endif
        elseif(textpart(i)(1:8).eq.'ROTNODE=') then
          read(textpart(i)(9:18),'(i10)',iostat=istat) irotnode
          if(istat.gt.0) then
            call inputerror(inpc,ipoinpc,iline,
     &           "*RIGID BODY%",ier)
            return
          endif
          if(irotnode.gt.nk) then
            write(*,*) '*ERROR reading *RIGID BODY: rot node',
     &           irotnode
            write(*,*) '       has not been defined'
            ier=1
            return
          endif
        else
          write(*,*) 
     &         '*WARNING reading *RIGID BODY: parameter not recognized:'
          write(*,*) '         ',
     &         textpart(i)(1:index(textpart(i),' ')-1)
          call inputwarning(inpc,ipoinpc,iline,
     &         "*RIGID BODY%")
        endif
      enddo
!     
!     check whether a set was defined
!     
      if((elset(1:1).eq.' ').and.
     &     (noset(1:1).eq.' ')) then
        write(*,*) '*WARNING reading *RIGID BODY: no set defined'
        call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &       ipoinp,inp,ipoinpc)
        return
      endif
!     
      inoset=0
      ielset=0
!     
!     checking whether the set exists
!     
      if(noset(1:1).ne.' ') then
c     do i=1,nset
c     if(set(i).eq.noset) then
c     inoset=i
c     exit
c     endif
c     enddo
        call cident81(set,noset,nset,id)
        if(id.gt.0) then
          if(noset.eq.set(id)) then
            inoset=id
          endif
        endif
        if(inoset.eq.0) then
          write(*,*) '*WARNING reading *RIGID BODY: node set ',noset
          write(*,*) '         does not exist'
          call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &         ipoinp,inp,ipoinpc)
          return
        endif
      endif
!     
      if(elset(1:1).ne.' ') then
c     do i=1,nset
c     if(set(i).eq.elset) then
c     ielset=i
c     exit
c     endif
c     enddo
        call cident81(set,elset,nset,id)
        if(id.gt.0) then
          if(elset.eq.set(id)) then
            ielset=id
          endif
        endif
        if(ielset.eq.0) then
          write(*,*) '*WARNING reading *RIGID BODY: element set ',
     &         elset
          write(*,*) '         does not exist'
          call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &         ipoinp,inp,ipoinpc)
          return
        endif
      endif
!     
!     check for the existence of irefnode and irotnode; if none were
!     defined, new nodes are generated
!     
      if(irefnode.eq.0) then
        nk=nk+1
        if(nk.gt.nk_) then
          write(*,*) '*ERROR reading *RIGID BODY: increase nk_'
          ier=1
          return
        endif
        irefnode=nk
!     
!     default position of the reference node is the origin
!     
        co(1,nk)=0.d0
        co(2,nk)=0.d0
        co(3,nk)=0.d0
      endif
!     
      if(irotnode.eq.0) then
        nk=nk+1
        if(nk.gt.nk_) then
          write(*,*) '*ERROR reading *RIGID BODY: increase nk_'
          ier=1
          return
        endif
        irotnode=nk
      endif
!     expose the rigid-body rotations on the rotational dofs of the
!     reference node.  This is the same mapping used by *KINEMATIC:
!     reference-node dofs 4-6 are tied to rotational-node dofs 1-3.
      do k=1,3
        idof=8*(irefnode-1)+k+3
        call nident(ikmpc,idof,nmpc,id)
        if(id.gt.0) then
          if(ikmpc(id).eq.idof) cycle
        endif
        nmpc=nmpc+1
        if(nmpc.gt.nmpc_) then
          write(*,*) '*ERROR reading *RIGID BODY: increase nmpc_'
          ier=1
          return
        endif
        ipompc(nmpc)=mpcfree
        labmpc(nmpc)='ROTTRACOUPLING      '
        do l=nmpc,id+2,-1
          ikmpc(l)=ikmpc(l-1)
          ilmpc(l)=ilmpc(l-1)
        enddo
        ikmpc(id+1)=idof
        ilmpc(id+1)=nmpc
!
!       rotational dof on the reference node
!
        nodempc(1,mpcfree)=irefnode
        nodempc(2,mpcfree)=k+3
        coefmpc(mpcfree)=1.d0
        mpcfree=nodempc(3,mpcfree)
!
!       corresponding translational dof on the rotational node
!
        nodempc(1,mpcfree)=irotnode
        nodempc(2,mpcfree)=k
        coefmpc(mpcfree)=-1.d0
        mpcfreeold=mpcfree
        mpcfree=nodempc(3,mpcfree)
        nodempc(3,mpcfreeold)=0
      enddo
!     
!     check whether other equations apply to the dependent nodes
!     
      if(inoset.ne.0) then
        do i=istartset(inoset),iendset(inoset)
          node=ialset(i)
          if(node.gt.nk_) then
            write(*,*) '*ERROR reading *RIGID BODY: node ',node
            write(*,*) '       belonging to set ',noset
            write(*,*) '       has not been defined'
            ier=1
            return
          endif
          if((node.eq.irefnode).or.(node.eq.irotnode)) cycle
          do j=1,3
            idof=8*(node-1)+j
            call nident(ikmpc,idof,nmpc,id)
            if(id.gt.0) then
              if(ikmpc(id).eq.idof) then
                write(*,*) '*WARNING reading *RIGID BODY: dof ',j
                write(*,*) '         of node ',node,' belonging'
                write(*,*) '         to a rigid body is detected'
                write(*,*) '         on the dependent side of '
                write(*,*) '         another equation; no rigid'
                write(*,*) '         body constrained applied'
              endif
            endif
          enddo
        enddo
      endif
!     
      if(ielset.ne.0) then
        do i=istartset(ielset),iendset(ielset)
          ielement=ialset(i)
          if(ielement.le.0) cycle
          if(ielement.gt.ne_) then
            write(*,*) '*ERROR reading *RIGID BODY: element ',
     &           ielement
            write(*,*) '       belonging to set ',elset
            write(*,*) '       has not been defined'
            ier=1
            return
          endif
          if(ipkon(ielement).lt.0) cycle
          indexe=ipkon(ielement)
          call rigidbodynodes(lakon(ielement),nope)
          do k=indexe+1,indexe+nope
            node=kon(k)
            if((node.eq.irefnode).or.(node.eq.irotnode)) cycle
            do j=1,3
              idof=8*(node-1)+j
              call nident(ikmpc,idof,nmpc,id)
              if(id.gt.0) then
                if(ikmpc(id).eq.idof) then
                  write(*,*)'*WARNING reading *RIGID BODY: dof ',
     &                 j,'of node ',node,' belonging to a'
                  write(*,*)'         rigid body is detected on th
     &e dependent side of another'
                  write(*,*)'         equation; no rigid body cons
     &trained applied'
                endif
              endif
            enddo
          enddo
        enddo
      endif
!     
!     generating the equations in basis form
!     
!     node set
!     
      if(inoset.ne.0) then
        do i=istartset(inoset),iendset(inoset)
          node=ialset(i)
          if(node.gt.0) then
            if((node.eq.irefnode).or.(node.eq.irotnode)) cycle
            call rigidmpc(ipompc,nodempc,coefmpc,irefnode,irotnode,
     &           labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,nk,nk_,
     &           nodeboun,ndirboun,ikboun,ilboun,nboun,nboun_,node,
     &           typeboun,co,jmin,jmax)
          else
            node=ialset(i-2)
            do
              node=node-ialset(i)
              if(node.ge.ialset(i-1)) exit
              if((node.eq.irefnode).or.(node.eq.irotnode)) cycle
              call rigidmpc(ipompc,nodempc,coefmpc,irefnode,
     &             irotnode,labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &             nk,nk_,nodeboun,ndirboun,ikboun,ilboun,nboun,
     &             nboun_,node,typeboun,co,jmin,jmax)
            enddo
          endif
        enddo
      endif
!     
!     element set
!     
      if(ielset.ne.0) then
        do i=istartset(ielset),iendset(ielset)
          ielement=ialset(i)
          if(ielement.gt.0) then
            if(ipkon(ielement).lt.0) cycle
            indexe=ipkon(ielement)
            call rigidbodynodes(lakon(ielement),nope)
            do k=indexe+1,indexe+nope
              node=kon(k)
              if((node.eq.irefnode).or.(node.eq.irotnode)) cycle
              call rigidmpc(ipompc,nodempc,coefmpc,irefnode,
     &             irotnode,labmpc,nmpc,nmpc_,mpcfree,ikmpc,ilmpc,
     &             nk,nk_,nodeboun,ndirboun,ikboun,ilboun,nboun,
     &             nboun_,node,typeboun,co,jmin,jmax)
            enddo
          else
            ielement=ialset(i-2)
            do
              ielement=ielement-ialset(i)
              if(ielement.ge.ialset(i-1)) exit
              if(ipkon(ielement).lt.0) cycle
              indexe=ipkon(ielement)
              call rigidbodynodes(lakon(ielement),nope)
              do k=indexe+1,indexe+nope
                node=kon(k)
                if((node.eq.irefnode).or.(node.eq.irotnode)) cycle
                call rigidmpc(ipompc,nodempc,coefmpc,irefnode,
     &               irotnode,labmpc,nmpc,nmpc_,mpcfree,ikmpc,
     &               ilmpc,nk,nk_,nodeboun,ndirboun,ikboun,ilboun,
     &               nboun,nboun_,node,typeboun,co,jmin,jmax)
              enddo
            enddo
          endif
        enddo
      endif
!     
      call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &     ipoinp,inp,ipoinpc)
!     
      return
      end

      subroutine rigidbodyshells(ne,nk,nmpc,nmpc_,mpcfree,ipompc,
     &     nodempc,coefmpc,labmpc,ikmpc,ilmpc,ipkon,kon,lakon,
     &     ielform)
!
!     Native shells use total additive rotation vectors, like the rigid
!     rotation node. Tie all three components in linear and nonlinear
!     analyses. Keep the RIGID translation MPCs: their initial coefficients
!     give small-rotation kinematics and nonlinmpc supplies finite rotations
!     only when the requested analysis calls for them.
!
      implicit none
      integer ne,nk,nmpc,nmpc_,mpcfree,ielform(*),
     &     ipompc(*),nodempc(3,*),ikmpc(*),ilmpc(*),ipkon(*),kon(*),
     &     e,i,j,node,refnode,nope,index,idof,id,l,nadded,mpcfreeold
      character*8 lakon(*)
      character*20 labmpc(*)
      real*8 coefmpc(*)
      integer,allocatable :: shellnode(:),done(:)
!
      allocate(shellnode(nk),done(nk))
      shellnode=0
      done=0
      do e=1,ne
        if((ipkon(e).lt.0).or.(ielform(e).le.0)) cycle
        if(lakon(e)(1:1).ne.'S') cycle
        call rigidbodynodes(lakon(e),nope)
        do j=1,nope
          node=kon(ipkon(e)+j)
          if((node.gt.0).and.(node.le.nk)) shellnode(node)=1
        enddo
      enddo
!
      nadded=0
      do i=1,nmpc
        if(labmpc(i)(1:5).ne.'RIGID') cycle
        index=ipompc(i)
        node=nodempc(1,index)
        if((node.le.0).or.(node.gt.nk)) cycle
        if(shellnode(node).eq.0) cycle
        index=nodempc(3,index)
        if(index.eq.0) cycle
        refnode=nodempc(1,index)
        if((refnode.le.0).or.(refnode.gt.nk)) cycle
        if(done(node).eq.1) cycle
        done(node)=1
        do j=4,6
          idof=8*(node-1)+j
          call nident(ikmpc,idof,nmpc,id)
          if(id.gt.0) then
            if(ikmpc(id).eq.idof) cycle
          endif
          nmpc=nmpc+1
          if(nmpc.gt.nmpc_) then
            write(*,*) '*ERROR in rigidbodyshells: increase nmpc_'
            call exit(201)
          endif
          ipompc(nmpc)=mpcfree
!         These are total-value linear equations even in NLGEOM. A blank
!         label keeps them out of the nonlinear/user-MPC update path.
          labmpc(nmpc)='                    '
          do l=nmpc,id+2,-1
            ikmpc(l)=ikmpc(l-1)
            ilmpc(l)=ilmpc(l-1)
          enddo
          ikmpc(id+1)=idof
          ilmpc(id+1)=nmpc
          nodempc(1,mpcfree)=node
          nodempc(2,mpcfree)=j
          coefmpc(mpcfree)=1.d0
          mpcfreeold=mpcfree
          mpcfree=nodempc(3,mpcfree)
          nodempc(1,mpcfree)=refnode
          nodempc(2,mpcfree)=j
          coefmpc(mpcfree)=-1.d0
          nodempc(3,mpcfreeold)=mpcfree
          mpcfreeold=mpcfree
          mpcfree=nodempc(3,mpcfree)
          nodempc(3,mpcfreeold)=0
          nadded=nadded+1
        enddo
      enddo
      if(nadded.gt.0) then
        write(*,*) '*INFO in rigidbodyshells: added',nadded,
     &       ' linear shell-rotation MPCs for *RIGID BODY'
      endif
      deallocate(shellnode,done)
      return
      end

      subroutine rigidbodynodes(lakonl,nope)
!
!     Connectivity length before shell/beam expansion. Used for all
!     explicit and generated ELSET entries and for membership checks.
!
      implicit none
      character*8 lakonl
      integer nope
      if(lakonl(1:1).eq.'S') then
        if(lakonl(2:2).eq.'3') then
          nope=3
        elseif(lakonl(2:2).eq.'4') then
          nope=4
        elseif(lakonl(2:2).eq.'6') then
          nope=6
        elseif(lakonl(2:2).eq.'8') then
          nope=8
        else
          write(*,*) '*ERROR in rigidbodynodes: unsupported shell ',
     &         lakonl
          call exit(201)
        endif
      elseif(lakonl(1:1).eq.'B') then
        if(lakonl(3:3).eq.'1') then
          nope=2
        else
          nope=3
        endif
      elseif(lakonl(2:5).eq.'BUSH') then
        nope=2
      elseif((lakonl(1:2).eq.'CP').or.(lakonl(1:2).eq.'CA').or.
     &       (lakonl(1:3).eq.'M3D').or.(lakonl(1:3).eq.'T3D')) then
!
!       plane stress, plane strain, axisymmetric, membrane and truss
!       elements
!
        read(lakonl(4:4),'(i1)') nope
      elseif(lakonl(4:4).eq.'2') then
        nope=20
      elseif(lakonl(4:4).eq.'8') then
        nope=8
      elseif(lakonl(4:5).eq.'10') then
        nope=10
      elseif(lakonl(4:4).eq.'4') then
        nope=4
      elseif(lakonl(4:5).eq.'15') then
        nope=15
      else
        nope=6
      endif
      return
      end

      subroutine rigidbodycheck(ne,nk,nmpc,ipompc,nodempc,labmpc,
     &     ipkon,kon,lakon,ielform)
!
!     Reject unsupported member formulations before gen3delem changes
!     their connectivity.
!
!     A rigid body prescribes the displacements of its nodes, not the
!     rotations of beams and expanded shells. An expanded shell follows
!     the rotation of the body only if all nodes of an element belong
!     to it. If just an edge or a node belongs to the body the
!     connection is a hinge, i.e. moments get lost without a message.
!     Therefore, a member node is accepted in expanded shells if at
!     least one of these shells is completely in the body. Nodes of
!     beams, and nodes shared by expanded and native shells, are not
!     supported.
!
      implicit none
      integer ne,nk,nmpc,ipompc(*),nodempc(3,*),ipkon(*),kon(*),
     &     ielform(*),i,e,j,node,nope
      character*20 labmpc(*)
      character*8 lakon(*)
      logical complete
!
!     member: node belongs to a rigid body
!     held: node belongs to an expanded shell which is completely in a
!           rigid body
!     native: node belongs to a native shell
!
      logical,allocatable :: member(:),held(:),native(:)
      integer,allocatable :: irefnode(:)
      allocate(member(nk),held(nk),native(nk),irefnode(nk))
      member=.false.
      held=.false.
      native=.false.
      irefnode=0
      do i=1,nmpc
        if(labmpc(i)(1:5).ne.'RIGID') cycle
        node=nodempc(1,ipompc(i))
        if((node.gt.0).and.(node.le.nk)) then
          member(node)=.true.
          if(nodempc(3,ipompc(i)).ne.0)
     &         irefnode(node)=nodempc(1,nodempc(3,ipompc(i)))
        endif
      enddo
!
      do e=1,ne
        if(ipkon(e).lt.0) cycle
        if(lakon(e)(1:1).ne.'S') cycle
        call rigidbodynodes(lakon(e),nope)
        if(ielform(e).gt.0) then
          do j=1,nope
            native(kon(ipkon(e)+j))=.true.
          enddo
          cycle
        endif
        complete=.true.
        do j=1,nope
          node=kon(ipkon(e)+j)
          if(.not.member(node)) then
            complete=.false.
          elseif(irefnode(node).ne.irefnode(kon(ipkon(e)+1))) then
            complete=.false.
          endif
        enddo
        if(.not.complete) cycle
        do j=1,nope
          held(kon(ipkon(e)+j))=.true.
        enddo
      enddo
!
      do e=1,ne
        if(ipkon(e).lt.0) cycle
        if(lakon(e)(1:1).eq.'S') then
          if(ielform(e).gt.0) cycle
        elseif(lakon(e)(1:1).ne.'B') then
          cycle
        endif
        call rigidbodynodes(lakon(e),nope)
        do j=1,nope
          node=kon(ipkon(e)+j)
          if((node.le.0).or.(node.gt.nk)) cycle
          if(.not.member(node)) cycle
          if(lakon(e)(1:1).eq.'B') then
            write(*,*) '*ERROR in rigidbodycheck: *RIGID BODY member',
     &           node,' belongs to beam element ',e
            write(*,*) '       a rigid body does not hold the rotation'
            write(*,*) '       of a beam: use solid elements or'
            write(*,*) '       shells for this part'
          elseif(native(node)) then
            write(*,*) '*ERROR in rigidbodycheck: *RIGID BODY member',
     &           node,' belongs to expanded shell element ',e
            write(*,*) '       and to a native shell element'
            write(*,*) '       use one kind of shell in this node'
          elseif(.not.held(node)) then
            write(*,*) '*ERROR in rigidbodycheck: *RIGID BODY member',
     &           node,' belongs to expanded shell element ',e
            write(*,*) '       but no shell element with this node is'
            write(*,*) '       completely in the rigid body: it would'
            write(*,*) '       be connected by a hinge. Include at'
            write(*,*) '       least one row of complete shell'
            write(*,*) '       elements or use native MITC shells'
          else
            cycle
          endif
          call exit(201)
        enddo
      enddo
      deallocate(member,held,native,irefnode)
      return
      end
