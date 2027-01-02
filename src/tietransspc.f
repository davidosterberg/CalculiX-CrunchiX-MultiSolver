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
      subroutine tietransspc(node,ibounstart,ibounend,val,nodeboun,
     &     ndirboun,xboun,nboun,nboun_,iamboun,iamplitude,nam,ipompc,
     &     nodempc,coefmpc,nmpc,nmpc_,mpcfree,inotr,trab,ntrans,ikboun,
     &     ilboun,ikmpc,ilmpc,co,nk,nk_,labmpc,type,typeboun,nmethod,
     &     iperturb,vold,mi)
!     
!     models with *TIE, second and later steps: SPC in the directions
!     ibounstart to ibounend of a node with *TRANSFORM
!     
!     bounadd.f replaces such an SPC by
!     - the MPC a_1*u_1+a_2*u_2+a_3*u_3-ub=0 with one of the u_i as
!     dependent term (ub: extra node inotr(2,node))
!     - an SPC in ub
!     
!     This may not be possible if a u_i is already the dependent term of
!     a tie, or the MPC's may contain a cycle. Therefore the MPC is
!     generated here with ub as dependent term. tiespc.f solves it for a
!     free degree of freedom as soon as all SPC's of the step are known.
!     
      implicit none
!     
      logical fixed
!     
      character*1 type,typeboun(*)
      character*20 labmpc(*),label
!     
      integer node,ibounstart,ibounend,nodeboun(*),ndirboun(*),nboun,
     &     nboun_,iamboun(*),iamplitude,nam,ipompc(*),nodempc(3,*),nmpc,
     &     nmpc_,mpcfree,inotr(2,*),ntrans,ikboun(*),ilboun(*),ikmpc(*),
     &     ilmpc(*),nk,nk_,nmethod,iperturb(*),mi(*),i,j,idof,id,index,
     &     isol,newnode,nodes(4),idirs(4),nodeown(1)
!     
      real*8 val,xboun(*),coefmpc(*),trab(7,*),co(3,*),vold(0:mi(2),*),
     &     a(3,3),coefs(4)
!     
      if(ntrans.le.0) return
      if(inotr(1,node).eq.0) return
!     
      loop: do i=max(1,ibounstart),min(3,ibounend)
        newnode=inotr(2,node)
!     
!     existing SPC: bounadd.f changes its value
!     
        if(newnode.ne.0) then
          idof=8*(newnode-1)+i
          call nident(ikboun,idof,nboun,id)
          if(id.gt.0) then
            if(ikboun(id).eq.idof) cycle
          endif
        endif
!     
!     extra node for the prescribed value (cf. bounadd.f)
!     
        if((nmethod.eq.4).and.(iperturb(1).le.1)) return
        if(newnode.eq.0) then
          nk=nk+1
          if(nk.gt.nk_) then
            write(*,*) '*ERROR in tietransspc: increase nk_'
            call exit(201)
          endif
          newnode=nk
          inotr(1,newnode)=0
          inotr(2,node)=newnode
          do j=0,mi(2)
            vold(j,newnode)=vold(j,node)
          enddo
        endif
!     
!     MPC with the extra node as dependent term. Nothing is added if the
!     MPC still exists from a previous step (SPC removed by OP=NEW)
!     
        call transformatrix(trab(1,inotr(1,node)),co(1,node),a)
        do j=1,3
          nodes(j)=node
          idirs(j)=j
          coefs(j)=a(j,i)
        enddo
        nodes(4)=newnode
        idirs(4)=i
        coefs(4)=-1.d0
        nodeown(1)=0
        call mpcinsert(nodes,idirs,coefs,4,nodeown,0,newnode,0,1,
     &       ipompc,nodempc,coefmpc,labmpc,nmpc,nmpc_,mpcfree,
     &       ikmpc,ilmpc,ikboun,ilboun,nboun,xboun,nam,iamboun,isol)
!     
!     SPC in the extra node
!     
        fixed=.false.
        label='                    '
        call bounadd(newnode,i,i,val,nodeboun,ndirboun,xboun,nboun,
     &       nboun_,iamboun,iamplitude,nam,ipompc,nodempc,coefmpc,nmpc,
     &       nmpc_,mpcfree,inotr,trab,ntrans,ikboun,ilboun,ikmpc,ilmpc,
     &       co,nk,nk_,labmpc,type,typeboun,nmethod,iperturb,fixed,vold,
     &       newnode,mi,label)
      enddo loop
!     
      return
      end
