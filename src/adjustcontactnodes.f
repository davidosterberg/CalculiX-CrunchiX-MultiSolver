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
      subroutine adjustcontactnodes(tieset,ntie,itietri,cg,straight,
     &     co,vold,xo,yo,zo,x,y,z,nx,ny,nz,istep,iinc,iit,
     &     mi,imastop,nslavnode,islavnode,set,nset,istartset,
     &     iendset,ialset,tietol,clearini,clearslavnode,itiefac,
     &     ipkon,kon,lakon,islavsurf,level)
!     
!     Adjusting contact nodes if requested by the user
!     
!     level=0: adjusting, and clearance defined before the first step
!     level=1: new clearance defined within the present step
!     
      implicit none
!     
      character*8 lakon(*)
      character*81 tieset(3,*),slavset,set(*),noset
!     
      integer ntie,
     &     itietri(2,ntie),node,neigh(1),kneigh,i,j,k,l,m,isol,iset,
     &     idummy,itri,ll,kflag,n,nx(*),ny(*),istep,iinc,mi(*),
     &     nz(*),nstart,iit,imastop(3,*),itriangle(100),ntriangle,
     &     ntriangle_,itriold,itrinew,id,nslavnode(*),islavnode(*),
     &     ipos,nset,istartset(*),iendset(*),ialset(*),iclear,
     &     istart,ilength,nope,nopes,nelems,jj,ifaces,itiefac(2,*),
     &     jfaces,islavsurf(2,*),ifaceq(8,6),ifacet(6,4),ifacew1(4,5),
     &     ifacew2(8,5),ipkon(*),kon(*),itab,ihave,ifound,iborder,
     &     nomaster,nunused,level,key,iactive,
     &     ioffset,nslav,nmatch,nestimated,jn
!
      integer,allocatable :: itrimatch(:),jmatch(:),nxs(:),nys(:),
     &     nzs(:)
!     
      real*8 cg(3,*),straight(16,*),co(3,*),vold(0:mi(2),*),p(3),
     &     dist,xo(*),yo(*),zo(*),x(*),y(*),z(*),tietol(4,*),adjust,
     &     clearini(3,9,*),clearslavnode(3,*),clear,clearnode
!
      real*8,allocatable :: gapmatch(:),xos(:),yos(:),zos(:),xs(:),
     &     ys(:),zs(:)
!     
!     nodes per face for hex elements
!     
      data ifaceq /4,3,2,1,11,10,9,12,
     &     5,6,7,8,13,14,15,16,
     &     1,2,6,5,9,18,13,17,
     &     2,3,7,6,10,19,14,18,
     &     3,4,8,7,11,20,15,19,
     &     4,1,5,8,12,17,16,20/
!     
!     nodes per face for tet elements
!     
      data ifacet /1,3,2,7,6,5,
     &     1,2,4,5,9,8,
     &     2,3,4,6,10,9,
     &     1,4,3,8,10,7/
!     
!     nodes per face for linear wedge elements
!     
      data ifacew1 /1,3,2,0,
     &     4,5,6,0,
     &     1,2,5,4,
     &     2,3,6,5,
     &     3,1,4,6/
!     
!     nodes per face for quadratic wedge elements
!     
      data ifacew2 /1,3,2,9,8,7,0,0,
     &     4,5,6,10,11,12,0,0,
     &     1,2,5,4,7,14,10,13,
     &     2,3,6,5,8,15,11,14,
     &     3,1,4,6,9,13,12,15/
!     
      do i=1,ntie
cccc  replaced on 06.12.2021 next line      
c     if(tieset(1,i)(81:81).ne.'C') cycle
cccc  by
c     if(tieset(1,i)(81:81).ne.'C') cycle
        if((tieset(1,i)(81:81).ne.'C').and.(tieset(1,i)(81:81).ne.'-'))
     &       cycle
cccc  end replace        
        kneigh=1
        slavset=tieset(2,i)
!     
!     check whether a clearance has been specified by the user
!     
c     tietol(3,i)=1.2357111317d0
        if((tietol(3,i).gt.1.2357111316d0).and.
     &       (tietol(3,i).lt.1.2357111318d0)) then
          iclear=0
        else
          iclear=1
          clear=tietol(3,i)
        endif
        key=i
        if(level.eq.1) then
          iclear=0
          call clearancedef_get(i,istep,iactive,iclear,clear)
          if(iactive.eq.0) cycle
          key=i+ntie
        endif
!     
!     itab=1: clearances per slave node (*CLEARANCE, TABULAR)
!     
        nomaster=0
        call clearancetable_count(key,itab)
!     
!     ioffset=1: the value is added to the clearance as meshed
!     
        call clearanceoffset_get(key,ioffset,clear)
        if(ioffset.eq.1) iclear=1
!     
!     check whether an adjust node set has been defined
!     only checked in the first increment of the first step
!     
        iset=0
        if((istep.eq.1).and.(level.eq.0)) then
          if(tieset(1,i)(1:1).ne.' ') then
            noset(1:80)=tieset(1,i)(1:80)
            noset(81:81)=' '
            ipos=index(noset,' ')
            noset(ipos:ipos)='N'
c     do iset=1,nset
c     if(set(iset).eq.noset) exit
c     enddo
            call cident81(set,noset,nset,id)
            iset=nset+1
            if(id.gt.0) then
              if(noset.eq.set(id)) then
                iset=id
              endif
            endif
            kflag=1
            call isortii(ialset(istartset(iset)),idummy,
     &           iendset(iset)-istartset(iset)+1,kflag)
          endif
        endif
!     
!     search a master face for each slave node; determine the
!     distance and adjust it if requested by the user
!     
        nstart=itietri(1,i)-1
        n=itietri(2,i)-nstart
        if(n.lt.kneigh) kneigh=n
        do j=1,n
          xo(j)=cg(1,nstart+j)
          x(j)=xo(j)
          nx(j)=j
          yo(j)=cg(2,nstart+j)
          y(j)=yo(j)
          ny(j)=j
          zo(j)=cg(3,nstart+j)
          z(j)=zo(j)
          nz(j)=j
        enddo
        kflag=2
        call dsort(x,nx,n,kflag)
        call dsort(y,ny,n,kflag)
        call dsort(z,nz,n,kflag)
!     
!       itrimatch(.): master triangle opposite of a slave node, or
!       -1 if the node has a clearance but no opposite triangle
!       gapmatch(.): gap as meshed
!
        nslav=nslavnode(i+1)-nslavnode(i)
        allocate(itrimatch(nslav),gapmatch(nslav))
        itrimatch=0
        gapmatch=0.d0
!
        do j=nslavnode(i)+1,nslavnode(i+1)
          node=islavnode(j)
!     
          do k=1,3
            p(k)=co(k,node)
c     p(k)=co(k,node)+vold(k,node)
          enddo
!     
!     determining the kneigh neighboring master contact
!     triangle centers of gravity
!     
          call near3d(xo,yo,zo,x,y,z,nx,ny,nz,p(1),p(2),p(3),
     &         n,neigh,kneigh)
!     
          isol=0
          iborder=0
!     
          itriold=0
          itri=neigh(1)+itietri(1,i)-1
          ntriangle=0
          ntriangle_=100
!     
          loop1: do
            do l=1,3
              ll=4*l-3
              dist=straight(ll,itri)*p(1)+
     &             straight(ll+1,itri)*p(2)+
     &             straight(ll+2,itri)*p(3)+
     &             straight(ll+3,itri)
              if(dist.gt.1.d-6) then
                itrinew=imastop(l,itri)
                if(itrinew.eq.0) then
c     write(*,*) '**border reached'
!     
!     a user-defined clearance also applies to slave nodes just
!     outside the master surface, e.g. at a curved edge with a
!     different mesh: the plane of the edge triangle is used if the
!     node is not further away than half the distance from the
!     center of that triangle to its edge
!     
                  if((iclear.eq.1).or.(itab.gt.0)) then
                    if(dist.le.-0.5d0*
     &                   (straight(ll,itri)*cg(1,itri)+
     &                   straight(ll+1,itri)*cg(2,itri)+
     &                   straight(ll+2,itri)*cg(3,itri)+
     &                   straight(ll+3,itri))) iborder=itri
                  endif
                  exit loop1
                elseif(itrinew.eq.itriold) then
c     write(*,*) '**solution in between triangles'
                  isol=itri
                  exit loop1
                else
                  call nident(itriangle,itrinew,ntriangle,id)
                  if(id.gt.0) then
                    if(itriangle(id).eq.itrinew) then
c     write(*,*) '**circular path; no solution'
                      exit loop1
                    endif
                  endif
                  ntriangle=ntriangle+1
                  if(ntriangle.gt.ntriangle_) then
c     write(*,*) '**too many iterations'
                    exit loop1
                  endif
                  do k=ntriangle,id+2,-1
                    itriangle(k)=itriangle(k-1)
                  enddo
                  itriangle(id+1)=itrinew
                  itriold=itri
                  itri=itrinew
                  cycle loop1
                endif
              elseif(l.eq.3) then
c     write(*,*) '**regular solution'
                isol=itri
                exit loop1
              endif
            enddo
          enddo loop1
!     
!     calculating the distance
!     
          if(isol.ne.0) then
            dist=straight(13,itri)*p(1)+
     &           straight(14,itri)*p(2)+
     &           straight(15,itri)*p(3)+
     &           straight(16,itri)
            itrimatch(j-nslavnode(i))=itri
            gapmatch(j-nslavnode(i))=dist
!     
!     check for an adjust parameter (only in the first
!     increment of the first step)
!     
            if(istep.eq.1) then
              if(iset.ne.0) then
!     
!     check whether node belongs to the adjust node
!     set
!     
                call nident(ialset(istartset(iset)),node,
     &               iendset(iset)-istartset(iset)+1,id)
                if(id.gt.0) then
                  if(ialset(istartset(iset)+id-1).eq.node) then
                    do k=1,3
                      co(k,node)=co(k,node)-
     &                     dist*straight(12+k,itri)
                    enddo
                    dist=0.d0
                  endif
                endif
              elseif(dabs(tietol(1,i)).ge.2.d0) then
!     
!     adjust parameter
!     
                adjust=dabs(tietol(1,i))-2.d0
                
                if(dist.le.adjust) then
                  do k=1,3
                    co(k,node)=co(k,node)-
     &                   dist*straight(12+k,itri)
                  enddo
                  dist=0.d0
                endif
              endif
            endif
          endif
!     
!     clearance in each slave node: table, else the value for the
!     contact pair, else as meshed
!     
          ihave=iclear
          clearnode=clear
          if(itab.gt.0) then
            call clearancetable_get(key,node,clearnode,ifound)
            if(ifound.eq.1) then
              ihave=1
            endif
          endif
          if(ihave.eq.1) then
            if(isol.eq.0) then
              itri=iborder
              if(itri.ne.0) dist=straight(13,itri)*p(1)+
     &             straight(14,itri)*p(2)+
     &             straight(15,itri)*p(3)+
     &             straight(16,itri)
              if(itri.ne.0) then
                itrimatch(j-nslavnode(i))=itri
                gapmatch(j-nslavnode(i))=dist
              else
                itrimatch(j-nslavnode(i))=-1
              endif
            endif
            if(itri.ne.0) then
              if(ioffset.eq.1) dist=0.d0
              do k=1,3
                clearslavnode(k,j)=(clearnode-dist)*
     &               straight(12+k,itri)
              enddo
            endif
          endif
        enddo
!     
!     slave nodes with a clearance but without opposite master
!     face: they may get in contact later on, if the parts slide.
!     The normal direction and the gap as meshed are taken from the
!     closest slave node which has an opposite master face. With
!     OFFSET the gap as meshed is not needed: if no slave node has
!     an opposite master face the normal of the master triangle with
!     the closest center is used.
!     
        nestimated=0
        if(any(itrimatch.eq.-1)) then
          nmatch=count(itrimatch.gt.0)
          allocate(jmatch(nmatch),xos(nmatch),yos(nmatch),zos(nmatch),
     &         xs(nmatch),ys(nmatch),zs(nmatch),nxs(nmatch),
     &         nys(nmatch),nzs(nmatch))
          nmatch=0
          do jj=1,nslav
            if(itrimatch(jj).le.0) cycle
            nmatch=nmatch+1
            node=islavnode(nslavnode(i)+jj)
            jmatch(nmatch)=jj
            xos(nmatch)=co(1,node)
            yos(nmatch)=co(2,node)
            zos(nmatch)=co(3,node)
            xs(nmatch)=xos(nmatch)
            ys(nmatch)=yos(nmatch)
            zs(nmatch)=zos(nmatch)
            nxs(nmatch)=nmatch
            nys(nmatch)=nmatch
            nzs(nmatch)=nmatch
          enddo
          if(nmatch.gt.0) then
            kflag=2
            call dsort(xs,nxs,nmatch,kflag)
            call dsort(ys,nys,nmatch,kflag)
            call dsort(zs,nzs,nmatch,kflag)
          endif
!     
          do jj=1,nslav
            if(itrimatch(jj).ne.-1) cycle
            j=nslavnode(i)+jj
            node=islavnode(j)
            dist=0.d0
            if(nmatch.gt.0) then
              kneigh=1
              call near3d(xos,yos,zos,xs,ys,zs,nxs,nys,nzs,
     &             co(1,node),co(2,node),co(3,node),nmatch,neigh,
     &             kneigh)
              jn=jmatch(neigh(1))
              itri=itrimatch(jn)
              if(ioffset.eq.0) then
                dist=gapmatch(jn)
                nestimated=nestimated+1
              endif
            elseif((ioffset.eq.1).and.(n.gt.0)) then
              kneigh=1
              call near3d(xo,yo,zo,x,y,z,nx,ny,nz,co(1,node),
     &             co(2,node),co(3,node),n,neigh,kneigh)
              itri=neigh(1)+itietri(1,i)-1
            else
              nomaster=nomaster+1
              cycle
            endif
            clearnode=clear
            if(itab.gt.0) then
              call clearancetable_get(key,node,clearnode,ifound)
              if(ifound.eq.0) clearnode=clear
            endif
            do k=1,3
              clearslavnode(k,j)=(clearnode-dist)*straight(12+k,itri)
            enddo
          enddo
          deallocate(jmatch,xos,yos,zos,xs,ys,zs,nxs,nys,nzs)
        endif
        deallocate(itrimatch,gapmatch)
!     
        if(nestimated.gt.0) then
          write(*,*) '*INFO in adjustcontactnodes: ',nestimated
          write(*,*) '      slave nodes with a *CLEARANCE value have no'
          write(*,*) '      opposite master face; the gap as meshed is'
          write(*,*) '      taken from the closest slave node which has'
          write(*,*) '      one'
        endif
        if(nomaster.gt.0) then
          write(*,*) '*WARNING in adjustcontactnodes: ',nomaster
          write(*,*) '         slave nodes with a *CLEARANCE value: no'
          write(*,*) '         node of the slave surface has an'
          write(*,*) '         opposite master face; the clearance is'
          write(*,*) '         left as meshed'
        endif
!     
!     loop over all slave faces
!     
        if(itab.gt.0) then
          call clearancetable_unused(key,nunused)
          if(nunused.gt.0) then
            write(*,*) '*WARNING in adjustcontactnodes: ',nunused
            write(*,*) '         nodes with a *CLEARANCE value do not'
            write(*,*) '         belong to the slave surface'
          endif
        endif
        if((iclear.eq.1).or.(itab.gt.0).or.(level.eq.1)) then
          do jj=itiefac(1,i), itiefac(2,i)
            ifaces=islavsurf(1,jj)
            nelems=int(ifaces/10)
            jfaces=ifaces - nelems*10            
!     
            if(lakon(nelems)(4:5).eq.'8R') then
              nopes=4
              nope=8
            elseif(lakon(nelems)(4:4).eq.'8') then
              nopes=4
              nope=8
            elseif(lakon(nelems)(4:6).eq.'20R') then
              nopes=8
              nope=20
            elseif(lakon(nelems)(4:5).eq.'20') then
              nopes=8
              nope=20
            elseif(lakon(nelems)(4:5).eq.'10') then
              nopes=6
              nope=10
            elseif(lakon(nelems)(4:4).eq.'4') then
              nopes=3
              nope=4
!     
!     treatment of wedge faces
!     
            elseif(lakon(nelems)(4:4).eq.'6') then
              nope=6
              if(jfaces.le.2) then
                nopes=3
              else
                nopes=4
              endif
            elseif(lakon(nelems)(4:5).eq.'15') then
              nope=15
              if(jfaces.le.2) then
                nopes=6
              else
                nopes=8
              endif
            endif
!     
!     actual position of the nodes belonging to the
!     slave surface
!     
            istart=nslavnode(i)+1
            ilength=nslavnode(i+1)-nslavnode(i)
!     
            do m=1,nopes
              if((nope.eq.20).or.(nope.eq.8))then
                node=kon(ipkon(nelems)+ifaceq(m,jfaces))
              elseif((nope.eq.10).or.(nope.eq.4).or.(nope.eq.14)) 
     &               then
                node=kon(ipkon(nelems)+ifacet(m,jfaces))
              elseif(nope.eq.15) then
                node=kon(ipkon(nelems)+ifacew2(m,jfaces))
              else
                node=kon(ipkon(nelems)+ifacew1(m,jfaces))
              endif
              call nident(islavnode(istart),node,ilength,id)
              do k=1,3
                clearini(k,m,jj)=
     &               clearslavnode(k,nslavnode(i)+id)
              enddo
            enddo
          enddo
        endif
!     
!     transfer the clearance from the slave nodes in islavnode
!     to the nodes per slave face in islavsurf
!     
      enddo
!     
      return
      end
      
