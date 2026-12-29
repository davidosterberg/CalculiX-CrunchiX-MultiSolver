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
      subroutine mafillcorio(co,nk,kon,ipkon,lakon,ne,nodeboun,
     &  ndirboun,xboun,nboun,
     &  ipompc,nodempc,coefmpc,nmpc,nodeforc,ndirforc,xforc,
     &  nforc,nelemload,sideload,xload,nload,xbody,ipobody,nbody,cgr,
     &  ad,au,nactdof,icol,jq,irow,neq,nzl,nmethod,
     &  ikmpc,ilmpc,ikboun,ilboun,elcon,nelcon,rhcon,
     &  nrhcon,alcon,nalcon,alzero,ielmat,ielorien,norien,orab,ntmat_,
     &  t0,t1,ithermal,prestr,
     &  iprestr,vold,iperturb,sti,nzs,stx,adb,aub,iexpl,plicon,
     &  nplicon,plkcon,nplkcon,xstiff,npmat_,dtime,
     &  matname,thicke,mi,ncmat_,ttime,time,istep,iinc,ibody,ielprop,
     &  prop)
!
!     filling the damping matrix in spare matrix format (sm)
!
      implicit none
!
      character*8 lakon(*)
      character*20 sideload(*)
      character*80 matname(*)
!
      integer kon(*),nodeboun(*),ndirboun(*),ipompc(*),nodempc(3,*),
     &  nodeforc(2,*),ndirforc(*),nelemload(2,*),icol(*),jq(*),ikmpc(*),
     &  ilmpc(*),ikboun(*),ilboun(*),mi(*),nactdof(0:mi(2),*),konl(20),
     &  irow(*),nelcon(2,*),nrhcon(*),nalcon(2,*),ielmat(mi(3),*),
     &  ielorien(mi(3),*),ipkon(*),ipobody(2,*),nbody,ibody(3,*),
     &  nk,ne,nboun,nmpc,nforc,nload,neq(2),nzl,nmethod,
     &  icolumn,ithermal(*),iprestr,iperturb(*),nzs(3),i,j,k,l,m,
     &  idist,jj,ll,id,id1,id2,ist,ist1,ist2,index,jdof1,jdof2,
     &  idof1,idof2,mpc1,mpc2,index1,index2,node1,node2,ielprop(*),
     &  kk,ndpn,ndof,ius3,imat,
     &  ntmat_,indexe,nope,norien,iexpl,i0,ncmat_,istep,iinc,
     &  nplicon(0:ntmat_,*),nplkcon(0:ntmat_,*),npmat_
!
      real*8 co(3,*),xboun(*),coefmpc(*),xforc(*),xload(2,*),p1(3),
     &  p2(3),ad(*),au(*),bodyf(3),t0(*),t1(*),prestr(6,mi(1),*),
     &  vold(0:mi(2),*),s(60,60),ff(60),prop(*),dd,
     &  sti(6,mi(1),*),sm(60,60),stx(6,mi(1),*),adb(*),aub(*),
     &  elcon(0:ncmat_,ntmat_,*),rhcon(0:1,ntmat_,*),
     &  alcon(0:6,ntmat_,*),alzero(*),orab(7,*),xbody(7,*),cgr(4,*),
     &  xgmitc(4,3),xgmitc3(3,3),rho,h,cm(24,24),
     &  cm3(18,18),thicke(mi(3),*),hnmitc(4),zcg,rrot,
     &  xrmitc(4,3),xrmitc3(3,3),anmitc(3,4)
!
      real*8 plicon(0:2*npmat_,ntmat_,*),plkcon(0:2*npmat_,ntmat_,*),
     &  xstiff(27,mi(1),*)
!
      real*8 om,value,dtime,ttime,time
!
      i0=0
!
!     determining nzl
!
      nzl=0
      do i=neq(2),1,-1
         if(icol(i).gt.0) then
            nzl=i
            exit
         endif
      enddo
!
!     initializing the matrices
!
      do i=1,neq(2)
         ad(i)=0.d0
      enddo
      do i=1,nzs(2)
         au(i)=0.d0
      enddo
!
!     mechanical analysis: loop over all elements
!
      loop: do i=1,ne
!
        if(ipkon(i).lt.0) cycle
        indexe=ipkon(i)
        ius3=0
c     Bernhardi start
         if(lakon(i)(1:3).eq.'US3') then
            nope=3
            ndpn=6
            ndof=18
            ius3=1
         elseif(lakon(i)(1:2).eq.'S4') then
            nope=4
            ndpn=6
            ndof=24
            ius3=2
         elseif(lakon(i)(1:2).eq.'S3') then
            nope=3
            ndpn=6
            ndof=18
            ius3=3
        elseif(lakon(i)(1:5).eq.'C3D8I') then
           nope=11
           ndpn=3
           ndof=3*nope
        elseif(lakon(i)(4:4).eq.'2') then
c     Bernhardi end
           nope=20
           ndpn=3
           ndof=3*nope
        elseif(lakon(i)(4:4).eq.'8') then
           nope=8
           ndpn=3
           ndof=3*nope
        elseif(lakon(i)(4:5).eq.'10') then
           nope=10
           ndpn=3
           ndof=3*nope
        elseif(lakon(i)(4:4).eq.'4') then
           nope=4
           ndpn=3
           ndof=3*nope
        elseif(lakon(i)(4:5).eq.'15') then
           nope=15
           ndpn=3
           ndof=3*nope
        elseif(lakon(i)(4:4).eq.'6') then
           nope=6
           ndpn=3
           ndof=3*nope
        else
           cycle
        endif
!
        do j=1,nope
          konl(j)=kon(indexe+j) 
        enddo
!
        om=0.d0
!
        index=i
        do
           j=ipobody(1,index)
           if(j.eq.0) exit
           if(ibody(1,j).eq.4) then
              om=xbody(1,j)
              p1(1)=xbody(2,j)
              p1(2)=xbody(3,j)
              p1(3)=xbody(4,j)
              p2(1)=xbody(5,j)
              p2(2)=xbody(6,j)
              p2(3)=xbody(7,j)
              exit
           endif
           index=ipobody(2,index)
           if(index.eq.0) cycle loop
        enddo
!     
          if(ius3.eq.1) then
             imat=ielmat(1,i)
             call us3_corio(co,konl,p2,om,
     &           rhcon(1,1,imat),prop(ielprop(i)+1),s)
           elseif(ius3.eq.2) then
             imat=ielmat(1,i)
             do j=1,4
                xgmitc(j,:)=co(:,konl(j))
             enddo
             call mitc_section_mass(rhcon,ntmat_,mi,ielmat(1,i),
     &            thicke(1,ipkon(i)+1),4,hnmitc,rho,zcg,rrot)
             h=0.25d0*sum(hnmitc(1:4))
             xrmitc=xgmitc
             call mitc_midsurface(4,i,xrmitc,hnmitc,
     &            prop(ielprop(i)+1),xgmitc,anmitc)
             do j=1,4
               anmitc(:,j)=(zcg-prop(ielprop(i)+1))*hnmitc(j)*
     &              anmitc(:,j)
             enddo
             cm=0.d0
             call mitc4p_coriolis(xgmitc,rho,h,om,p2,0.d0,cm)
             call mitc_arm_transform(4,anmitc,cm)
              s=0.d0
              s(1:24,1:24)=cm
           elseif(ius3.eq.3) then
              imat=ielmat(1,i)
              do j=1,3
                 xgmitc3(j,:)=co(:,konl(j))
              enddo
              call mitc_section_mass(rhcon,ntmat_,mi,ielmat(1,i),
     &             thicke(1,ipkon(i)+1),3,hnmitc,rho,zcg,rrot)
              h=sum(hnmitc(1:3))/3.d0
              xrmitc3=xgmitc3
              call mitc_midsurface(3,i,xrmitc3,hnmitc,
     &             prop(ielprop(i)+1),xgmitc3,anmitc)
              do j=1,3
                anmitc(:,j)=(zcg-prop(ielprop(i)+1))*hnmitc(j)*
     &               anmitc(:,j)
              enddo
              cm3=0.d0
              call mitc3p_coriolis(xgmitc3,rho,h,om,p2,0.d0,cm3)
              call mitc_arm_transform(3,anmitc,cm3)
              s=0.d0
              s(1:18,1:18)=cm3
           else
         call e_corio(co,nk,konl,lakon(i),p1,p2,om,bodyf,nbody,s,sm,
     &          ff,i,elcon,nelcon,rhcon,nrhcon,alcon,nalcon,
     &          alzero,ielmat,ielorien,norien,orab,ntmat_,
     &          t0,t1,ithermal,vold,iperturb,
     &          nelemload,sideload,xload,nload,idist,sti,stx,
     &          iexpl,plicon,nplicon,plkcon,nplkcon,xstiff,npmat_,
     &          dtime,matname,mi(1),ncmat_,ttime,time,istep,iinc,
     &          nmethod,ielprop,prop)
         endif
!
         do jj=1,ndof
!
           j=(jj-1)/ndpn+1
           k=jj-ndpn*(j-1)
!
          node1=kon(indexe+j)
          jdof1=nactdof(k,node1)
!
           do ll=jj,ndof
!
             l=(ll-1)/ndpn+1
             m=ll-ndpn*(l-1)
!
            node2=kon(indexe+l)
            jdof2=nactdof(m,node2)
!
!           check whether one of the DOF belongs to a SPC or MPC
!
            if((jdof1.gt.0).and.(jdof2.gt.0)) then
               call add_sm_st_corio(au,ad,jq,irow,jdof1,jdof2,
     &              s(jj,ll),jj,ll)
            elseif((jdof1.gt.0).or.(jdof2.gt.0)) then
!
!              idof1: genuine DOF
!              idof2: nominal DOF of the SPC/MPC
!
               if(jdof1.le.0) then
                  idof1=jdof2
c                  idof2=(node1-1)*8+k
                  idof2=jdof1
               else
                  idof1=jdof1
c                  idof2=(node2-1)*8+m
                  idof2=jdof2
               endif
               if(nmpc.gt.0) then
c                  call nident(ikmpc,idof2,nmpc,id)
c                  if((id.gt.0).and.(ikmpc(id).eq.idof2)) then
                  if(idof2.ne.2*(idof2/2)) then
!
!                    regular DOF / MPC
!
c                     id=ilmpc(id)
                     id=(-idof2+1)/2
                     ist=ipompc(id)
                     index=nodempc(3,ist)
                     if(index.eq.0) cycle
                     do
                        idof2=nactdof(nodempc(2,index),nodempc(1,index))
                        value=-coefmpc(index)*s(jj,ll)/coefmpc(ist)
                        if(idof1.eq.idof2) value=2.d0*value
                        if(idof2.gt.0) then
                           call add_sm_st_corio(au,ad,jq,irow,idof1,
     &                          idof2,value,i0,i0)
                        endif
                        index=nodempc(3,index)
                        if(index.eq.0) exit
                     enddo
                     cycle
                  endif
               endif
            else
c               idof1=(node1-1)*8+k
c               idof2=(node2-1)*8+m
               idof1=jdof1
               idof2=jdof2
               mpc1=0
               mpc2=0
               if(nmpc.gt.0) then
c                  call nident(ikmpc,idof1,nmpc,id1)
c                  if((id1.gt.0).and.(ikmpc(id1).eq.idof1)) mpc1=1
c                  call nident(ikmpc,idof2,nmpc,id2)
c                  if((id2.gt.0).and.(ikmpc(id2).eq.idof2)) mpc2=1
                  if(idof1.ne.2*(idof1/2)) mpc1=1
                  if(idof2.ne.2*(idof2/2)) mpc2=1
               endif
               if((mpc1.eq.1).and.(mpc2.eq.1)) then
c                  id1=ilmpc(id1)
c                  id2=ilmpc(id2)
                  id1=(-idof1+1)/2
                  id2=(-idof2+1)/2
                  if(id1.eq.id2) then
!
!                    MPC id1 / MPC id1
!
                     ist=ipompc(id1)
                     index1=nodempc(3,ist)
                     if(index1.eq.0) cycle
                     do
                        idof1=nactdof(nodempc(2,index1),
     &                                nodempc(1,index1))
                        index2=index1
                        do
                           idof2=nactdof(nodempc(2,index2),
     &                                   nodempc(1,index2))
                           value=coefmpc(index1)*coefmpc(index2)*
     &                          s(jj,ll)/coefmpc(ist)/coefmpc(ist)
                           if((idof1.gt.0).and.(idof2.gt.0)) then
                                 call add_sm_st_corio(au,ad,jq,irow,
     &                             idof1,idof2,value,i0,i0)
                           endif
!
                           index2=nodempc(3,index2)
                           if(index2.eq.0) exit
                        enddo
                        index1=nodempc(3,index1)
                        if(index1.eq.0) exit
                     enddo
                   else
!
!                    MPC id1 / MPC id2
!
                     ist1=ipompc(id1)
                     index1=nodempc(3,ist1)
                     if(index1.eq.0) cycle
                     do
                        idof1=nactdof(nodempc(2,index1),
     &                                nodempc(1,index1))
                        ist2=ipompc(id2)
                        index2=nodempc(3,ist2)
                        if(index2.eq.0) then
                           index1=nodempc(3,index1)
                           if(index1.eq.0) then
                              exit
                           else
                              cycle
                           endif
                        endif
                        do
                           idof2=nactdof(nodempc(2,index2),
     &                                   nodempc(1,index2))
                           value=coefmpc(index1)*coefmpc(index2)*
     &                          s(jj,ll)/coefmpc(ist1)/coefmpc(ist2)
                           if(idof1.eq.idof2) value=2.d0*value
                           if((idof1.gt.0).and.(idof2.gt.0)) then
                              call add_sm_st_corio(au,ad,jq,irow,
     &                             idof1,idof2,value,i0,i0)
                           endif
!
                           index2=nodempc(3,index2)
                           if(index2.eq.0) exit
                        enddo
                        index1=nodempc(3,index1)
                        if(index1.eq.0) exit
                     enddo
                  endif
               endif
            endif
          enddo
!
        enddo
      enddo loop
!
      return
      end
