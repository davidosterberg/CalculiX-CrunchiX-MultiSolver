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
      subroutine clearances(inpc,textpart,tieset,istat,n,iline,
     &           ipol,inl,ipoinp,inp,ntie,ipoinpc,istep,tietol,irstrt,
     &           ier,set,istartset,iendset,ialset,nset,nk,mortar)
!
!     reading the input deck: *CLEARANCE
!
      implicit none
!
      logical contactpair,tabular,valuegiven,reset,
     &  offset
!
      character*1 inpc(*)
      character*81 tieset(3,*),set(*),noset
      character*132 textpart(16),master,slave
!
      integer istat,n,i,j,key,ipos,iline,ipol,inl,ipoinp(2,*),irstrt(*),
     &  inp(3,*),ntie,ipoinpc(0:*),iposslave,iposmaster,itie,istep,
     &  ier,istartset(*),iendset(*),ialset(*),nset,nk,mortar,id,iset,
     &  k,node,imode,ikey,ivalue,
     &  ioffset,ichanged
!
      real*8 tietol(4,*),value
!
      contactpair=.false.
      tabular=.false.
      valuegiven=.false.
      reset=.false.
      offset=.false.
      imode=-1
      master=' '
      slave=' '
!
      do i=2,n
         if(textpart(i)(1:7).eq.'MASTER=') then
            iposmaster=index(textpart(i),' ')
            master(1:iposmaster-8)=textpart(i)(8:iposmaster-1)
            do j=iposmaster-7,132
               master(j:j)=' '
            enddo
         elseif(textpart(i)(1:6).eq.'SLAVE=') then
            iposslave=index(textpart(i),' ')
            slave(1:iposslave-7)=textpart(i)(7:iposslave-1)
            do j=iposslave-6,132
               slave(j:j)=' '
            enddo
         elseif(textpart(i)(1:6).eq.'VALUE=') then
            read(textpart(i)(7:26),'(f20.0)',iostat=istat) value
            if(istat.gt.0) then
               call inputerror(inpc,ipoinpc,iline,
     &              "*CLEARANCE%",ier)
               return
            endif
            valuegiven=.true.
         elseif(textpart(i)(1:7).eq.'TABULAR') then
            tabular=.true.
         elseif(textpart(i)(1:7).eq.'OFFSET=') then
            read(textpart(i)(8:27),'(f20.0)',iostat=istat) value
            if(istat.gt.0) then
               call inputerror(inpc,ipoinpc,iline,
     &              "*CLEARANCE%",ier)
               return
            endif
            offset=.true.
         elseif(textpart(i)(1:6).eq.'OFFSET') then
            value=0.d0
            offset=.true.
         elseif(textpart(i)(1:5).eq.'RESET') then
            reset=.true.
         elseif(textpart(i)(1:11).eq.'TRANSITION=') then
            if(textpart(i)(12:15).eq.'RAMP') then
               imode=0
            elseif(textpart(i)(12:15).eq.'STEP') then
               imode=1
            else
               write(*,*) '*ERROR reading *CLEARANCE: TRANSITION must'
               write(*,*) '       be RAMP or STEP'
               call inputerror(inpc,ipoinpc,iline,
     &              "*CLEARANCE%",ier)
               return
            endif
         else
            write(*,*) 
     &       '*WARNING reading *CLEARANCE: parameter not recognized:'
            write(*,*) '         ',
     &                 textpart(i)(1:index(textpart(i),' ')-1)
            call inputwarning(inpc,ipoinpc,iline,
     &"*CLEARANCE%")
         endif
      enddo
!
!     selecting the appropriate action
!
      iposslave=index(slave(1:80),' ')
      iposmaster=index(master(1:80),' ')
      do i=1,ntie
         if((tieset(1,i)(81:81).ne.'C').and.
     &      (tieset(1,i)(81:81).ne.'-')) cycle
         ipos=index(tieset(2,i),' ')-1
         if(ipos.ne.iposslave) cycle
         if(tieset(2,i)(1:ipos-1).ne.slave(1:ipos-1)) cycle
         ipos=index(tieset(3,i),' ')-1
         if(ipos.ne.iposmaster) cycle
         if(tieset(3,i)(1:ipos-1).ne.master(1:ipos-1)) cycle
         itie=i
         exit
      enddo
!
      if(i.gt.ntie) then
         write(*,*) '*ERROR reading *CLEARANCE: no such contact pair'
         call inputerror(inpc,ipoinpc,iline,
     &        "*CLEARANCE%",ier)
         return
      endif
!
      if((reset.and.(valuegiven.or.offset.or.tabular)).or.
     &     (valuegiven.and.offset).or.
     &     (.not.(reset.or.valuegiven.or.offset.or.tabular))) then
         write(*,*) '*ERROR reading *CLEARANCE: one of VALUE, OFFSET,'
         write(*,*) '       TABULAR or RESET is required; VALUE,'
         write(*,*) '       OFFSET and RESET exclude each other'
         call inputerror(inpc,ipoinpc,iline,
     &        "*CLEARANCE%",ier)
         return
      endif
      if((tabular.or.offset).and.(mortar.ne.1)) then
         write(*,*) '*ERROR reading *CLEARANCE: TABULAR and OFFSET need'
         write(*,*) '       a contact pair of TYPE=SURFACE TO SURFACE'
         call inputerror(inpc,ipoinpc,iline,
     &        "*CLEARANCE%",ier)
         return
      endif
      ioffset=0
      if(offset) ioffset=1
      if(istep.eq.0) then
!
!        clearance from the start of the calculation
!
         if(reset) then
            write(*,*) '*ERROR reading *CLEARANCE: RESET is only'
            write(*,*) '       allowed within a step'
            call inputerror(inpc,ipoinpc,iline,
     &           "*CLEARANCE%",ier)
            return
         endif
         if(imode.ge.0) then
            write(*,*) '*WARNING reading *CLEARANCE: TRANSITION has no'
            write(*,*) '         effect before the first step'
            call inputwarning(inpc,ipoinpc,iline,
     &           "*CLEARANCE%")
         endif
         ikey=itie
         call clearanceoffset_set(ikey,ioffset,value,ichanged)
         if(ichanged.eq.1) tietol(3,itie)=1.2357111317d0
         if(valuegiven) tietol(3,itie)=value
      else
!
!        new clearance in this step
!
         if(mortar.ne.1) then
            write(*,*) '*ERROR reading *CLEARANCE: within a step it'
            write(*,*) '       needs a contact pair of'
            write(*,*) '       TYPE=SURFACE TO SURFACE'
            call inputerror(inpc,ipoinpc,iline,
     &           "*CLEARANCE%",ier)
            return
         endif
         ivalue=0
         if(valuegiven) ivalue=1
         if(reset) ivalue=-2
         call clearancedef_set(itie,ntie,istep,ivalue,value,imode)
         ikey=itie+ntie
         call clearanceoffset_set(ikey,ioffset,value,ichanged)
         if((ichanged.eq.1).and.(.not.valuegiven)) then
            ivalue=-1
            call clearancedef_set(itie,ntie,istep,ivalue,value,imode)
         endif
      endif
!
      call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &     ipoinp,inp,ipoinpc)
      if(.not.tabular) return
!
!     clearance per slave node: node or node set, value
!
      do
         if((istat.lt.0).or.(key.eq.1)) return
         read(textpart(2)(1:20),'(f20.0)',iostat=istat) value
         if((istat.gt.0).or.(n.lt.2)) then
            call inputerror(inpc,ipoinpc,iline,
     &           "*CLEARANCE%",ier)
            return
         endif
         read(textpart(1)(1:10),'(i10)',iostat=istat) node
         if(istat.eq.0) then
            if((node.gt.nk).or.(node.le.0)) then
               write(*,*) '*ERROR reading *CLEARANCE: node ',node
               write(*,*) '       is not defined'
               call inputerror(inpc,ipoinpc,iline,
     &              "*CLEARANCE%",ier)
               return
            endif
            call clearancetable_add(ikey,node,value)
         else
            noset=' '
            noset(1:80)=textpart(1)(1:80)
            ipos=index(noset,' ')
            noset(ipos:ipos)='N'
            call cident81(set,noset,nset,id)
            iset=nset+1
            if(id.gt.0) then
               if(noset.eq.set(id)) iset=id
            endif
            if(iset.gt.nset) then
               noset(ipos:ipos)=' '
               write(*,*) '*ERROR reading *CLEARANCE: node set ',noset
               write(*,*) '       has not yet been defined. '
               call inputerror(inpc,ipoinpc,iline,
     &              "*CLEARANCE%",ier)
               return
            endif
            do j=istartset(iset),iendset(iset)
               if(ialset(j).gt.0) then
                  call clearancetable_add(ikey,ialset(j),value)
               else
                  k=ialset(j-2)
                  do
                     k=k-ialset(j)
                     if(k.ge.ialset(j-1)) exit
                     call clearancetable_add(ikey,k,value)
                  enddo
               endif
            enddo
         endif
         call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &        ipoinp,inp,ipoinpc)
      enddo
!
      return
      end



