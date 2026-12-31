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
      subroutine elvtus(inpc,textpart,set,nset,jout,nmethod,istep,
     &     istat,n,iline,ipol,inl,ipoinp,inp,itpamp,ipoinpc,ier,
     &     mortar)
!
!     reading the *EL VTU cards in the input deck: element results of
!     shells and solids in .vtu files, not averaged at the nodes; solids
!     also with the nodal means
!
!     *EL VTU,ELSET=..,FREQUENCY=..
!     S,SBEAM,E,UR,URMAX,CSTR,CDIS,PART
!
!     labels: 1=S, 2=E, 4=UR, 8=URMAX, 16=SBEAM, 32=CSTR,
!     64=CDIS, 128=PART, added up
!
      implicit none
!
      character*1 inpc(*)
      character*81 set(*),elset
      character*132 textpart(16)
!
      integer nset,jout(2),joutl,nmethod,istep,istat,n,iline,ipol,inl,
     &     ipoinp(2,*),inp(3,*),itpamp,ipoinpc(0:*),ier,i,ii,key,ipos,
     &     labels,mortar
!
      if(istep.lt.1) then
        write(*,*) '*ERROR reading *EL VTU: *EL VTU should only be'
        write(*,*) '       used within a *STEP definition'
        ier=1
        return
      endif
!
      if((nmethod.lt.1).or.(nmethod.gt.4)) then
        write(*,*) '*WARNING reading *EL VTU: only available for'
        write(*,*) '         static, frequency, buckling and dynamic'
        write(*,*) '         steps, and to be placed after the'
        write(*,*) '         procedure card'
        write(*,*)
      endif
!
      elset=' '
      do ii=2,n
        if(textpart(ii)(1:6).eq.'ELSET=') then
          elset(1:80)=textpart(ii)(7:86)
          elset(81:81)=' '
          ipos=index(elset,' ')
          elset(ipos:ipos)='E'
          do i=1,nset
            if(set(i).eq.elset) exit
          enddo
          if(i.gt.nset) then
            elset(ipos:ipos)=' '
            write(*,*) '*ERROR reading *EL VTU: element set ',
     &           elset(1:ipos)
            write(*,*) '       has not yet been defined.'
            call inputerror(inpc,ipoinpc,iline,"*EL VTU%",ier)
            return
          endif
        elseif(textpart(ii)(1:10).eq.'FREQUENCY=') then
          read(textpart(ii)(11:20),'(i10)',iostat=istat) joutl
          if((istat.gt.0).or.(joutl.lt.0)) then
            call inputerror(inpc,ipoinpc,iline,"*EL VTU%",ier)
            return
          endif
          if(joutl.eq.0) then
            do
              call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &             ipoinp,inp,ipoinpc)
              if((key.eq.1).or.(istat.lt.0)) return
            enddo
          endif
          jout(1)=joutl
          itpamp=0
        else
          write(*,*)
     &         '*WARNING reading *EL VTU: parameter not recognized:'
          write(*,*) '         ',
     &         textpart(ii)(1:index(textpart(ii),' ')-1)
          call inputwarning(inpc,ipoinpc,iline,"*EL VTU%")
        endif
      enddo
!
      labels=0
      do
        call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &       ipoinp,inp,ipoinpc)
        if((key.eq.1).or.(istat.lt.0)) exit
        do ii=1,n
          if(textpart(ii)(1:4).eq.'S   ') then
            labels=ior(labels,1)
          elseif(textpart(ii)(1:5).eq.'SBEAM') then
            labels=ior(labels,16)
          elseif(textpart(ii)(1:4).eq.'E   ') then
            labels=ior(labels,2)
          elseif(textpart(ii)(1:6).eq.'URMAX ') then
            labels=ior(labels,8)
          elseif(textpart(ii)(1:3).eq.'UR ') then
            labels=ior(labels,4)
          elseif(textpart(ii)(1:5).eq.'CSTR ') then
            labels=ior(labels,32)
          elseif(textpart(ii)(1:5).eq.'CDIS ') then
            labels=ior(labels,64)
          elseif(textpart(ii)(1:5).eq.'PART ') then
            labels=ior(labels,128)
          elseif(textpart(ii)(1:1).ne.' ') then
            write(*,*) '*WARNING reading *EL VTU: label not recognized:'
            write(*,*) '         ',textpart(ii)(1:20)
            write(*,*) '         available: S, SBEAM, E, UR, URMAX,'
            write(*,*) '         CSTR, CDIS, PART'
            call inputwarning(inpc,ipoinpc,iline,"*EL VTU%")
          endif
        enddo
      enddo
!
!     the other results are written nevertheless
!
      if((iand(labels,96).ne.0).and.(mortar.lt.0)) then
        write(*,*) '*WARNING reading *EL VTU: no contact arrays for'
        write(*,*) '         CSTR and CDIS: there is no *CONTACT PAIR'
        write(*,*) '         or it is of TYPE=MASSLESS'
        write(*,*)
      endif
!
      if(labels.gt.0) call elvtu_request(elset,istep,labels)
!
      return
      end
