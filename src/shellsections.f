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
      subroutine shellsections(inpc,textpart,set,istartset,iendset,
     &     ialset,nset,ielmat,ielform,matname,nmat,ielorien,orname,
     &     norien,
     &     thicke,kon,ipkon,offset,irstrt,istep,istat,n,iline,ipol,
     &     inl,ipoinp,inp,lakon,iaxial,ipoinpc,mi,icomposite,nelcon,
     &     ielprop,nprop,nprop_,prop,ier)
!     
!     reading the input deck: *SHELL SECTION
!     
      implicit none
!     
      logical nodalthickness,composite,mitcfallbackwarned,
     &     nativecomposite
!     
      character*1 inpc(*)
      character*8 lakon(*)
      character*80 matname(*),orname(*),material,orientation,formulation
      character*81 set(*),elset
      character*132 textpart(16)
!     
      integer mi(*),istartset(*),iendset(*),ialset(*),ielmat(mi(3),*),
     &     ielorien(mi(3),*),kon(*),ipkon(*),ielform(*),indexe,
     &     irstrt(*),nset,nmat,
     &     norien,nlayer,iset,icomposite,nelcon(2,*),ier,numnod,id,
     &     istep,istat,n,key,i,j,k,l,imaterial,iorientation,ipos,
     &     iorientation0,k1,k2,k3,
     &     iline,ipol,inl,ipoinp(2,*),inp(3,*),iaxial,ipoinpc(0:*),
     &     ielprop(*),nprop,nprop_,npropstart
!     
      real*8 thicke(mi(3),*),thickness,offset(2,*),offset1,prop(*)
      integer, allocatable, save :: mat_hash(:),orien_hash(:)
      integer, save :: mat_hash_count=-1,orien_hash_count=-1
      integer, save :: mat_hash_size=0,orien_hash_size=0
      integer hash_stat,hash_slot,hash_probe,hash_entry
      integer findname80,hashname80
!
!     Build name indexes once.  The source arrays remain in their original
!     order; the hash tables only map names back to those array positions.
!
      if(mat_hash_count.ne.nmat) then
        if(allocated(mat_hash)) deallocate(mat_hash)
        mat_hash_size=2*nmat+1
        if(mat_hash_size.lt.1) mat_hash_size=1
        allocate(mat_hash(mat_hash_size),stat=hash_stat)
        if(hash_stat.eq.0) then
          mat_hash=0
          do i=1,nmat
            hash_slot=hashname80(matname(i),mat_hash_size)
            do hash_probe=1,mat_hash_size
              hash_entry=mat_hash(hash_slot)
              if(hash_entry.eq.0) then
                mat_hash(hash_slot)=i
                exit
              elseif(matname(hash_entry).eq.matname(i)) then
                exit
              endif
              hash_slot=mod(hash_slot,mat_hash_size)+1
            enddo
          enddo
        else
          mat_hash_size=0
        endif
        mat_hash_count=nmat
      endif
!
      if(orien_hash_count.ne.norien) then
        if(allocated(orien_hash)) deallocate(orien_hash)
        orien_hash_size=2*norien+1
        if(orien_hash_size.lt.1) orien_hash_size=1
        allocate(orien_hash(orien_hash_size),stat=hash_stat)
        if(hash_stat.eq.0) then
          orien_hash=0
          do i=1,norien
            hash_slot=hashname80(orname(i),orien_hash_size)
            do hash_probe=1,orien_hash_size
              hash_entry=orien_hash(hash_slot)
              if(hash_entry.eq.0) then
                orien_hash(hash_slot)=i
                exit
              elseif(orname(hash_entry).eq.orname(i)) then
                exit
              endif
              hash_slot=mod(hash_slot,orien_hash_size)+1
            enddo
          enddo
        else
          orien_hash_size=0
        endif
        orien_hash_count=norien
      endif
!     
      if((istep.gt.0).and.(irstrt(1).ge.0)) then
        write(*,*) 
     &       '*ERROR reading *SHELL SECTION: *SHELL SECTION should'
        write(*,*) '  be placed before all step definitions'
        ier=1
        return
      endif
!     
      nodalthickness=.false.
      composite=.false.
      formulation='EXPANDED'
      offset1=0.d0
      material(1:1)=' '
      orientation(1:1)=' '
!     
      do i=2,n
        if(textpart(i)(1:9).eq.'MATERIAL=') then
          material=textpart(i)(10:89)
        elseif(textpart(i)(1:12).eq.'ORIENTATION=') then
          orientation=textpart(i)(13:92)
        elseif(textpart(i)(1:6).eq.'ELSET=') then
          elset=textpart(i)(7:86)
          elset(81:81)=' '
          ipos=index(elset,' ')
          elset(ipos:ipos)='E'
        elseif(textpart(i)(1:14).eq.'NODALTHICKNESS') then
          nodalthickness=.true.
        elseif(textpart(i)(1:7).eq.'OFFSET=') then
          read(textpart(i)(8:27),'(f20.0)',iostat=istat) offset1
          if(istat.gt.0) then
            call inputerror(inpc,ipoinpc,iline,
     &           "*SHELL SECTION%",ier)
            return
          endif
        elseif(textpart(i)(1:9).eq.'COMPOSITE') then
          composite=.true.
        elseif(textpart(i)(1:5).eq.'FORM=') then
          formulation=textpart(i)(6:85)
        else
          write(*,*) 
     &     '*WARNING reading *SHELL SECTION: parameter not recognized:'
          write(*,*) '         ',
     &         textpart(i)(1:index(textpart(i),' ')-1)
          call inputwarning(inpc,ipoinpc,iline,
     &         "*SHELL SECTION%")
        endif
      enddo
      if((formulation.ne.'EXPANDED').and.
     &   (formulation.ne.'MITC4+').and.
     &   (formulation.ne.'MITC3+').and.
     &   (formulation.ne.'MITC')) then
        write(*,*) '*ERROR reading *SHELL SECTION: unsupported'
        write(*,*) '       FORM=',formulation
        call inputerror(inpc,ipoinpc,iline,
     &       "*SHELL SECTION%",ier)
        return
      endif
!     
!     check for the existence of the material (not for composites)
!     
      if(.not.composite) then
        imaterial=0
        if(mat_hash_size.gt.0) then
          imaterial=findname80(material,matname,nmat,mat_hash,
     &        mat_hash_size)
        else
          do i=1,nmat
            if(matname(i).eq.material) then
              imaterial=i
              exit
            endif
          enddo
        endif
        if(imaterial.eq.0) then
          do i=1,nmat
            if(matname(i)(1:11).eq.'ANISO_CREEP') then
              if(matname(i)(12:20).eq.material(1:9)) then
                imaterial=i
                exit
              endif
            elseif(matname(i)(1:11).eq.'JOHNSONCOOK') then
              if(matname(i)(12:20).eq.material(1:9)) then
                imaterial=i
                exit
              endif
            endif
          enddo
        endif
        if(imaterial.eq.0) then
          write(*,*) 
     &         '*ERROR reading *SHELL SECTION: nonexistent material'
          call inputerror(inpc,ipoinpc,iline,
     &         "*SHELL SECTION%",ier)
          return
        endif
      elseif(material(1:1).ne.' ') then
        write(*,*) '*ERROR reading *SHELL SECTION: COMPOSITE and'
        write(*,*) '       MATERIAL are mutually exclusive parameters'
        ier=1
        return
      endif
!     
!     check for the existence of the orientation, if any
!     
      if(orientation(1:1).eq.' ') then
        iorientation=0
      else
        if(orien_hash_size.gt.0) then
          iorientation=findname80(orientation,orname,norien,
     &        orien_hash,orien_hash_size)
        else
          iorientation=0
          do i=1,norien
            if(orname(i).eq.orientation) then
              iorientation=i
              exit
            endif
          enddo
        endif
        if(iorientation.eq.0) then
          write(*,*)
     &         '*ERROR reading *SHELL SECTION: nonexistent orientation'
          call inputerror(inpc,ipoinpc,iline,
     &         "*SHELL SECTION%",ier)
          return
        endif
      endif
!     
!     check for the existence of the element set
!     
c      do i=1,nset
c        if(set(i).eq.elset) exit
c      enddo
      call cident81(set,elset,nset,id)
      i=nset+1
      if(id.gt.0) then
        if(elset.eq.set(id)) then
          i=id
        endif
      endif
      if(i.gt.nset) then
        elset(ipos:ipos)=' '
        write(*,*) '*ERROR reading *SHELL SECTION: element set ',elset
        write(*,*) '       has not yet been defined. '
        call inputerror(inpc,ipoinpc,iline,
     &       "*SHELL SECTION%",ier)
        return
      endif
      iset=i
      mitcfallbackwarned=.false.
      if((formulation.eq.'MITC4+').or.
     &   (formulation.eq.'MITC').or.
     &   (formulation.eq.'MITC3+')) then
      endif
      if(formulation.eq.'MITC4+') then
        do j=istartset(iset),iendset(iset)
          if(ialset(j).gt.0) then
            k=ialset(j)
            if((lakon(k)(1:2).ne.'S4').or.
     &         (lakon(k)(1:3).eq.'S4R')) then
              write(*,*) '*ERROR reading *SHELL SECTION: MITC4+'
              write(*,*) '       requires ordinary S4; element ',k
              ier=1
              return
            endif
          endif
        enddo
      endif
      npropstart=-1
      if((formulation.eq.'MITC4+').or.
     &   (formulation.eq.'MITC').or.
     &   (formulation.eq.'MITC3+')) then
        if(nprop+1.gt.nprop_) then
          write(*,*) '*ERROR reading *SHELL SECTION: increase nprop_'
          ier=1
          return
        endif
        npropstart=nprop
        prop(nprop+1)=offset1
        nprop=nprop+1
      endif
!     
c     if(.not.nodalthickness) then
      call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &     ipoinp,inp,ipoinpc)
c     endif
!     
!     assigning a thickness to the elements
!     
      if(.not.composite) then
        if(.not.nodalthickness) then
          read(textpart(1)(1:20),'(f20.0)',iostat=istat) thickness
          if(istat.gt.0) then
            write(*,*) 
     &       '*ERROR reading *SHELL SECTION: shell thickness is lacking'
            call inputerror(inpc,ipoinpc,iline,
     &           "*SHELL SECTION%",ier)
            return
          endif
          if(thickness.le.0.d0) then
            write(*,*) 
     &       '*ERROR reading *SHELL SECTION: shell thickness is zero'
            write(*,*) '       or negative'
            call inputerror(inpc,ipoinpc,iline,
     &           "*SHELL SECTION%",ier)
          endif
          if(iaxial.eq.180) thickness=thickness/iaxial
        else
!     
!     for those elements for which nodal thickness is activated
!     the thickness is set to -1.d0
!     
          thickness=-1.d0
        endif
        do j=istartset(iset),iendset(iset)
          if(ialset(j).gt.0) then
            if((lakon(ialset(j))(1:1).ne.'S').and.
     &         (lakon(ialset(j))(1:1).ne.'U')) then
              write(*,*) 
     &             '*ERROR reading *SHELL SECTION: *SHELL SECTION can'
              write(*,*) 
     &             '       only be used for shell or user elements.'
              write(*,*) '       Element ',ialset(j),
     &             ' is not a shell nor a user element.'
              ier=1
              return
            endif
            indexe=ipkon(ialset(j))
            if(lakon(ialset(j))(1:1).eq.'S') then
              read(lakon(ialset(j))(2:2),'(i1)') numnod
              do l=1,numnod
                thicke(1,indexe+l)=thickness
              enddo
              offset(1,ialset(j))=offset1
           else
              numnod=ichar(lakon(ialset(j))(8:8))
            endif
c            do l=1,numnod
c              thicke(1,indexe+l)=thickness
c            enddo
            if(formulation.eq.'MITC4+') then
              if((lakon(ialset(j))(1:2).ne.'S4').or.
     &           (lakon(ialset(j))(1:3).eq.'S4R')) then
                write(*,*) '*ERROR reading *SHELL SECTION: MITC4+'
                write(*,*) '       requires ordinary S4; element ',
     &               ialset(j)
                ier=1
                return
              endif
!             Zero selects legacy expansion; positive values select a
!             direct formulation.  Keep the formulation id for dispatch.
              ielform(ialset(j))=1
            elseif(formulation.eq.'MITC3+') then
              if(lakon(ialset(j))(1:2).ne.'S3') then
                write(*,*) '*ERROR reading *SHELL SECTION: MITC3+'
                write(*,*) '       requires ordinary S3; element ',
     &              ialset(j)
                ier=1
                return
              endif
              ielform(ialset(j))=2
            elseif(formulation.eq.'MITC') then
              if(lakon(ialset(j))(1:2).eq.'S3') then
                ielform(ialset(j))=2
              elseif(lakon(ialset(j))(1:2).eq.'S4'.and.
     &               lakon(ialset(j))(1:3).ne.'S4R') then
                ielform(ialset(j))=1
              else
                ielform(ialset(j))=0
                if(.not.mitcfallbackwarned) then
                  write(*,*) '*WARNING: FORM=MITC uses EXPANDED for'
                  write(*,*) '       unsupported shell topologies.'
                  call inputwarning(inpc,ipoinpc,iline,
     &                 "*SHELL SECTION%")
                  mitcfallbackwarned=.true.
                endif
              endif
            else
              ielform(ialset(j))=0
            endif
            if((ielform(ialset(j)).gt.0).and.(npropstart.ge.0))
     &           ielprop(ialset(j))=npropstart
            ielmat(1,ialset(j))=imaterial
            ielorien(1,ialset(j))=iorientation
c            offset(1,ialset(j))=offset1
          else
            k=ialset(j-2)
            do
              k=k-ialset(j)
              if(k.ge.ialset(j-1)) exit
              if((lakon(k)(1:1).ne.'S').and.
     &           (lakon(k)(1:1).ne.'U')) then
                write(*,*) 
     &               '*ERROR reading *SHELL SECTION: *SHELL SECTION can'
                write(*,*) 
     &               '       only be used for shell or user elements.'
                write(*,*) '       Element ',k,
     &               ' is not a shell nor a user element.'
                ier=1
                return
              endif
              indexe=ipkon(k)
              if(lakon(k)(1:1).eq.'S') then
                read(lakon(k)(2:2),'(i1)') numnod
                do l=1,numnod
                  thicke(1,indexe+l)=thickness
                enddo
                offset(1,k)=offset1
              else
                numnod=ichar(lakon(ialset(j))(8:8))
              endif
c              do l=1,numnod
c                thicke(1,indexe+l)=thickness
c              enddo
              if(formulation.eq.'MITC4+') then
                if((lakon(k)(1:2).ne.'S4').or.
     &             (lakon(k)(1:3).eq.'S4R')) then
                  write(*,*) '*ERROR reading *SHELL SECTION: MITC4+'
                  write(*,*) '       requires ordinary S4; element ',k
                  ier=1
                  return
                endif
                ielform(k)=1
              elseif(formulation.eq.'MITC3+') then
                if(lakon(k)(1:2).ne.'S3') then
                  write(*,*) '*ERROR reading *SHELL SECTION: MITC3+'
                  write(*,*) '       requires ordinary S3; element ',k
                  ier=1
                  return
                endif
                ielform(k)=2
              elseif(formulation.eq.'MITC') then
                if(lakon(k)(1:2).eq.'S3') then
                  ielform(k)=2
                elseif(lakon(k)(1:2).eq.'S4'.and.
     &                 lakon(k)(1:3).ne.'S4R') then
                  ielform(k)=1
                else
                  ielform(k)=0
                  if(.not.mitcfallbackwarned) then
                    write(*,*) '*WARNING: FORM=MITC uses EXPANDED'
                    write(*,*) '       for unsupported shell types.'
                    call inputwarning(inpc,ipoinpc,iline,
     &                   "*SHELL SECTION%")
                    mitcfallbackwarned=.true.
                  endif
                endif
              else
                ielform(k)=0
              endif
              if((ielform(k).gt.0).and.(npropstart.ge.0))
     &             ielprop(k)=npropstart
              ielmat(1,k)=imaterial
              ielorien(1,k)=iorientation
c              offset(1,k)=offset1
            enddo
          endif
        enddo
        call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &       ipoinp,inp,ipoinpc)
!     
      else
        if(nodalthickness) then
          write(*,*) '*ERROR reading shellsections: for composite'
          write(*,*) '       materials is the parameter NODAL'
          write(*,*) '       THICKNESS not allowed'
          ier=1
          return
        endif
!     
!       native S3 and S4 shells keep one element; the layers only enter its
!       section data
!
        nativecomposite=((formulation.eq.'MITC').or.
     &       (formulation.eq.'MITC3+').or.
     &       (formulation.eq.'MITC4+'))
        iorientation0=iorientation
        nlayer=0
        do
          read(textpart(1)(1:20),'(f20.0)',iostat=istat) thickness
          if(istat.gt.0) then
            write(*,*) 
     &       '*ERROR reading *SHELL SECTION: shell thickness is lacking'
            call inputerror(inpc,ipoinpc,iline,
     &           "*SHELL SECTION%",ier)
            return
          endif
          if(iaxial.eq.180) thickness=thickness/iaxial
!     
!     reading the material name
!     
          read(textpart(3)(1:80),'(a80)',iostat=istat) material
          if(istat.gt.0) then
            write(*,*) 
     &           '*ERROR reading *SHELL SECTION: no material defined'
            call inputerror(inpc,ipoinpc,iline,
     &           "*SHELL SECTION%",ier)
            return
          endif
!     
!     check for the existence of the material
!     
          imaterial=0
          if(mat_hash_size.gt.0) then
            imaterial=findname80(material,matname,nmat,mat_hash,
     &          mat_hash_size)
          else
            do i=1,nmat
              if(matname(i).eq.material) then
                imaterial=i
                exit
              endif
            enddo
          endif
          if(imaterial.eq.0) then
            do i=1,nmat
              if(matname(i)(1:11).eq.'ANISO_CREEP') then
                if(matname(i)(12:20).eq.material(1:9)) then
                  imaterial=i
                  exit
                endif
              elseif(matname(i)(1:11).eq.'JOHNSONCOOK') then
                if(matname(i)(12:20).eq.material(1:9)) then
                  imaterial=i
                  exit
                endif
              endif
            enddo
          endif
          if(imaterial.eq.0) then
            write(*,*) 
     &           '*ERROR reading *SHELL SECTION: nonexistent material'
            call inputerror(inpc,ipoinpc,iline,
     &           "*SHELL SECTION%",ier)
            return
          endif
!     
!     reading the orientation, if any
!     if no orientation is specified, the global orientation defined
!     by the ORIENTATION parameter, if any, will be used
!     
          read(textpart(4)(1:80),'(a80)',iostat=istat) orientation
!     
          if(orientation(1:1).ne.' ') then
            if(orien_hash_size.gt.0) then
              iorientation=findname80(orientation,orname,norien,
     &            orien_hash,orien_hash_size)
            else
              iorientation=0
              do i=1,norien
                if(orname(i).eq.orientation) then
                  iorientation=i
                  exit
                endif
              enddo
            endif
            if(iorientation.eq.0) then
              write(*,*)
     &         '*ERROR reading *SHELL SECTION: nonexistent orientation'
              write(*,*) '  '
              call inputerror(inpc,ipoinpc,iline,
     &             "*SHELL SECTION%",ier)
              return
            endif
          elseif(nativecomposite) then
            iorientation=iorientation0
          endif
!     
          nlayer=nlayer+1
!     
          if(nativecomposite) then
            if(thickness.le.0.d0) then
              write(*,*) '*ERROR reading *SHELL SECTION: the thickness'
              write(*,*) '       of layer ',nlayer,' is not positive'
              ier=1
              return
            endif
            do j=istartset(iset),iendset(iset)
              if(ialset(j).gt.0) then
                k1=ialset(j)
                k2=k1
                k3=1
              else
                k1=ialset(j-2)-ialset(j)
                k2=ialset(j-1)-1
                k3=-ialset(j)
              endif
              do k=k1,k2,k3
                numnod=0
                if((lakon(k)(1:2).eq.'S3').and.
     &             (formulation.ne.'MITC4+')) numnod=3
                if((lakon(k)(1:3).eq.'S4 ').and.
     &             (formulation.ne.'MITC3+')) numnod=4
                if(numnod.eq.0) then
                  write(*,*) '*ERROR reading *SHELL SECTION: COMPOSITE'
                  write(*,*) '       requires S3 elements with'
                  write(*,*) '       FORM=MITC3+, S4 elements with'
                  write(*,*) '       FORM=MITC4+, or one of both with'
                  write(*,*) '       FORM=MITC; element ',k
                  ier=1
                  return
                endif
                do l=1,numnod
                  thicke(nlayer,ipkon(k)+l)=thickness
                enddo
                ielmat(nlayer,k)=imaterial
                ielorien(nlayer,k)=iorientation
                offset(1,k)=offset1
                ielform(k)=5-numnod
                ielprop(k)=npropstart
              enddo
            enddo
            call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &           ipoinp,inp,ipoinpc)
            if((istat.lt.0).or.(key.eq.1)) return
            cycle
          endif
!     
          do j=istartset(iset),iendset(iset)
            if(ialset(j).gt.0) then
              if((lakon(ialset(j))(1:3).ne.'S8R').and.
     &             (lakon(ialset(j))(1:2).ne.'S6')) then
                write(*,*) 
     &               '*ERROR reading *SHELL SECTION: *SHELL SECTION'
                write(*,*) 
     &               '       with the option COMPOSITE can'
                write(*,*) 
     &               '       only be used for S8R or S6 shell elements.'
                write(*,*) '       Element ',ialset(j),
     &               ' is not a S8R nor a S6 shell element.'
                ier=1
                return
              endif
              indexe=ipkon(ialset(j))
              read(lakon(ialset(j))(2:2),'(i1)') numnod
              do l=1,numnod
                thicke(nlayer,indexe+l)=thickness
              enddo
              ielmat(nlayer,ialset(j))=imaterial
              ielorien(nlayer,ialset(j))=iorientation
              offset(1,ialset(j))=offset1
              if(nlayer.gt.1) lakon(ialset(j))(8:8)='C'
            else
              k=ialset(j-2)
              do
                k=k-ialset(j)
                if(k.ge.ialset(j-1)) exit
                if((lakon(k)(1:3).ne.'S8R').and.
     &               (lakon(k)(1:2).ne.'S6')) then
                  write(*,*) 
     &                 '*ERROR reading *SHELL SECTION: *SHELL SECTION'
                  write(*,*) 
     &                 '    with the option COMPOSITE can'
                  write(*,*) 
     &              '       only be used for S8R or S6 shell elements.'
                  write(*,*) '       Element ',k,
     &                 ' is not a S8R nor a S6 shell element.'
                  ier=1
                  return
                endif
                indexe=ipkon(k)
                read(lakon(k)(2:2),'(i1)') numnod
                do l=1,numnod
                  thicke(nlayer,indexe+l)=thickness
                enddo
                ielmat(nlayer,k)=imaterial
                ielorien(nlayer,k)=iorientation
                offset(1,k)=offset1
                if(nlayer.gt.1) lakon(k)(8:8)='C'
              enddo
            endif
          enddo
!     
          call getnewline(inpc,textpart,istat,n,key,iline,ipol,inl,
     &         ipoinp,inp,ipoinpc)
          if((istat.lt.0).or.(key.eq.1)) then
            if(nlayer.gt.1) icomposite=1
            return
          endif
        enddo
      endif
!     
      return
      end

      integer function hashname80(name,hashsize)
      implicit none
      character*80 name
      integer hashsize,j
      integer*8 hashvalue,hashmod

      hashvalue=0
      hashmod=int(hashsize,8)
      do j=1,80
        hashvalue=mod(131_8*hashvalue+
     &      int(ichar(name(j:j)),8),hashmod)
      enddo
      hashname80=int(hashvalue)+1
      return
      end

      integer function findname80(name,names,n,table,hashsize)
      implicit none
      character*80 name,names(*)
      integer n,table(*),hashsize,slot,probe,index
      integer hashname80

      findname80=0
      if((n.le.0).or.(hashsize.le.0)) return
      slot=hashname80(name,hashsize)
      do probe=1,hashsize
        index=table(slot)
        if(index.eq.0) return
        if(names(index).eq.name) then
          findname80=index
          return
        endif
        slot=mod(slot,hashsize)+1
      enddo
      return
      end
      
