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
      subroutine nlgeomstep(task,iperturb)
!     
!     The selection of NLGEOM remains active in all subsequent static
!     steps. Linear procedures such as *FREQUENCY and *BUCKLE reset
!     iperturb: the selection is kept here.
!     
!     task='START': start of the first step: nothing is selected
!     task='STORE': *STEP card: store an active selection
!     task='CLEAR': NLGEOM=NO
!     task='APPLY': static or dynamic procedure: reactivate NLGEOM,
!                   unless this is a perturbation step
!     
      implicit none
!     
      character*5 task
!     
      integer iperturb(*),iperturbsav
!     
      save iperturbsav
!     
      data iperturbsav /0/
!     
      if((task.eq.'START').or.(task.eq.'CLEAR')) then
        iperturbsav=0
      elseif(task.eq.'STORE') then
        if((iperturb(1).ge.2).and.(iperturb(2).eq.1)) then
          iperturbsav=iperturb(1)
        endif
      elseif(task.eq.'APPLY') then
        if((iperturbsav.ge.2).and.(iperturb(1).ne.1)) then
          if(iperturb(1).lt.2) iperturb(1)=iperturbsav
          iperturb(2)=1
        endif
      endif
!     
      return
      end
