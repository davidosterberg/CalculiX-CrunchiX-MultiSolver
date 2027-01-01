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
!     a linear procedure (*FREQUENCY, *BUCKLE...) resets iperturb. This
!     routine keeps the information which is needed again in a later
!     static or direct dynamic step:
!     - nonlinearities of the model (material, contact, nonlinear
!       springs); they are known at the start of the first step
!     - NLGEOM, which remains active until NLGEOM=NO
!
!     task: START: first step
!           STORE: keep NLGEOM, if active
!           CLEAR: NLGEOM=NO was selected
!           APPLY: start of a static or direct dynamic procedure
!
      implicit none
!
      logical nlgeom
!
      character*5 task
!
      integer iperturb(*),iperturbmodel
!
      save iperturbmodel,nlgeom
!
      data iperturbmodel /0/
      data nlgeom /.false./
!
      if(task.eq.'START') then
        iperturbmodel=0
        if(iperturb(1).ge.2) iperturbmodel=iperturb(1)
        nlgeom=.false.
      elseif(task.eq.'CLEAR') then
        nlgeom=.false.
      elseif(task.eq.'STORE') then
        if((iperturb(1).ge.2).and.(iperturb(2).eq.1)) nlgeom=.true.
      elseif((task.eq.'APPLY').and.(iperturb(1).ne.1)) then
        iperturb(1)=max(iperturb(1),iperturbmodel)
        if(nlgeom) then
          iperturb(1)=max(iperturb(1),2)
          iperturb(2)=1
        endif
      endif
!
      return
      end
