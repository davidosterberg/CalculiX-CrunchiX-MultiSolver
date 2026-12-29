!
!     CalculiX - A 3-dimensional finite element program
!              Copyright (C) 1998-2026 Guido Dhondt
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
      subroutine defaultstickslope(elcon,ncmat_,ntmat_,imat,mortar,ier)
!
!     assigns the default stick slope to a surface interaction with
!     friction or tied contact for which none was specified. This can
!     only be done once the contact type is known, i.e. not before
!     *CONTACT PAIR is read: true mortar contact does not need it.
!
      implicit none
!
      logical tied
!
      integer ncmat_,ntmat_,imat,mortar,ier
!
      real*8 elcon(0:ncmat_,ntmat_,*)
!
      if((mortar.lt.0).or.(mortar.gt.1)) return
      if(ncmat_.lt.7) return
!
      tied=(int(elcon(3,1,imat)).eq.4)
      if((.not.tied).and.(elcon(6,1,imat).le.0.d0)) return
      if(elcon(7,1,imat).gt.0.d0) return
!
      if(elcon(1,1,1).le.0.d0) then
         write(*,*) '*ERROR reading *CONTACT PAIR: no stick slope'
         write(*,*) '       was specified and no default can be derived'
         write(*,*) '       from the first material in the input deck'
         ier=1
         return
      endif
!
      elcon(7,1,imat)=elcon(1,1,1)/2.d0
!
      write(*,*) '*WARNING reading *CONTACT PAIR: no stick slope'
      if(tied) then
         write(*,*) '         was specified for tied contact on the'
         write(*,*) '         *SURFACE BEHAVIOR card;'
      else
         write(*,*) '         was specified on the *FRICTION card;'
      endif
      write(*,*) '         the following default will be used:',
     &     elcon(7,1,imat)
      write(*,*) '         the user is advised to analyze the results'
      write(*,*) '         carefully'
      write(*,*)
!
      return
      end
