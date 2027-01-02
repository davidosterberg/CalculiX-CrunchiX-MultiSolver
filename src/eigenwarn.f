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
!     author: east_electric
!
      subroutine eigenwarn(nbad,nchg,nmiss,nlower,nopen,nosign)
!
!     writes the warnings of eigencheck.c into the .dat file; also a
!     message if there is no proof that the list is complete, or if the
!     eigenvalues were not counted because of an external solver library
!
      implicit none
!
      integer nbad,nchg,nmiss,nlower,nopen,nosign
!
      write(5,*)
      if(nbad.gt.0) then
        write(5,100) nbad
      endif
      if(nmiss.gt.0) then
        write(5,101) nmiss
      elseif(nchg.gt.0) then
        write(5,102)
      endif
      if(nlower.gt.0) then
        write(5,103)
      endif
      if(nosign.gt.0) then
        write(5,105)
      endif
      if(nopen.gt.0) then
        write(5,104)
      endif
!
 100  format(' *WARNING: ',i10,' eigenvalue(s) could not be verified')
 101  format(' *WARNING: ',i10,' eigenvalue(s) are missing')
 102  format(' *WARNING: eigenvalues may be missing')
 103  format(' *WARNING: negative eigenvalues; lower ones may',
     &' be missing')
 104  format(' *INFO: it was not proven that the list of eigenvalues',
     &' is complete')
 105  format(' *INFO: the eigenvalues were not counted: the external',
     &' solver library gives no pivot signs')
!
      return
      end
