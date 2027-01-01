!
!     CalculiX - A 3-dimensional finite element program
!     This program is free software; you can redistribute it and/or
!     modify it under the terms of the GNU General Public License as
!     published by the Free Software Foundation(version 2);
!
      subroutine flushlog()
!
!     writes the lines of the log file which Fortran has not written yet
!     (see logprintf.c)
!
      implicit none
!
      flush(6)
!
      return
      end
