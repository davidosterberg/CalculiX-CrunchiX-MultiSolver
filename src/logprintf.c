/*     CalculiX - A 3-dimensional finite element program                 */
/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);             */

/* printf for the log file.

   C and Fortran have separate buffers for the standard output. If it is a
   file or a pipe the lines of one language could appear much later than the
   lines of the other. Every printf (macro in CalculiX.h) therefore first
   writes what Fortran has in its buffer, then its own text. */

#include <stdio.h>
#include <stdarg.h>
#include "CalculiX.h"

int ccx_printf(const char *format,...){
  int n;
  va_list args;
  FORTRAN(flushlog,());
  va_start(args,format);
  n=vprintf(format,args);
  va_end(args);
  fflush(stdout);
  return n;
}
