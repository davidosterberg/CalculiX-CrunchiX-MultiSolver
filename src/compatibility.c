/*     CalculiX - A 3-dimensional finite element program                   */
/*              Copyright (C) 1998-2026 Guido Dhondt                          */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);    */
/*                                                                       */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE.  See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

#include <string.h>
#include "CalculiX.h"

/* target version of a *COMPATIBILITY card: 0 = current Enhanced behavior,
   224 = VERSION=2.24. Input-reading routines need it before the card is
   reached in the deck order, so the expanded input is scanned once after
   readinput. The card itself is validated by the nonlinear solver. */

static ITG ccx_compatibility_version=0;

/* number of *DISTRIBUTING COUPLING cards with DOF=6, counted while the
   input is read; used for the advice in cascade when MPCs depend on each
   other cyclically */

static ITG ccx_distributing_dof6_count=0;

void ccx_compatibility_scan(const char *inpc,const ITG *ipoinpc,ITG nline){
  ITG i,in_block=0;
  ccx_compatibility_version=0;
  ccx_distributing_dof6_count=0;
  for(i=0;i<nline;i++){
    const char *line=&inpc[ipoinpc[i]];
    ITG length=ipoinpc[i+1]-ipoinpc[i];
    if(length<=0) continue;
    if(line[0]=='*'){
      if((length>1)&&(line[1]=='*')) continue;
      in_block=((length>=14)&&(strncmp(line,"*COMPATIBILITY",14)==0));
      continue;
    }
    if(in_block&&(length>=12)&&(strncmp(line,"VERSION=2.24",12)==0)){
      ccx_compatibility_version=224;
    }
  }
}

void FORTRAN(ccx_compatibility_get_version,(ITG *version)){
  *version=ccx_compatibility_version;
}

void FORTRAN(ccx_note_distributing_dof6,()){
  ccx_distributing_dof6_count++;
}

ITG ccx_distributing_dof6_count_get(void){
  return ccx_distributing_dof6_count;
}
