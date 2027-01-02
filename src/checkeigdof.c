/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998-2026 Guido Dhondt                          */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);    */
/*                    */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */ 
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

#include <stdio.h>
#include <stdlib.h>
#include "CalculiX.h"

/* The eigenmodes in the .eig file are stored per equation number. They
   can only be used in a later step (modal dynamics, steady state
   dynamics, complex frequency) if every degree of freedom still has the
   same equation number.

   A force or an SPC which is defined for the first time in a node of a
   1D/2D element creates an MPC between this node and the expanded
   nodes. This may exchange one active degree of freedom for another one:
   the number of equations does not change, but the modes are not valid
   any more.

   nactdofeig: equation numbers in the last step in which eigenmodes were
               stored (NULL: no such step in this input deck)
   nkeig:      number of nodes in that step */

void checkeigdof(ITG *nactdof,ITG *nk,ITG *mi,ITG *nmethod,ITG *iperturb,
		 ITG *mei,ITG **nactdofeigp,ITG *nkeig){

  ITG i,ieq,ieqeig,nkmax,mt=mi[1]+1,*nactdofeig=*nactdofeigp;

  if((nactdofeig!=NULL)&&
     (((*nmethod==4)&&(iperturb[0]<=1))||(*nmethod==5)||
      (*nmethod==6)||(*nmethod==7))){

    nkmax=(*nk>*nkeig)?*nk:*nkeig;
    for(i=0;i<mt*nkmax;i++){

      /* only active degrees of freedom have a positive number */

      ieq=(i<mt**nk)?nactdof[i]:0;
      ieqeig=(i<mt**nkeig)?nactdofeig[i]:0;
      if(((ieq>0)||(ieqeig>0))&&(ieq!=ieqeig)){
	printf(" *ERROR in checkeigdof: the active degrees of freedom are not the\n");
	printf("        same as in the *FREQUENCY step in which the eigenmodes\n");
	printf("        were stored; first difference: node %" ITGFORMAT ", DOF %" ITGFORMAT "\n",
	       i/mt+1,i%mt);
	printf("        Forces and boundary conditions in nodes of 1-D or 2-D\n");
	printf("        elements must be defined in or before the *FREQUENCY step,\n");
	printf("        if necessary with magnitude zero.\n\n");
	FORTRAN(stop,());
      }
    }
  }

  /* STORAGE=YES: the modes of this step are the ones used from now on */

  if(((*nmethod==2)||(*nmethod==6)||(*nmethod==7))&&(mei[3]==1)){
    RENEW(nactdofeig,ITG,mt**nk);
    for(i=0;i<mt**nk;i++){nactdofeig[i]=nactdof[i];}
    *nkeig=*nk;
    *nactdofeigp=nactdofeig;
  }

  return;
}
