/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998-2026 Guido Dhondt                          */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);    */
/*                                                                       */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */ 
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>

#include "CalculiX.h"

#define max(a,b) ((a) >= (b) ? (a) : (b))

void undeformedmpc(double *co,ITG *nk,ITG *mi,ITG *ipompc,ITG *nodempc,
		   double *coefmpc,char *labmpc,ITG *nmpc,double *fmpc,
		   ITG *ikmpc,ITG *ilmpc,ITG *ikboun,ITG *ilboun,ITG *nboun,
		   ITG *kon,ITG *ipkon,char *lakon,ITG *ne,double *trab,
		   ITG *ntrans,ITG *ithermal,ITG *iperturb){

  /* linearizes the nonlinear MPC's about the undeformed structure, i.e.
     nonlinmpc.f is called with zero displacements. Needed in a linear
     step without PERTURBATION if the MPC's were linearized about a
     deformed configuration in a previous nonlinear step.

     The MPC's are not decascaded at this point. coefmpc is changed. If
     the dependent term of a MPC changes nodempc, ikmpc and ilmpc are
     changed, too. The caller has to save these fields before the call and
     to restore them after the step (cf. CalculiX.c). The displacements,
     the SPC's and fmpc are local copies */

  ITG i,j,k,maxlenmpc=0,mt=mi[1]+1,*iaux=NULL,icascade=0,newstep=1,iit=1,
    idiscon=0,ncont=0,kchdep=0;

  double *vold=NULL,*xbounact=NULL,*xboun=NULL,*fmpcact=NULL,*aux=NULL,
    reltime=1.;

  /* length of the longest MPC */

  for(i=0;i<*nmpc;i++){
    k=0;
    for(j=ipompc[i];j!=0;j=nodempc[3*j-1]) k++;
    maxlenmpc=max(maxlenmpc,k);
  }

  NNEW(vold,double,mt**nk);
  NNEW(xbounact,double,*nboun);
  NNEW(xboun,double,*nboun);
  NNEW(fmpcact,double,*nmpc);
  memcpy(fmpcact,fmpc,sizeof(double)**nmpc);
  NNEW(aux,double,7*maxlenmpc);
  NNEW(iaux,ITG,2*maxlenmpc);

  FORTRAN(nonlinmpc,(co,vold,ipompc,nodempc,coefmpc,labmpc,
		     nmpc,ikboun,ilboun,nboun,xbounact,aux,iaux,
		     &maxlenmpc,ikmpc,ilmpc,&icascade,
		     kon,ipkon,lakon,ne,&reltime,&newstep,xboun,fmpcact,
		     &iit,&idiscon,&ncont,trab,ntrans,ithermal,mi,&kchdep,
		     iperturb));

  SFREE(vold);SFREE(xbounact);SFREE(xboun);SFREE(fmpcact);SFREE(aux);
  SFREE(iaux);

  return;
}
