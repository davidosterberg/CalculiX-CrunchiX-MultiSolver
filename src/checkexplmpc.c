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


#include <unistd.h>
#include <stdio.h>
#include <math.h>
#include <stdlib.h>
#include "CalculiX.h"

/* explicit dynamics: checks MPC's which depend on each other if at least
   one of them is nonlinear.

   The mass matrix is diagonal: off-diagonal terms due to the elimination of
   the dependent degrees of freedom are dropped. Let p be a degree of freedom
   which is dependent in a rigid body MPC and let it be used in the linear
   MPC's

      u_i=c_ip*u_p+sum_q c_iq*u_q.

   For equal masses in the nodes i the terms dropped are sum_i(c_ip*c_iq).
   They have to vanish. This applies to MPC's with only one independent term
   (plane stress, plane strain and axisymmetric elements) and to the MPC's
   generated in gen3dexplicit.f (shells, membranes, beams and trusses). All
   other MPC's of this kind are not allowed. */

void checkexplmpc(ITG *ipompc,ITG *nodempc,double *coefmpc,char *labmpc,
		  ITG *nmpc,ITG *ikmpc,ITG *ilmpc,ITG *nk){

  ITG i,j,k,index,index1,idof,id,idofp,error=0,*iowner=NULL,*itype=NULL;

  double cp,*sum=NULL;

  /* itype=0: linear, itype=1: rigid body or knot, itype=2: other */

  NNEW(itype,ITG,*nmpc);
  NNEW(iowner,ITG,8**nk);
  NNEW(sum,double,8**nk);
  
  for(i=0;i<*nmpc;i++){
    if(strcmp1(&labmpc[20*i],"                    ")==0) itype[i]=0;
    else if((strcmp1(&labmpc[20*i],"RIGID")==0)||
	    (strcmp1(&labmpc[20*i],"KNOT")==0)) itype[i]=1;
    else itype[i]=2;
  }

  for(i=0;i<*nmpc;i++){

    /* loop over the independent terms of MPC i */
    
    for(index=nodempc[3*ipompc[i]-1];index!=0;index=nodempc[3*index-1]){
      if(nodempc[3*index-3]<=0) continue;
      idof=8*(nodempc[3*index-3]-1)+nodempc[3*index-2];
      FORTRAN(nident,(ikmpc,&idof,nmpc,&id));
      if((id<=0)||(ikmpc[id-1]!=idof)) continue;

      /* this term is dependent in MPC j */
      
      j=ilmpc[id-1]-1;
      if((itype[i]==0)&&(itype[j]==0)) continue;
      if((itype[i]==2)||(itype[j]==2)){error=nodempc[3*index-3];break;}
      if(itype[i]==1){

	/* MPC j is linear: only one independent term */

	if(itype[j]==0){
	  index1=nodempc[3*ipompc[j]-1];
	  if((index1!=0)&&(nodempc[3*index1-1]!=0)){
	    error=nodempc[3*index-3];break;}
	}
	continue;
      }

      /* MPC i is linear, MPC j is a rigid body MPC */

      idofp=idof;
      cp=coefmpc[index-1]/coefmpc[ipompc[i]-1];
      for(index1=nodempc[3*ipompc[i]-1];index1!=0;index1=nodempc[3*index1-1]){
	if(index1==index) continue;
	k=8*(nodempc[3*index1-3]-1)+nodempc[3*index1-2];
	if((iowner[k]!=0)&&(iowner[k]!=idofp)){
	  error=nodempc[3*index-3];break;}
	iowner[k]=idofp;
	sum[k]+=cp*coefmpc[index1-1]/coefmpc[ipompc[i]-1];
      }
      if(error!=0) break;
    }
    if(error!=0) break;
  }

  if(error==0){
    for(k=0;k<8**nk;k++){
      if(fabs(sum[k])>1.e-6){error=iowner[k]/8+1;break;}
    }
  }

  if(error!=0){
    printf(" *ERROR in checkexplmpc: linear and nonlinear MPC's depend\n");
    printf("        on each other in node %" ITGFORMAT "\n",error);
    printf("        This is only allowed in an explicit dynamic calculation\n");
    printf("        if the elimination of the dependent degrees of freedom\n");
    printf("        leaves the mass matrix diagonal\n");
    FORTRAN(stop,());
  }

  SFREE(itype);SFREE(iowner);SFREE(sum);

  return;
}
