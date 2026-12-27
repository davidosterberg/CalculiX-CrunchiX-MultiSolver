/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998-2026 Guido Dhondt                     */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);             */
/*                                                                       */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

/* Normals of the native S3 and S4 shells at their corners, for OFFSET.

   With an offset the midsurface of the element is found by moving its nodes
   along the normal. If every element used its own normal, the midsurfaces of
   neighbouring elements of a curved shell would not fit together and would
   keep the length of the reference surface. Elements which share an edge and
   whose normals differ by less than SMOOTH_ANGLE therefore share the mean
   normal in their common nodes, weighted with the corner angles. At a sharper
   edge, or where a third shell is attached, every part keeps its own.

   The normals belong to the undeformed geometry. They are determined at the
   start of a step and only read afterwards, also by several threads. */

#include <math.h>
#include <string.h>
#include "CalculiX.h"

#define SMOOTH_ANGLE 40.       /* degrees */

static double *corner_normal=NULL,*element_offset=NULL;
static ITG normal_elements=0;

/* body forces of the last nonlinear assembly, for a buckling step after it */

static double *body_force=NULL;
static ITG body_elements=0;

void mitc_normals_free(void){
  if(corner_normal!=NULL) SFREE(corner_normal);
  if(element_offset!=NULL) SFREE(element_offset);
  corner_normal=NULL;element_offset=NULL;normal_elements=0;
}

static int native_nodes(char *lakon,ITG *ipkon,ITG *ielform,ITG i){
  if((ipkon[i]<0)||(ielform[i]<=0)) return 0;
  if(strcmp1(&lakon[8*i],"S3 ")==0) return 3;
  if(strcmp1(&lakon[8*i],"S4 ")==0) return 4;
  return 0;
}

static ITG root(ITG *parent,ITG i){
  while(parent[i]!=i) i=parent[i];
  return i;
}

void mitc_normals_create(double *co,ITG *nk,ITG *kon,ITG *ipkon,char *lakon,
			 ITG *ielform,ITG *ne,ITG *ielprop,double *prop){

  ITG i,j,k,l,m,n,node,number,nmax=0,*first=NULL,*corner=NULL,*parent=NULL;
  int nope,needed=0;
  double *normal=NULL,*angle=NULL,limit=cos(SMOOTH_ANGLE*atan(1.)/45.);

  mitc_normals_free();
  for(i=0;i<*ne;i++){
    if((native_nodes(lakon,ipkon,ielform,i)>0)&&(prop[ielprop[i]]!=0.)){
      needed=1;
      break;
    }
  }
  if(!needed) return;

  normal_elements=*ne;
  if(body_elements!=*ne){
    if(body_force!=NULL) SFREE(body_force);
    NNEW(body_force,double,24**ne);
    body_elements=*ne;
  }
  NNEW(corner_normal,double,12**ne);
  NNEW(element_offset,double,*ne);
  NNEW(normal,double,3**ne);
  NNEW(angle,double,4**ne);
  NNEW(first,ITG,*nk+2);

  /* element normals as in mitc3p_csys and mitc4p_csys, corner angles */

  for(i=0;i<*ne;i++){
    double a[3],b[3],size;
    if((nope=native_nodes(lakon,ipkon,ielform,i))==0) continue;
    element_offset[i]=prop[ielprop[i]];
    ITG *konl=&kon[ipkon[i]];
    for(k=0;k<3;k++){
      if(nope==3){
	a[k]=co[3*(konl[1]-1)+k]-co[3*(konl[0]-1)+k];
	b[k]=co[3*(konl[2]-1)+k]-co[3*(konl[0]-1)+k];
      }else{

	/* the diagonals give the same normal as the mean tangents */

	a[k]=co[3*(konl[2]-1)+k]-co[3*(konl[0]-1)+k];
	b[k]=co[3*(konl[3]-1)+k]-co[3*(konl[1]-1)+k];
      }
    }
    normal[3*i]=a[1]*b[2]-a[2]*b[1];
    normal[3*i+1]=a[2]*b[0]-a[0]*b[2];
    normal[3*i+2]=a[0]*b[1]-a[1]*b[0];
    size=sqrt(normal[3*i]*normal[3*i]+normal[3*i+1]*normal[3*i+1]+
	      normal[3*i+2]*normal[3*i+2]);
    if(size>0.) for(k=0;k<3;k++) normal[3*i+k]/=size;
    for(j=0;j<nope;j++){
      double aa=0.,bb=0.,ab=0.;
      for(k=0;k<3;k++){
	a[k]=co[3*(konl[(j+1)%nope]-1)+k]-co[3*(konl[j]-1)+k];
	b[k]=co[3*(konl[(j+nope-1)%nope]-1)+k]-co[3*(konl[j]-1)+k];
	aa+=a[k]*a[k];bb+=b[k]*b[k];ab+=a[k]*b[k];
      }
      if((aa>0.)&&(bb>0.)){
	ab/=sqrt(aa*bb);
	angle[4*i+j]=acos(ab>1.?1.:(ab<-1.?-1.:ab));
      }
      first[konl[j]+1]++;
    }
  }

  /* corners (4*element+position) attached to every node */

  for(i=0;i<=*nk;i++){
    if(first[i+1]>nmax) nmax=first[i+1];
    first[i+1]+=first[i];
  }
  NNEW(corner,ITG,first[*nk+1]+1);
  for(i=0;i<*ne;i++){
    if((nope=native_nodes(lakon,ipkon,ielform,i))==0) continue;
    for(j=0;j<nope;j++) corner[first[kon[ipkon[i]+j]]++]=4*i+j;
  }
  NNEW(parent,ITG,nmax+1);

  for(node=1;node<=*nk;node++){

    /* filling the list moved first[node] to the end of the node's part */

    ITG start=first[node-1];
    number=first[node]-start;
    for(m=0;m<number;m++) parent[m]=m;
    for(m=0;m<number;m++){
      i=corner[start+m]/4;
      int nopei=native_nodes(lakon,ipkon,ielform,i);
      for(n=0;n<m;n++){
	double dot=0.;
	int edge=0;
	l=corner[start+n]/4;
	int nopel=native_nodes(lakon,ipkon,ielform,l);
	for(k=0;k<3;k++) dot+=normal[3*i+k]*normal[3*l+k];
	if(dot<limit) continue;
	for(j=0;j<nopei;j++){
	  if(kon[ipkon[i]+j]==node) continue;
	  for(k=0;k<nopel;k++) if(kon[ipkon[i]+j]==kon[ipkon[l]+k]) edge=1;
	}
	if(edge) parent[root(parent,m)]=root(parent,n);
      }
    }
    for(m=0;m<number;m++){
      double sum[3]={0.,0.,0.},size;
      for(n=0;n<number;n++){
	if(root(parent,n)!=root(parent,m)) continue;
	for(k=0;k<3;k++)
	  sum[k]+=angle[corner[start+n]]*normal[3*(corner[start+n]/4)+k];
      }
      size=sqrt(sum[0]*sum[0]+sum[1]*sum[1]+sum[2]*sum[2]);
      for(k=0;k<3;k++)
	corner_normal[3*corner[start+m]+k]=
	  (size>0.)?sum[k]/size:normal[3*(corner[start+m]/4)+k];
    }
  }
  SFREE(normal);SFREE(angle);SFREE(first);SFREE(corner);SFREE(parent);
}

void FORTRAN(mitc_corner_normals,(ITG *nelem,ITG *nope,double *an,
				  double *offset,ITG *found)){

  /* an(3,nope) and the offset of element nelem; found=0: no shell of the
     model has an offset */

  *found=0;*offset=0.;
  if((corner_normal==NULL)||(*nelem<1)||(*nelem>normal_elements)) return;
  memcpy(an,&corner_normal[12*(*nelem-1)],3**nope*sizeof(double));
  *offset=element_offset[*nelem-1];
  *found=1;
}

void FORTRAN(mitc_body_force,(ITG *nelem,ITG *nope,ITG *iput,double *fb)){

  /* stores (iput=1) or reads the nodal body forces fb(6*nope) of a shell;
     every element belongs to one thread */

  ITG n=6**nope;
  if((body_force==NULL)||(*nelem<1)||(*nelem>body_elements)){
    if(*iput!=1) memset(fb,0,n*sizeof(double));
    return;
  }
  if(*iput==1) memcpy(&body_force[24*(*nelem-1)],fb,n*sizeof(double));
  else memcpy(fb,&body_force[24*(*nelem-1)],n*sizeof(double));
}
