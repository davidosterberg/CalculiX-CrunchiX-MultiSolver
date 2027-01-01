/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998-2015 Guido Dhondt                     */

/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);             */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

/* *EL VTU: element results of shells and solids for ParaView. Every element
   has its own copy of its nodes, so that values extrapolated from the
   integration or section points are neither averaged between elements nor
   mixed between layups. Solids also have the nodal means. One file per element set and output time, and a .pvd file
   per element set with the time series. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "CalculiX.h"

void FORTRAN(beam_circular_stress,(double *resultant,double *radius,
                                    double *y,double *z,double *stress));

#ifdef _WIN32
#define VTU_SEEK(f,p) _fseeki64(f,(long long)(p),SEEK_SET)
#define VTU_TELL(f) _ftelli64(f)
#else
#define VTU_SEEK(f,p) fseeko(f,(off_t)(p),SEEK_SET)
#define VTU_TELL(f) ftello(f)
#endif

#define VTU_CHUNK 1024                   /* elements treated together */

#define VTU_STRESS 1
#define VTU_STRAIN 2
#define VTU_UR 4
#define VTU_URMAX 8
#define VTU_SBEAM 16
#define VTU_CSTR 32
#define VTU_CDIS 64
#define VTU_PART 128

typedef struct{
  char name[82];       /* element set, empty for all elements */
  ITG labels;          /* requested results, 0: inactive */
  ITG nframes;
  double *times;       /* time of each frame */
  ITG nbeamframes;
  double *beam_times;
  int told_contact;    /* the lack of slave nodes has been reported */
}VtuRequest;

static VtuRequest *requests=NULL;
static ITG nrequests=0,request_step=0;

/* Parts: the *ELEMENT cards, numbered from 1 in the order of the input deck.
   An element which is not on such a card (restart) has part 0. */

static char (*part_names)[82]=NULL;      /* ELSET of the card or empty */
static ITG nparts=0,*element_part=NULL,nelement_part=0;

void FORTRAN(elvtu_part_card,(char *elset)){

  /* elset is blank padded to 81 characters and ends with the CalculiX
     suffix E, or is completely blank */

  int i;
  char *name;

  part_names=realloc(part_names,(nparts+1)*sizeof(*part_names));
  if(part_names==NULL){
    printf(" *ERROR in elvtu: no memory left\n");
    exit(201);
  }
  name=part_names[nparts++];
  memcpy(name,elset,81);
  for(i=81;(i>0)&&(name[i-1]==' ');i--);
  name[(i>0)?i-1:0]='\0';
}

void FORTRAN(elvtu_part_element,(ITG *element)){
  ITG i,size;

  if(*element>nelement_part){
    size=2*nelement_part;
    if(size<*element) size=*element;
    if(size<1000) size=1000;
    RENEW(element_part,ITG,size);
    for(i=nelement_part;i<size;i++) element_part[i]=0;
    nelement_part=size;
  }
  element_part[*element-1]=nparts;
}

static ITG part_number(ITG e){
  return (e<nelement_part)?element_part[e]:0;
}

static void write_part_names(FILE *f){

  /* field data "1=PLATE","2=BOLT",..; a card without ELSET has no name.
     One string per part: ParaView shows field data with a single value in
     the tooltip of every point and cell */

  ITG i;
  int k;
  char text[120];

  fprintf(f,"      <Array type=\"String\" Name=\"part_names\" "
	  "NumberOfTuples=\"%d\" format=\"ascii\">\n",(int)nparts);
  for(i=0;i<nparts;i++){
    snprintf(text,sizeof(text),"%d=%s",(int)(i+1),part_names[i]);
    for(k=0;text[k]!='\0';k++) fprintf(f,"%d ",(unsigned char)text[k]);
    fprintf(f,"0\n");
  }
  fprintf(f,"      </Array>\n");
}

/* The results contain a strain record per composite element, not the layers;
   these are recovered at output with the material data of the last call of
   results() */

static double *mat_elcon=NULL;
static ITG *mat_nelcon=NULL,*mat_ncmat_=NULL,*mat_ntmat_=NULL;
static double *beam_force_cache=NULL,beam_force_cache_time=NAN;
static ITG beam_force_cache_nk=0;

void FORTRAN(elvtu_beam_force_cache,(double *forces,ITG *nk,double *time)){
  if(beam_force_cache_nk!=*nk){
    SFREE(beam_force_cache);
    NNEW(beam_force_cache,double,6*(*nk));
    beam_force_cache_nk=*nk;
  }
  memcpy(beam_force_cache,forces,6*(size_t)(*nk)*sizeof(double));
  beam_force_cache_time=*time;
}

/* the sections of beams are undeformed in a geometrically linear step
   without reference state (as in resultsprint.f) */

static ITG deformed_sections=1;

void elvtu_set_geometry(ITG *iperturb){
  deformed_sections=((iperturb[0]==1)||(iperturb[1]==1));
}

void mitc_set_material(double *elcon,ITG *nelcon,ITG *ncmat_,ITG *ntmat_){
  mat_elcon=elcon;mat_nelcon=nelcon;mat_ncmat_=ncmat_;mat_ntmat_=ntmat_;
}

void FORTRAN(mitc_layer_recover,(ITG *nope,double *stxe,double *co,ITG *konl,ITG *mi,
				 ITG *ielmat,ITG *ielorien,ITG *norien,
				 double *orab,double *thick,ITG *nelem,
				 double *st,double *ep)){
  FORTRAN(mitc_layer_output,(nope,stxe,co,konl,mi,ielmat,ielorien,norien,orab,
			     mat_elcon,mat_nelcon,mat_ncmat_,mat_ntmat_,thick,
			     nelem,st,ep));
}

void FORTRAN(mitc_ur_recover,(double *stxe,double *emee,double *st,double *ep,
                              double *co,ITG *konl,
			      ITG *nope,ITG *nlayer,ITG *mi,ITG *ielmat,
			      ITG *ielorien,ITG *norien,double *orab,
			      double *ur)){
  FORTRAN(mitc_ply_utilization,(stxe,emee,st,ep,co,konl,nope,nlayer,mi,ielmat,ielorien,
				norien,orab,mat_elcon,mat_ncmat_,mat_ntmat_,
				ur));
}

void FORTRAN(elvtu_request,(char *elset,ITG *istep,ITG *labels)){

  /* registers a request; the first card in a step replaces the requests of
     the previous steps. elset is blank padded to 81 characters and ends
     with the CalculiX suffix E */

  char name[82];
  ITG i;

  memcpy(name,elset,81);
  for(i=81;i>0&&((name[i-1]==' ')||(name[i-1]=='\0'));i--);
  name[i>0?i-1:0]='\0';
  
  if(*istep!=request_step){
    for(i=0;i<nrequests;i++) requests[i].labels=0;
    request_step=*istep;
  }
  for(i=0;i<nrequests;i++) if(strcmp(requests[i].name,name)==0) break;
  if(i==nrequests){
    RENEW(requests,VtuRequest,nrequests+1);
    memset(&requests[i],0,sizeof(VtuRequest));
    strcpy(requests[i].name,name);
    nrequests++;
  }
  requests[i].labels|=*labels;
}

void FORTRAN(mitc_ur_recover_for,(double *stxe,double *emee,double *st,double *ep,
              double *co,ITG *konl,ITG *nope,ITG *nlayer,ITG *mi,ITG *ielmat,
              ITG *ielorien,ITG *norien,double *orab,ITG *criterion,double *ur)){
  FORTRAN(mitc_ply_utilization_for,(stxe,emee,st,ep,co,konl,nope,nlayer,mi,
              ielmat,ielorien,norien,orab,mat_elcon,mat_ncmat_,mat_ntmat_,
              criterion,ur));
}

static void criterion_name(ITG criterion,char name[13]){
  int k;
  FORTRAN(ply_criterion_name,(&criterion,name));
  for(k=12;(k>0)&&(name[k-1]==' ');k--);
  name[k]='\0';
}

/* A sorted set of stable criterion ids, independent of input-card order. */
static void append_material_criteria(ITG material,ITG **ids,ITG *count){
  ITG k,id,i,j;
  char name[13];
  size_t base;
  if((material<=0)||(mat_elcon==NULL)||(mat_ncmat_==NULL)||
     (*mat_ncmat_<17)) return;
  base=(size_t)(material-1)*(*mat_ncmat_+1)*(*mat_ntmat_);
  for(k=17;k<=*mat_ncmat_;k+=8){
    id=(ITG)(mat_elcon[base+k]+0.5);
    if(id<=0) break;
    criterion_name(id,name);
    if(name[0]=='\0') continue;
    for(i=0;(i<*count)&&((*ids)[i]<id);i++);
    if((i<*count)&&((*ids)[i]==id)) continue;
    RENEW(*ids,ITG,*count+1);
    for(j=*count;j>i;j--) (*ids)[j]=(*ids)[j-1];
    (*ids)[i]=id;
    (*count)++;
  }
}

/* First call with capacity=0 to query the size, then with that capacity. */
void FORTRAN(mitc_ur_criteria,(ITG *materials,ITG *nlayer,ITG *ids,ITG *capacity)){
  ITG *found=NULL,n=0,l;
  for(l=0;l<*nlayer;l++) append_material_criteria(materials[l],&found,&n);
  if(*capacity>=n) for(l=0;l<n;l++) ids[l]=found[l];
  *capacity=n;
  SFREE(found);
}

/* Register the buffers needed by active VTU requests with resultsini.
   Do this after input parsing, since FILE cards can reset filab.  Existing
   FRD coordinate systems and set selections are left alone. */
void FORTRAN(elvtu_results,(char *filab,ITG *mortar,ITG *nmethod)){
  ITG i,labels=0;
  for(i=0;i<nrequests;i++) labels|=requests[i].labels;
  if(!labels) return;
  if(filab[0]==' '){
    memcpy(filab,"U ",2);
    filab[5]='G';
  }
  /* Ply utilization also needs the stress recovery buffer. */
  if((labels&(VTU_STRESS|VTU_SBEAM|VTU_UR|VTU_URMAX))&&
     (filab[174]==' ')){
    memcpy(&filab[174],"S   ",4);
    filab[179]='G';
  }
  /* MAXSTRAIN utilization needs the recovered strain buffer as well. */
  if((labels&(VTU_STRAIN|VTU_UR|VTU_URMAX))&&(filab[261]==' ')){
    memcpy(&filab[261],"E   ",4);
    filab[266]='G';
  }
  /* Face-to-face contact needs the nodal contact field cdn; the other
     formulations have their results in the contact elements. Buckling steps
     have no contact results. */
  if((labels&(VTU_CSTR|VTU_CDIS))&&(*mortar==1)&&(*nmethod!=3)&&
     (filab[2175]==' ')){
    memcpy(&filab[2175],"CONT",4);
    filab[2180]='G';
  }
}

/* the arrays of a file are described first, because their positions precede
   the data; then they are written one after the other */

typedef struct{
  char name[48];
  int kind,layer,face,ncomp;
  long long start;     /* position of the values in the file */
  ITG criterion_slot;  /* 0: envelope, 1..ncriteria: independent criterion */
}VtuArray;

enum{A_DISP,A_ROT,A_NODE,A_THICKNESS,A_PLY,A_FACE,A_MISES,A_SOLID,A_SOLID_MISES,
      A_CONTACT,
      C_UR,C_URMAX,C_URMAX_PLY,C_URMAX_MODE,C_URMAX_CRITERION};

typedef struct{
  double *co,*v,*stx,*eme,*eei,*orab,*thicke;
  ITG *kon,*ipkon,*mi,*ielmat,*ielorien,*norien,*nelcon;
  ITG *nmpc,*ipompc,*nodempc;
  char *labmpc;
  char *lakon;
  ITG nk,ne;
  double *contact;     /* contact_values(), NULL: no contact arrays */
}VtuModel;

static int node_count(VtuModel *m,ITG e);

/* Return the reference/dependent node pairs represented by the generated
   rigid-body MPCs. Keep only dependent nodes in the selected element set;
   this makes an ELSET export local while retaining its reference nodes. */

static ITG rigid_spiders(VtuModel *m,ITG *elements,ITG nelements,ITG **nodes){
  char *selected=NULL;
  ITG *seen=NULL,*out=NULL;
  ITG i,e,j,index,dependent,reference,count=0;

  *nodes=NULL;
  if((*m->nmpc<=0)||(m->labmpc==NULL)) return 0;
  NNEW(selected,char,m->nk);
  NNEW(seen,ITG,m->nk);
  for(i=0;i<nelements;i++){
    e=elements[i];
    for(j=0;j<node_count(m,e);j++){
      ITG node=m->kon[m->ipkon[e]+j];
      if((node>0)&&(node<=m->nk)) selected[node-1]=1;
    }
  }
  NNEW(out,ITG,2*(*m->nmpc));
  for(i=0;i<*m->nmpc;i++){
    if(strncmp(&m->labmpc[20*i],"RIGID",5)!=0) continue;
    index=m->ipompc[i]-1;
    if(index<0) continue;
    dependent=m->nodempc[3*index]-1;
    index=m->nodempc[3*index+2]-1;
    if((dependent<0)||(dependent>=m->nk)||(index<0)) continue;
    reference=m->nodempc[3*index]-1;
    if((reference<0)||(reference>=m->nk)||!selected[dependent]||
       (seen[dependent]==reference+1)) continue;
    seen[dependent]=reference+1;
    out[2*count]=reference;
    out[2*count+1]=dependent;
    count++;
  }
  SFREE(selected);SFREE(seen);
  if(count==0){SFREE(out);return 0;}
  *nodes=out;
  return count;
}

static int node_count(VtuModel *m,ITG e){

  /* native shells and solids, also those of expanded 2D and beam elements;
     0: element is not written */

  char *l=&m->lakon[8*e];

  if(m->ipkon[e]<0) return 0;
  if(l[0]=='S') return (l[1]=='3')?3:(l[1]=='4')?4:0;
  if(strncmp(l,"C3D",3)!=0) return 0;
  if(l[3]=='2') return 20;
  if(l[3]=='1') return (l[4]=='0')?10:(l[4]=='5')?15:0;
  if((l[3]=='8')||(l[3]=='6')||(l[3]=='4')) return l[3]-'0';
  return 0;
}

static int is_ubush(VtuModel *m,ITG e){
  return (m->ipkon[e]>=0)&&strncmp(&m->lakon[8*e],"UBUSH",5)==0;
}

static int is_expanded_beam(VtuModel *m,ITG e){
  return (m->ipkon[e]>=0)&&(m->lakon[8*e+6]=='B');
}

static int is_circular_b32(VtuModel *m,ITG e){
  char *l=&m->lakon[8*e];
  return (strncmp(l,"C3D20",5)==0)&&
    ((l[5]==' ')||(l[5]=='R'))&&(l[6]=='B')&&(l[7]=='C');
}

static ITG beam_center_node(VtuModel *m,ITG e,ITG station){
  return m->kon[m->ipkon[e]+node_count(m,e)+station]-1;
}

static int is_shell(VtuModel *m,ITG e){return m->lakon[8*e]=='S';}

/* Contact results of the slave nodes, those of the CONTACT block of the .frd
   file: COPEN,CSLIP1,CSLIP2,CPRESS,CSHEAR1,CSHEAR2 for every node.
   - no slave node: NaN
   - slave node without contact element: no stress (zero), and NaN for the
     opening and slip, which are not calculated there
   NULL if there is no contact with such results. ne includes the contact
   elements. */

static double *contact_values(VtuModel *m,ITG ne,double *cdn,ITG mortar,
			      ITG *islavnode,ITG *nslavnode,ITG ntie,
			      ITG mode){

  /* extrapolatecontact.f interchanges the shear components, as in stn */

  static const int order[6]={0,1,2,3,5,4};
  double *out=NULL,*value;
  ITG i,j,node,first,last,*konl;
  int k;

  if(mortar<0) return NULL;
  NNEW(out,double,6*m->nk);
  for(i=0;i<6*m->nk;i++) out[i]=NAN;
  if((nslavnode==NULL)||(islavnode==NULL)) return out;
  if((mortar==1)?(cdn==NULL):(mode>=0)) return out;

  for(i=0;i<nslavnode[ntie];i++)
    for(k=3;k<6;k++) out[6*(islavnode[i]-1)+k]=0.;

  /* the contact elements are the last ones */

  for(i=ne-1;i>=0;i--){
    char *l=&m->lakon[8*i];
    if((l[1]!='S')||(l[6]!='C')) break;
    if(m->ipkon[i]<0) continue;

    /* Topology: master nodes followed by the slave nodes of the face
       (face-to-face, the total number of nodes precedes them) or by the
       slave node (node-to-face; mortar has the slave node only) */

    konl=&m->kon[m->ipkon[i]];
    first=l[7]-'0';             /* behind the master nodes */
    last=(mortar==1)?konl[-1]-1:first;
    for(j=first;j<=last;j++){
      node=konl[j]-1;
      value=&out[6*node];
      if(mortar==1){
	for(k=0;k<6;k++) value[k]=cdn[6*node+order[k]];
      }else{

	/* slave node of several contact pairs: that with the largest
	   pressure */

	double *s=&m->stx[6*m->mi[0]*i];
	if(isnan(value[0])||(s[3]>value[3]))
	  for(k=0;k<6;k++) value[k]=s[k];
      }
    }
  }
  return out;
}

static double shell_thickness(VtuModel *m,ITG e,ITG point){
  char *l=&m->lakon[8*e];
  ITG node=point,layer,nope;
  double h=0.,value;

  if(!is_shell(m,e)){
    /* Expanded shells retain their original nodal thicknesses at ipkon.
       Map bottom/top/vertical midside nodes to the midsurface node; do not
       infer thickness from deformed coordinates or treat true solids,
       beams and plane-stress/strain solids as shells. */
    if((strncmp(l,"C3D",3)!=0)||(l[6]!='L')) return NAN;
    nope=node_count(m,e);
    if(nope==6) node=point%3;
    else if(nope==8) node=point%4;
    else if(nope==15)
      node=(point<6)?point%3:(point<12)?3+(point-6)%3:point-12;
    else if(nope==20)
      node=(point<8)?point%4:(point<16)?4+(point-8)%4:point-16;
    else return NAN;
  }
  for(layer=0;layer<m->mi[2];layer++){
    if(m->ielmat[e*m->mi[2]+layer]<=0) break;
    value=m->thicke[m->mi[2]*(m->ipkon[e]+node)+layer];
    if(!isfinite(value)||(value<=0.)) return NAN;
    h+=value;
  }
  return (h>0.)?h:NAN;
}

/* Extrapolation from the integration points to the nodes. The matrix of an
   element type is that of extrapolate.f, which also forms the nodal values of
   the .frd file; it is obtained by extrapolating unit values. */

typedef struct{
  char lakon[8];
  int nope,npoint;
  double w[20*27];            /* w[27*node+point] */
}VtuExtrapolation;

static VtuExtrapolation *schemes=NULL;
static int nschemes=0;

static VtuExtrapolation *extrapolation(VtuModel *m,ITG e){
  char *lakon=&m->lakon[8*e],cflag=' ';
  int i,k,p;
  ITG ipkon=0,inum[20],kon[20],nfield=6,nk=20,ne=1,ndim=6,zero=0,ielmat[500];
  double yi[6*500],yn[6*20],dum=0.;
  VtuExtrapolation *x;

  for(i=0;i<nschemes;i++)
    if(memcmp(schemes[i].lakon,lakon,8)==0) return &schemes[i];
  RENEW(schemes,VtuExtrapolation,nschemes+1);
  x=&schemes[nschemes++];
  memset(x,0,sizeof(VtuExtrapolation));
  memcpy(x->lakon,lakon,8);
  x->nope=node_count(m,e);

  /* no values: layers of expanded composite shells, beam sections with an
     integration scheme of their own */

  if((strncmp(&lakon[6],"LC",2)==0)||(m->mi[0]>500)||(m->mi[2]>500)||
     ((strncmp(&lakon[3],"20RB",4)==0)&&(lakon[7]!='R')&&(lakon[7]!='C')))
    return x;
  if(strncmp(&lakon[3],"20R",3)==0) x->npoint=8;
  else if(lakon[3]=='2') x->npoint=27;
  else if(strncmp(&lakon[3],"8R",2)==0) x->npoint=1;
  else if(lakon[3]=='8') x->npoint=8;
  else if(strncmp(&lakon[3],"10",2)==0) x->npoint=4;
  else if(lakon[3]=='4') x->npoint=1;
  else if(lakon[3]=='1') x->npoint=9;
  else x->npoint=2;
  if(x->npoint>m->mi[0]) x->npoint=(int)m->mi[0];
  for(i=0;i<20;i++) kon[i]=i+1;
  for(i=0;i<500;i++) ielmat[i]=1;

  /* six points at a time, one in every component */

  for(p=0;p<x->npoint;p+=6){
    memset(yi,0,sizeof(yi));
    for(k=0;(k<6)&&(p+k<x->npoint);k++) yi[6*(p+k)+k]=1.;
    FORTRAN(extrapolate,(yi,yn,&ipkon,inum,kon,lakon,&nfield,&nk,&ne,m->mi,
			 &ndim,&dum,&zero,m->co,&zero,&cflag,m->v,&zero,ielmat,
			 &dum,&zero,&dum));
    for(i=0;i<x->nope;i++)
      for(k=0;(k<6)&&(p+k<x->npoint);k++) x->w[27*i+p+k]=yn[6*i+k];
  }
  return x;
}

static void solid_values(VtuModel *m,ITG e,VtuExtrapolation *x,double *yi,
			 double *q){

  /* q(6,node): xx,yy,zz,xy,yz,xz, the order of VTK */

  static const int order[6]={0,1,2,3,5,4};
  double *y=&yi[6*m->mi[0]*e];
  int i,k,p;

  for(i=0;i<x->nope;i++){
    for(k=0;k<6;k++){
      double sum=0.;
      for(p=0;p<x->npoint;p++) sum+=x->w[27*i+p]*y[6*p+order[k]];
      q[6*i+k]=(x->npoint>0)?sum:NAN;
    }
  }
}

static float *solid_field(VtuModel *m,ITG *elements,ITG nelements,
			  uint64_t npoints,double *yi,int mean){

  /* tensor at every point of the file, NaN at shells. mean!=0: mean of all
     solids of the model with the same material at the node; between different
     materials a jump is real and not averaged */

  float *out=NULL;
  double *sum=NULL;
  int nope;
  ITG i,j,k,e,n,imat,nmat=0,*first=NULL,*member=NULL,*count=NULL;
  uint64_t *at=NULL,point=0;
  VtuExtrapolation **scheme=NULL;

  NNEW(out,float,6*npoints);
  for(i=0;i<6*npoints;i++) out[i]=NAN;
  NNEW(at,uint64_t,m->ne);              /* position+1 of selected elements */
  for(i=0;i<nelements;i++){
    nope=node_count(m,elements[i]);
    at[elements[i]]=point+1;
    if(is_shell(m,elements[i])){
      for(j=0;j<6*nope;j++) out[6*point+j]=NAN;
    }
    point+=nope;
  }

  /* the list of schemes may move while it grows */

  for(e=0;e<m->ne;e++)
    if((node_count(m,e)>0)&&!is_shell(m,e)) extrapolation(m,e);
  NNEW(scheme,VtuExtrapolation *,m->ne);
  for(e=0;e<m->ne;e++)
    if((node_count(m,e)>0)&&!is_shell(m,e)) scheme[e]=extrapolation(m,e);

  if(!mean){
#pragma omp parallel for private(j) schedule(static)
    for(i=0;i<nelements;i++){
      double q[120];
      ITG el=elements[i];
      if(scheme[el]==NULL) continue;
      solid_values(m,el,scheme[el],yi,q);
      for(j=0;j<6*scheme[el]->nope;j++) out[6*(at[el]-1)+j]=(float)q[j];
    }
  }else{

    /* elements sorted by material */

    for(e=0;e<m->ne;e++)
      if((scheme[e]!=NULL)&&(m->ielmat[e*m->mi[2]]>nmat))
	nmat=m->ielmat[e*m->mi[2]];
    NNEW(first,ITG,nmat+2);
    NNEW(member,ITG,m->ne+1);
    for(e=0;e<m->ne;e++)
      if((scheme[e]!=NULL)&&(m->ielmat[e*m->mi[2]]>0))
	first[m->ielmat[e*m->mi[2]]+1]++;
    for(i=1;i<nmat+2;i++) first[i]+=first[i-1];
    for(e=0;e<m->ne;e++)
      if((scheme[e]!=NULL)&&(m->ielmat[e*m->mi[2]]>0))
	member[first[m->ielmat[e*m->mi[2]]]++]=e;
    NNEW(sum,double,6*m->nk);
    NNEW(count,ITG,m->nk);
    for(imat=1;imat<=nmat;imat++){
      ITG start=(imat>1)?first[imat-1]:0,end=first[imat];
      for(i=start;i<end;i++) if(at[member[i]]>0) break;
      if(i==end) continue;
      for(i=start;i<end;i++){
	double q[120];
	e=member[i];
	if(scheme[e]->npoint==0) continue;
	solid_values(m,e,scheme[e],yi,q);
	for(j=0;j<scheme[e]->nope;j++){
	  n=m->kon[m->ipkon[e]+j]-1;
	  for(k=0;k<6;k++) sum[6*n+k]+=q[6*j+k];
	  count[n]++;
	}
      }
      for(i=start;i<end;i++){
	e=member[i];
	if(at[e]==0) continue;
	for(j=0;j<scheme[e]->nope;j++){
	  n=m->kon[m->ipkon[e]+j]-1;
	  for(k=0;k<6;k++)
	    out[6*(at[e]-1+j)+k]=(scheme[e]->npoint>0)&&(count[n]>0)?
	      (float)(sum[6*n+k]/count[n]):NAN;
	}
      }
      for(i=start;i<end;i++){
	e=member[i];
	for(j=0;j<scheme[e]->nope;j++){
	  n=m->kon[m->ipkon[e]+j]-1;
	  for(k=0;k<6;k++) sum[6*n+k]=0.;
	  count[n]=0;
	}
      }
    }
    SFREE(first);SFREE(member);SFREE(sum);SFREE(count);
  }
  SFREE(at);SFREE(scheme);
  return out;
}

static int is_layered(VtuModel *m,ITG e,ITG *nlayer){

  /* composite shells and orthotropic shells of one layer have results per
     ply in material axes, isotropic shells section results in global axes */

  *nlayer=0;
  if(!is_shell(m,e)) return 0;
  FORTRAN(mitc_layer_count,(m->mi,&m->ielmat[e*m->mi[2]],nlayer));
  return (*nlayer>1)||(m->nelcon[2*(m->ielmat[e*m->mi[2]]-1)]!=2);
}

static void write_point_array(FILE *f,VtuArray *a,VtuModel *m,ITG *elements,
			      ITG nelements,ITG *spidernodes,ITG nspiders,
			      ITG *bushes,ITG nbushes,uint64_t npoints){
  uint64_t bytes=npoints*a->ncomp*4;
  ITG i,j,k,e,node,nope,nlayer,mt=m->mi[1]+1,face=a->face;
  float out[120],*field;
  int32_t nodes[20];
  double q[24],*yi=(a->name[0]=='E')?m->eme:m->stx;

  fwrite(&bytes,8,1,f);
  a->start=VTU_TELL(f);
  if((a->kind==A_PLY)||(a->kind>=C_UR)){

    /* filled by write_plies */

    VTU_SEEK(f,a->start+bytes);
    return;
  }
  if((a->kind==A_SOLID)||(a->kind==A_SOLID_MISES)){
    uint64_t p;
    field=solid_field(m,elements,nelements,npoints,
		      (a->name[0]=='E')?m->eei:m->stx,a->face);
    if(a->kind==A_SOLID){
      fwrite(field,4,6*npoints,f);
    }else{
      for(p=0;p<npoints;p++){
	float *s=&field[6*p];
	field[p]=(float)sqrt(0.5*((s[0]-s[1])*(s[0]-s[1])+
				  (s[1]-s[2])*(s[1]-s[2])+
				  (s[2]-s[0])*(s[2]-s[0]))+
			     3.*(s[3]*s[3]+s[4]*s[4]+s[5]*s[5]));
      }
      fwrite(field,4,npoints,f);
    }
    SFREE(field);
    return;
  }
  for(i=0;i<nelements;i++){
    e=elements[i];
    nope=node_count(m,e);
    if(a->kind==A_NODE){
      for(j=0;j<nope;j++) nodes[j]=(int32_t)m->kon[m->ipkon[e]+j];
      fwrite(nodes,4,nope,f);
      continue;
    }
    if(a->kind==A_THICKNESS){
      for(j=0;j<nope;j++) out[j]=(float)shell_thickness(m,e,j);
      fwrite(out,4,nope,f);
      continue;
    }
    if(a->kind==A_CONTACT){
      for(j=0;j<nope;j++){
	double *value=&m->contact[6*(m->kon[m->ipkon[e]+j]-1)];
	out[j]=(float)((a->layer<6)?value[a->layer]:
		       sqrt(value[1]*value[1]+value[2]*value[2]));
      }
      fwrite(out,4,nope,f);
      continue;
    }
    if((a->kind==A_DISP)||(a->kind==A_ROT)){
      for(j=0;j<nope;j++){
	node=m->kon[m->ipkon[e]+j]-1;
	for(k=0;k<3;k++)
	  out[3*j+k]=(a->kind==A_DISP)?(float)m->v[mt*node+k+1]:
	    is_shell(m,e)?(float)m->v[mt*node+k+4]:NAN;
      }
      fwrite(out,4,3*nope,f);
      continue;
    }
    if(is_layered(m,e,&nlayer)||!is_shell(m,e)){
      for(j=0;j<nope*a->ncomp;j++) out[j]=NAN;
    }else{
      FORTRAN(mitc_vtu_face,(yi,&face,&e,&nope,m->mi,q));
      for(j=0;j<nope;j++){
	double *s=&q[6*j];
	if(a->kind==A_MISES){
	  out[j]=(float)sqrt(0.5*((s[0]-s[1])*(s[0]-s[1])+
				  (s[1]-s[2])*(s[1]-s[2])+
				  (s[2]-s[0])*(s[2]-s[0]))+
			     3.*(s[3]*s[3]+s[4]*s[4]+s[5]*s[5]));
	}else{
	  for(k=0;k<6;k++) out[6*j+k]=(float)s[k];
	}
      }
    }
    fwrite(out,4,nope*a->ncomp,f);
  }
  for(i=0;i<2*nspiders;i++){
    node=spidernodes[i];
    if(a->kind==A_NODE){
      nodes[0]=(int32_t)(node+1);
      fwrite(nodes,4,1,f);
    }else if((a->kind==A_DISP)||(a->kind==A_ROT)){
      for(k=0;k<3;k++)
        out[k]=(float)m->v[mt*node+k+((a->kind==A_DISP)?1:4)];
      fwrite(out,4,3,f);
    }else{
      for(k=0;k<a->ncomp;k++) out[k]=NAN;
      fwrite(out,4,a->ncomp,f);
    }
  }
  for(i=0;i<nbushes;i++){
    e=bushes[i];
    for(j=0;j<2;j++){
      node=m->kon[m->ipkon[e]+j]-1;
      if(a->kind==A_NODE){
        nodes[0]=(int32_t)(node+1);
        fwrite(nodes,4,1,f);
      }else if((a->kind==A_DISP)||(a->kind==A_ROT)){
        for(k=0;k<3;k++)
          out[k]=(float)m->v[mt*node+k+
                            ((a->kind==A_DISP)?1:4)];
        fwrite(out,4,3,f);
      }else{
        for(k=0;k<a->ncomp;k++) out[k]=NAN;
        fwrite(out,4,a->ncomp,f);
      }
    }
  }
}

static void write_plies(FILE *f,VtuArray *arrays,int narrays,VtuModel *m,
			ITG *elements,ITG nelements,ITG nplies,ITG nspiders,
			ITG nbushes,ITG *criteria,ITG ncriteria){

  /* all plies of an element are recovered together, whereas the file has one
     array after the other: groups of elements are buffered */

  ITG first,number,mi0=m->mi[0],mi2=m->mi[2];
  int k,separate=0,want[3]={0,0,0},ncomp[3]={10,6,4};
  long long point=0,npoints,size[3],at[VTU_CHUNK],most=4;
  float *buffer[3],*urmax=NULL;
  int32_t *urply=NULL,*urmode=NULL,*urcrit=NULL;

  for(k=0;k<narrays;k++){
    if(arrays[k].kind==A_PLY) want[(arrays[k].name[0]=='E')?1:0]=1;
    if(arrays[k].kind>=C_UR) want[2]=1;
    if((arrays[k].kind==C_UR)&&(arrays[k].criterion_slot>0)) separate=1;
  }

  for(first=0;first<nelements;first++)
    if(node_count(m,elements[first])>most) most=node_count(m,elements[first]);

  /* buffer[type][ply][point or element][component] */

  for(k=0;k<3;k++){
    size[k]=(long long)VTU_CHUNK*((k<2)?most:1)*ncomp[k];
    buffer[k]=NULL;
    if(want[k]) NNEW(buffer[k],float,size[k]*(nplies>0?nplies:1)*
                    ((k==2&&separate)?ncriteria+1:1));
  }
  NNEW(urmax,float,VTU_CHUNK);NNEW(urply,int32_t,VTU_CHUNK);
  NNEW(urmode,int32_t,VTU_CHUNK);
  NNEW(urcrit,int32_t,VTU_CHUNK);

  for(first=0;first<nelements;first+=VTU_CHUNK){
    number=(nelements-first<VTU_CHUNK)?nelements-first:VTU_CHUNK;
    npoints=0;
    for(ITG i=0;i<number;i++){
      at[i]=npoints;
      npoints+=node_count(m,elements[first+i]);
    }

#pragma omp parallel
    {
      ITG i,j,l,e,label,nope,nlayer,istrain,layered,*orien,*konl;
      double *st=NULL,*ep=NULL,*q=NULL,*ur=NULL;

      st=(double *)malloc(48*mi2*sizeof(double));
      ep=(double *)malloc(48*mi2*sizeof(double));
      q=(double *)malloc(40*mi2*sizeof(double));
      ur=(double *)malloc(4*mi2*sizeof(double));
      if((st==NULL)||(ep==NULL)||(q==NULL)||(ur==NULL)){
	printf(" *ERROR in elvtu: no memory left\n");
	exit(201);
      }

#pragma omp for schedule(dynamic,16)
      for(i=0;i<number;i++){
	e=elements[first+i];label=e+1;
	konl=&m->kon[m->ipkon[e]];
	nope=node_count(m,e);
	orien=(*m->norien>0)?&m->ielorien[e*mi2]:NULL;
	layered=is_layered(m,e,&nlayer);
	if(layered&&(nlayer>1))
	  FORTRAN(mitc_layer_recover,(&nope,&m->stx[6*mi0*e],m->co,konl,m->mi,
				      &m->ielmat[e*mi2],orien,m->norien,m->orab,
				      &m->thicke[mi2*m->ipkon[e]],&label,st,ep));
	for(istrain=0;istrain<2;istrain++){
	  long long n=(long long)nope*ncomp[istrain];
	  if(!want[istrain]) continue;
	  if(layered)
	    FORTRAN(mitc_vtu_plies,(&m->stx[6*mi0*e],&m->eme[6*mi0*e],st,ep,
				    m->co,konl,&nope,&nlayer,m->mi,orien,
				    m->norien,m->orab,&istrain,q));
	  for(l=0;l<nplies;l++){
	    float *b=&buffer[istrain][l*size[istrain]+at[i]*ncomp[istrain]];
	    for(j=0;j<n;j++) b[j]=(layered&&(l<nlayer))?(float)q[l*n+j]:NAN;
	  }
	}
	if(want[2]){
	  if(is_shell(m,e))
	    FORTRAN(mitc_ur_recover,(&m->stx[6*mi0*e],&m->eme[6*mi0*e],st,ep,
                                     m->co,konl,&nope,
				     &nlayer,m->mi,&m->ielmat[e*mi2],orien,
				     m->norien,m->orab,ur));
	  urmax[i]=NAN;urply[i]=0;urmode[i]=0;
	  urcrit[i]=0;
	  for(l=0;l<nplies;l++){
	    float *b=&buffer[2][l*size[2]+i*4];
	    int known=(l<nlayer)&&(ur[4*l]>=0.);
	    for(j=0;j<4;j++) b[j]=known?(float)ur[4*l+j]:NAN;
	    if(known&&((urply[i]==0)||((float)ur[4*l]>urmax[i]))){
	      urmax[i]=(float)ur[4*l];
	      urply[i]=(int32_t)(l+1);
	      urmode[i]=(int32_t)(ur[4*l+3]+0.5);
	      urcrit[i]=urmode[i]/10;
	    }
	  }
	  if(separate){
            for(ITG c=0;c<ncriteria;c++){
              if(is_shell(m,e))
                FORTRAN(mitc_ur_recover_for,(&m->stx[6*mi0*e],
                    &m->eme[6*mi0*e],st,ep,m->co,konl,&nope,&nlayer,m->mi,
                    &m->ielmat[e*mi2],orien,m->norien,m->orab,&criteria[c],ur));
              for(l=0;l<nplies;l++){
                float *b=&buffer[2][((c+1)*nplies+l)*size[2]+i*4];
                int known=(l<nlayer)&&(ur[4*l]>=0.);
                for(j=0;j<4;j++) b[j]=known?(float)ur[4*l+j]:NAN;
              }
            }
          }
	}
      }
      free(st);free(ep);free(q);free(ur);
    }

    for(k=0;k<narrays;k++){
      VtuArray *a=&arrays[k];
      if(a->kind==A_PLY){
	int type=(a->name[0]=='E')?1:0;
	VTU_SEEK(f,a->start+4*point*ncomp[type]);
	fwrite(&buffer[type][(a->layer-1)*size[type]],4,npoints*ncomp[type],f);
      }else if(a->kind==C_UR){
	VTU_SEEK(f,a->start+16*(long long)first);
	fwrite(&buffer[2][(a->criterion_slot*nplies+a->layer-1)*size[2]],4,4*number,f);
      }else if(a->kind>C_UR){
	VTU_SEEK(f,a->start+4*(long long)first);
	fwrite((a->kind==C_URMAX)?(void *)urmax:
	       (a->kind==C_URMAX_PLY)?(void *)urply:
               (a->kind==C_URMAX_MODE)?(void *)urmode:(void *)urcrit,4,number,f);
      }
    }
    point+=npoints;
  }
  for(k=0;k<narrays;k++){
    VtuArray *a=&arrays[k];
    if(a->kind==A_PLY){
      int type=(a->name[0]=='E')?1:0;
      long long n=(long long)point*ncomp[type];
      float nan=NAN;
      VTU_SEEK(f,a->start+4*n);
      for(first=0;first<2*(nspiders+nbushes)*ncomp[type];first++)
        fwrite(&nan,4,1,f);
    }else if(a->kind==C_UR){
      float nan[4]={NAN,NAN,NAN,NAN};
      VTU_SEEK(f,a->start+16*(long long)nelements);
      for(first=0;first<nspiders+nbushes;first++) fwrite(nan,4,4,f);
    }else if(a->kind>C_UR){
      if(a->kind==C_URMAX){
        float nan=NAN;
        VTU_SEEK(f,a->start+4*(long long)nelements);
        for(first=0;first<nspiders+nbushes;first++) fwrite(&nan,4,1,f);
      }else{
        int32_t zero=0;
        VTU_SEEK(f,a->start+4*(long long)nelements);
        for(first=0;first<nspiders+nbushes;first++) fwrite(&zero,4,1,f);
      }
    }
  }
  for(k=0;k<3;k++) if(buffer[k]!=NULL) SFREE(buffer[k]);
  SFREE(urmax);SFREE(urply);SFREE(urmode);SFREE(urcrit);
}

static void write_mode_legend(FILE *f,ITG *criteria,ITG ncriteria){

  /* names of URMAX_MODE and MODE as field data, "11=PUCK_FT 12=PUCK_FC .." */

  ITG mode;
  int k;
  char name[12],text[32];

  fprintf(f,"      <Array type=\"String\" Name=\"UR_MODES\" "
	  "NumberOfTuples=\"1\" format=\"ascii\">\n");
  for(mode=1;mode<1000;mode++){
    FORTRAN(ply_mode_name,(&mode,name));
    if(name[0]==' ') continue;
    for(k=12;(k>0)&&(name[k-1]==' ');k--);
    snprintf(text,sizeof(text),"%d=%.*s ",(int)mode,k,name);
    for(k=0;text[k]!='\0';k++) fprintf(f,"%d ",text[k]);
  }
  fprintf(f,"0\n      </Array>\n");
  fprintf(f,"      <Array type=\"String\" Name=\"UR_CRITERIA\" "
          "NumberOfTuples=\"1\" format=\"ascii\">\n");
  for(ITG c=0;c<ncriteria;c++){
    char criterion[13];
    criterion_name(criteria[c],criterion);
    snprintf(text,sizeof(text),"%d=%s ",(int)criteria[c],criterion);
    for(k=0;text[k]!='\0';k++) fprintf(f,"%d ",text[k]);
  }
  fprintf(f,"0\n      </Array>\n");
}

static void write_array_header(FILE *f,VtuArray *a,uint64_t *offset,
			       uint64_t npoints){
  static char *ply[2][5]={{"S11","S22","S12","S13","S23"},
			  {"E11","E22","E12","",""}};
  static char *tensor[6]={"XX","YY","ZZ","XY","YZ","XZ"},*vector="XYZ",
    *ratio[4]={"UR","FIBRE","INTERFIBRE","MODE"};
  int k,strain=(a->name[0]=='E');

  fprintf(f,"        <DataArray type=\"%s\" Name=\"%s\" "
	  "NumberOfComponents=\"%d\"",
	  ((a->kind==A_NODE)||(a->kind==C_URMAX_PLY)||(a->kind==C_URMAX_MODE)||
           (a->kind==C_URMAX_CRITERION))?
	  "Int32":"Float32",
	  a->name,a->ncomp);
  for(k=0;k<a->ncomp;k++){
    if(a->kind==A_PLY){
      fprintf(f," ComponentName%d=\"%s_%s\"",k,ply[strain][k%(a->ncomp/2)],
	      (k<a->ncomp/2)?"BOT":"TOP");
    }else if((a->kind==A_FACE)||(a->kind==A_SOLID)){
      fprintf(f," ComponentName%d=\"%s\"",k,tensor[k]);
    }else if(a->kind==C_UR){
      fprintf(f," ComponentName%d=\"%s\"",k,ratio[k]);
    }else if((a->kind==A_DISP)||(a->kind==A_ROT)){
      fprintf(f," ComponentName%d=\"%c\"",k,vector[k]);
    }
  }
  fprintf(f," format=\"appended\" offset=\"%llu\"/>\n",
	  (unsigned long long)*offset);
  *offset+=8+npoints*a->ncomp*4;
}

static void add_array(VtuArray *arrays,int *n,char *name,int kind,int layer,
		      int face,int ncomp){
  strcpy(arrays[*n].name,name);
  arrays[*n].kind=kind;arrays[*n].layer=layer;
  arrays[*n].face=face;arrays[*n].ncomp=ncomp;
  arrays[*n].criterion_slot=0;
  (*n)++;
}

static int select_elements(VtuRequest *r,VtuModel *m,ITG *ne,char *set,
			   ITG *nset,ITG *istartset,ITG *iendset,ITG *ialset,
			   ITG **elements,ITG *nelements,
			   ITG **bushes,ITG *nbushes){
  char *mark=NULL,name[82];
  ITG i,j,k,e;

  NNEW(mark,char,*ne);
  if(r->name[0]=='\0'){
    memset(mark,1,*ne);
  }else{
    memset(name,' ',81);
    memcpy(name,r->name,strlen(r->name));
    name[strlen(r->name)]='E';
    for(i=0;i<*nset;i++) if(memcmp(&set[81*i],name,81)==0) break;
    if(i<*nset){
      for(j=istartset[i]-1;j<iendset[i];j++){
	if(ialset[j]>0){
	  if(ialset[j]<=*ne) mark[ialset[j]-1]=1;
	}else{
	  for(k=ialset[j-2]-ialset[j];k<ialset[j-1];k-=ialset[j])
	    if(k<=*ne) mark[k-1]=1;
	}
      }
    }
  }
  *nelements=0;
  *nbushes=0;
  NNEW(*elements,ITG,*ne);
  NNEW(*bushes,ITG,*ne);
  for(e=0;e<*ne;e++){
    if(mark[e]){
      if(node_count(m,e)>0){
        (*elements)[(*nelements)++]=e;
      }else if(is_ubush(m,e)){
        (*bushes)[(*nbushes)++]=e;
      }
    }
  }
  SFREE(mark);
  return (*nelements+*nbushes)>0;
}

static int write_pvd(VtuRequest *r,char *base){
  char path[300],*file;
  ITG i;
  int failed;
  FILE *f;

  /* rewritten at every frame: complete at any moment of the calculation */

  snprintf(path,sizeof(path),"%s.pvd",base);
  if((f=fopen(path,"wb"))==NULL){
    printf(" *ERROR in elvtu: cannot open %s\n\n",path);
    return 0;
  }
  file=base;
  for(i=0;base[i]!='\0';i++) if((base[i]=='/')||(base[i]=='\\')) file=&base[i+1];
  fprintf(f,"<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" "
	  "version=\"0.1\" byte_order=\"LittleEndian\">\n  <Collection>\n");
  for(i=0;i<r->nframes;i++){
    fprintf(f,"    <DataSet timestep=\"%.10g\" part=\"0\" file=\"%s.%d.vtu\"/>\n",
	    r->times[i],file,(int)(i+1));
  }
  fprintf(f,"  </Collection>\n</VTKFile>\n");
  failed=(ferror(f)!=0);
  if(fclose(f)!=0) failed=1;
  if(failed){
    printf(" *ERROR in elvtu: writing %s failed\n\n",path);
    return 0;
  }
  return 1;
}

static double beam_norm3(double a[3]){
  return sqrt(a[0]*a[0]+a[1]*a[1]+a[2]*a[2]);
}

static void beam_cross3(double a[3],double b[3],double c[3]){
  c[0]=a[1]*b[2]-a[2]*b[1];
  c[1]=a[2]*b[0]-a[0]*b[2];
  c[2]=a[0]*b[1]-a[1]*b[0];
}

static void beam_stress(double resultant[6],double radius,double y,double z,
                        double stress[6]){
  FORTRAN(beam_circular_stress,(resultant,&radius,&y,&z,stress));
}

/* Beams have their own dataset: unsupported sections are centerline cells;
   circular B32 elements are two 12-wedge fans with stress on every point. */
static int write_beam_vtu(VtuRequest *r,VtuModel *m,ITG *beams,ITG nbeams,
                          double *forces,double *time,ITG *istep,ITG *iinc,
                          ITG *mode,char *base){
  char path[300],beambase[280];
  ITG i,j,k,e,nsource,npoints=0,ncells=0,point=0,cell=0;
  ITG connectivity_offset=0;
  ITG *point_node=NULL,*connect=NULL,*types=NULL,*cell_element=NULL;
  ITG *offsets=NULL;
  float *xyz=NULL,*disp=NULL,*stress=NULL,*mises=NULL;
  int has_stress=0,failed=0;
  FILE *f=NULL;
  double axis[3],u[3],w[3],ref[3],norm,radius,resultant[6],s[6],vm;
  ITG frame=r->nbeamframes+1,mt=m->mi[1]+1;

  for(i=0;i<nbeams;i++){
    e=beams[i];
    if(is_circular_b32(m,e)){
      npoints+=39;
      ncells+=24;
      if(r->labels&(VTU_STRESS|VTU_SBEAM)) has_stress=1;
    }else{
      nsource=(strncmp(&m->lakon[8*e],"C3D20",5)==0)?3:2;
      npoints+=nsource;
      ncells++;
    }
  }
  NNEW(point_node,ITG,npoints);
  NNEW(connect,ITG,6*ncells);
  NNEW(types,ITG,ncells);
  NNEW(cell_element,ITG,ncells);
  NNEW(offsets,ITG,ncells);
  NNEW(xyz,float,3*npoints);
  NNEW(disp,float,3*npoints);
  NNEW(stress,float,6*npoints);
  NNEW(mises,float,npoints);
  for(i=0;i<6*npoints;i++) stress[i]=NAN;
  for(i=0;i<npoints;i++) mises[i]=NAN;

  for(i=0;i<nbeams;i++){
    e=beams[i];
    nsource=(strncmp(&m->lakon[8*e],"C3D20",5)==0)?3:2;
    if(!is_circular_b32(m,e)){
      for(j=0;j<nsource;j++){
        ITG node=beam_center_node(m,e,j);
        point_node[point]=node;
        for(k=0;k<3;k++){
          xyz[3*point+k]=(float)m->co[3*node+k];
          disp[3*point+k]=(float)m->v[mt*node+k+1];
        }
        point++;
      }
      for(j=0;j<nsource;j++) connect[6*cell+j]=point-nsource+j;
      types[cell]=(nsource==3)?21:3;
      cell_element[cell++]=e+1;
      connectivity_offset+=nsource;
      offsets[cell-1]=connectivity_offset;
      continue;
    }

    {
      ITG start=point;
      ITG center[3];
      double centerco[3][3];
      double section[3],axisnorm;
      radius=0.5*m->thicke[(size_t)m->mi[2]*(size_t)m->ipkon[e]];
      if(!(radius>0.0)) radius=0.0;
      for(j=0;j<3;j++){
        center[j]=beam_center_node(m,e,j);
        for(k=0;k<3;k++) centerco[j][k]=m->co[3*center[j]+k];
      }
      for(k=0;k<3;k++) axis[k]=centerco[2][k]-centerco[0][k];
      axisnorm=beam_norm3(axis);
      if(axisnorm>0.0) for(k=0;k<3;k++) axis[k]/=axisnorm;
      else {axis[0]=1.0;axis[1]=0.0;axis[2]=0.0;}
      /* Section axes e1 (u) and e2 (w) as in the section forces of
         map3dto1d2d: corner nodes 1, 5, 8, 4 of the expanded element
         at its first end, e1 = x1+x4-x5-x8, e2 = x8+x4-x1-x5. The
         corner nodes lie on the diagonals of the section. */
      {
        ITG c1=m->kon[m->ipkon[e]]-1,c5=m->kon[m->ipkon[e]+4]-1,
          c8=m->kon[m->ipkon[e]+7]-1,c4=m->kon[m->ipkon[e]+3]-1;
        for(k=0;k<3;k++){
          section[k]=m->co[3*c1+k]+m->co[3*c4+k]-m->co[3*c5+k]-
            m->co[3*c8+k];
          ref[k]=m->co[3*c8+k]+m->co[3*c4+k]-m->co[3*c1+k]-
            m->co[3*c5+k];
        }
      }
      norm=section[0]*axis[0]+section[1]*axis[1]+section[2]*axis[2];
      for(k=0;k<3;k++) u[k]=section[k]-norm*axis[k];
      norm=beam_norm3(u);
      if(norm<1.e-12){
        ref[0]=0.;ref[1]=0.;ref[2]=1.;
        if(fabs(axis[2])>0.9){ref[0]=0.;ref[1]=1.;ref[2]=0.;}
        beam_cross3(axis,ref,u);
        norm=beam_norm3(u);
        beam_cross3(axis,u,ref);
      }
      for(k=0;k<3;k++) u[k]/=norm;
      norm=ref[0]*axis[0]+ref[1]*axis[1]+ref[2]*axis[2];
      for(k=0;k<3;k++) w[k]=ref[k]-norm*axis[k];
      norm=ref[0]*u[0]+ref[1]*u[1]+ref[2]*u[2];
      for(k=0;k<3;k++) w[k]-=norm*u[k];
      norm=beam_norm3(w);
      for(k=0;k<3;k++) w[k]/=norm;

      for(j=0;j<3;j++){
        point_node[point]=center[j];
        for(k=0;k<3;k++){
          xyz[3*point+k]=(float)centerco[j][k];
          disp[3*point+k]=(float)m->v[mt*center[j]+k+1];
        }
        point++;
        for(ITG q=0;q<12;q++){
          double theta=2.0*3.14159265358979323846*q/12.0;
          ITG pnode=center[j];
          point_node[point]=pnode;
          for(k=0;k<3;k++){
            xyz[3*point+k]=(float)(centerco[j][k]+radius*
              (cos(theta)*u[k]+sin(theta)*w[k]));
            disp[3*point+k]=(float)m->v[mt*pnode+k+1];
          }
          point++;
        }
        if(has_stress){
          double local[6];
          for(k=0;k<6;k++) resultant[k]=forces[6*(size_t)center[j]+k];
          local[0]=resultant[2];local[1]=resultant[0];
          local[2]=resultant[1];local[3]=resultant[3];
          local[4]=resultant[5];local[5]=resultant[4];
          for(ITG q=0;q<13;q++){
            double y=0.0,z=0.0;
            ITG p=start+j*13+q;
            if(q>0){
              double theta=2.0*3.14159265358979323846*(q-1)/12.0;
              y=radius*cos(theta);z=radius*sin(theta);
            }
            beam_stress(local,radius,y,z,s);
            vm=sqrt(0.5*((s[0]-s[1])*(s[0]-s[1])+
                         (s[1]-s[2])*(s[1]-s[2])+
                         (s[2]-s[0])*(s[2]-s[0]))+
                     3.0*(s[3]*s[3]+s[4]*s[4]+s[5]*s[5]));
            /* local axes (beam axis, e1, e2) to global; VTK order
               xx,yy,zz,xy,yz,xz as for the solid elements */
            {
              double q[3][3],sl[3][3],sg[3][3];
              ITG a,b,c,d;
              for(k=0;k<3;k++){q[k][0]=axis[k];q[k][1]=u[k];q[k][2]=w[k];}
              sl[0][0]=s[0];sl[1][1]=s[1];sl[2][2]=s[2];
              sl[0][1]=sl[1][0]=s[3];sl[0][2]=sl[2][0]=s[4];
              sl[1][2]=sl[2][1]=s[5];
              for(a=0;a<3;a++) for(b=0;b<3;b++){
                sg[a][b]=0.0;
                for(c=0;c<3;c++) for(d=0;d<3;d++)
                  sg[a][b]+=q[a][c]*sl[c][d]*q[b][d];
              }
              stress[6*p+0]=(float)sg[0][0];stress[6*p+1]=(float)sg[1][1];
              stress[6*p+2]=(float)sg[2][2];stress[6*p+3]=(float)sg[0][1];
              stress[6*p+4]=(float)sg[1][2];stress[6*p+5]=(float)sg[0][2];
            }
            mises[p]=(float)vm;
          }
        }
      }
      for(j=0;j<2;j++) for(ITG q=0;q<12;q++){
        ITG qn=(q+1)%12;
        connect[6*cell+0]=start+j*13;
        connect[6*cell+1]=start+j*13+1+q;
        connect[6*cell+2]=start+j*13+1+qn;
        connect[6*cell+3]=start+(j+1)*13;
        connect[6*cell+4]=start+(j+1)*13+1+q;
        connect[6*cell+5]=start+(j+1)*13+1+qn;
        types[cell]=13;
        cell_element[cell]=e+1;
        connectivity_offset+=6;
        offsets[cell]=connectivity_offset;
        cell++;
      }
    }
  }

  snprintf(beambase,sizeof(beambase),"%s_beams",base);
  snprintf(path,sizeof(path),"%s.%d.vtu",beambase,(int)frame);
  f=fopen(path,"wb");
  if(f==NULL){
    printf(" *ERROR in elvtu: cannot open %s\n\n",path);
    failed=1;
    goto cleanup;
  }
  fprintf(f,"<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" version=\"1.0\" byte_order=\"LittleEndian\">\n<UnstructuredGrid><FieldData><DataArray type=\"Float64\" Name=\"TimeValue\" NumberOfTuples=\"1\" format=\"ascii\">%.10g</DataArray><DataArray type=\"Int32\" Name=\"STEP\" NumberOfTuples=\"1\" format=\"ascii\">%d</DataArray><DataArray type=\"Int32\" Name=\"%s\" NumberOfTuples=\"1\" format=\"ascii\">%d</DataArray>",*time,(int)*istep,(*mode>=0)?"MODE":"INCREMENT",(int)((*mode>=0)?*mode+1:*iinc));
  if(r->labels&VTU_PART) write_part_names(f);
  fprintf(f,"</FieldData>\n");
  fprintf(f,"<Piece NumberOfPoints=\"%d\" NumberOfCells=\"%d\"><PointData Vectors=\"U\"><DataArray type=\"Float32\" Name=\"U\" NumberOfComponents=\"3\" format=\"ascii\">",(int)npoints,(int)ncells);
  for(i=0;i<npoints;i++) fprintf(f," %.8g %.8g %.8g",disp[3*i],disp[3*i+1],disp[3*i+2]);
  fprintf(f,"</DataArray><DataArray type=\"Int32\" Name=\"NODE\" format=\"ascii\">");
  for(i=0;i<npoints;i++) fprintf(f," %d",(int)point_node[i]+1);
  fprintf(f,"</DataArray>");
  if(has_stress){
    fprintf(f,"<DataArray type=\"Float32\" Name=\"S\" NumberOfComponents=\"6\" ComponentName0=\"XX\" ComponentName1=\"YY\" ComponentName2=\"ZZ\" ComponentName3=\"XY\" ComponentName4=\"YZ\" ComponentName5=\"XZ\" format=\"ascii\">");
    for(i=0;i<npoints;i++) fprintf(f," %.8g %.8g %.8g %.8g %.8g %.8g",stress[6*i],stress[6*i+1],stress[6*i+2],stress[6*i+3],stress[6*i+4],stress[6*i+5]);
    fprintf(f,"</DataArray><DataArray type=\"Float32\" Name=\"S_MISES\" format=\"ascii\">");
    for(i=0;i<npoints;i++) fprintf(f," %.8g",mises[i]);
    fprintf(f,"</DataArray>");
  }
  fprintf(f,"</PointData><CellData><DataArray type=\"Int32\" Name=\"ELEMENT\" format=\"ascii\">");
  for(i=0;i<ncells;i++) fprintf(f," %d",(int)cell_element[i]);
  if(r->labels&VTU_PART){
    fprintf(f,"</DataArray><DataArray type=\"Int32\" Name=\"part_id\" format=\"ascii\">");
    for(i=0;i<ncells;i++) fprintf(f," %d",(int)part_number(cell_element[i]-1));
  }
  fprintf(f,"</DataArray></CellData><Points><DataArray type=\"Float32\" NumberOfComponents=\"3\" format=\"ascii\">");
  for(i=0;i<npoints;i++) fprintf(f," %.8g %.8g %.8g",xyz[3*i],xyz[3*i+1],xyz[3*i+2]);
  fprintf(f,"</DataArray></Points><Cells><DataArray type=\"Int32\" Name=\"connectivity\" format=\"ascii\">");
  for(i=0;i<ncells;i++) for(j=0;j<(types[i]==13?6:(types[i]==21?3:2));j++) fprintf(f," %d",(int)connect[6*i+j]);
  fprintf(f,"</DataArray><DataArray type=\"Int32\" Name=\"offsets\" format=\"ascii\">");
  for(i=0;i<ncells;i++) fprintf(f," %d",(int)offsets[i]);
  fprintf(f,"</DataArray><DataArray type=\"UInt8\" Name=\"types\" format=\"ascii\">");
  for(i=0;i<ncells;i++) fprintf(f," %d",(int)types[i]);
  fprintf(f,"</DataArray></Cells></Piece></UnstructuredGrid></VTKFile>\n");
  if(ferror(f)) failed=1;
  if(fclose(f)!=0) failed=1;
  f=NULL;
  if(failed){remove(path);goto cleanup;}
  RENEW(r->beam_times,double,r->nbeamframes+1);
  r->beam_times[r->nbeamframes++]=*time;
  {
    VtuRequest beam_request=*r;
    beam_request.times=r->beam_times;
    beam_request.nframes=r->nbeamframes;
    if(!write_pvd(&beam_request,beambase)) failed=1;
  }
cleanup:
  if(f!=NULL) fclose(f);
  SFREE(point_node);SFREE(connect);SFREE(types);SFREE(cell_element);
  SFREE(offsets);SFREE(xyz);SFREE(disp);SFREE(stress);SFREE(mises);
  return !failed;
}

void elvtu(double *co,double *v,double *vold,double *stx,double *eme,double *eei,ITG *nk,
	   ITG *nmpc,ITG *ipompc,ITG *nodempc,char *labmpc,
	   ITG *kon,ITG *ipkon,
	   char *lakon,ITG *ne,ITG *mi,ITG *ielmat,ITG *ielorien,ITG *norien,
	   double *orab,double *thicke,ITG *nelcon,char *set,ITG *nset,ITG *istartset,
	   ITG *iendset,ITG *ialset,char *jobnamec,double *time,ITG *istep,
	   ITG *iinc,ITG *mode,ITG *ielprop,double *prop,double *cdn,
	   ITG *mortar,ITG *necontact,ITG *islavnode,ITG *nslavnode,ITG *ntie){

  /* ne is the number of elements that can be written, necontact also counts
     the contact elements behind them */

  char base[250],path[300],name[48];
  int narrays,npoint_arrays,k,ratios,solid_results;
  int32_t *ints=NULL;
  ITG i,j,l,n,e,nelements,*elements=NULL,nbushes,*bushes=NULL;
  ITG nbeams,*beams=NULL;
  ITG nlayer,nplies,nurplies,noutput,nope,nsection,nshells,
    *spidernodes=NULL,nspiders,ncells;
  ITG *criteria=NULL,ncriteria;
  ITG *beam_inum=NULL,beam_nfield=6,beam_ndim=6,beam_iorienloc=0,
    beam_iforce=0;
  double *beam_forces=NULL;
  int beam_forces_owned=0;
  char beam_cflag='M';
  double *beam_disp=NULL;
  static int told=0;
  uint64_t npoints,offset,bytes;
  float x[3];
  FILE *f;
  VtuRequest *r;
  VtuArray *arrays=NULL;
  VtuModel m={co,v,stx,eme,eei,orab,thicke,kon,ipkon,mi,ielmat,ielorien,norien,
	      nelcon,nmpc,ipompc,nodempc,labmpc,lakon,*nk,*ne,NULL};

  for(n=0;n<nrequests;n++) if(requests[n].labels&(VTU_CSTR|VTU_CDIS)) break;
  if(n<nrequests)
    m.contact=contact_values(&m,*necontact,cdn,*mortar,islavnode,nslavnode,
			     *ntie,*mode);

  for(n=0;n<nrequests;n++){
    r=&requests[n];
    if(r->labels==0) continue;

    if(!select_elements(r,&m,ne,set,nset,istartset,iendset,ialset,&elements,
			&nelements,&bushes,&nbushes)){
      printf(" *WARNING in elvtu: no supported elements for *EL VTU%s%s\n\n",
	     (r->name[0]=='\0')?"":", ELSET=",r->name);
      SFREE(elements);SFREE(bushes);
      r->labels=0;
      continue;
    }

    NNEW(beams,ITG,nelements);
    nbeams=0;
    j=0;
    for(i=0;i<nelements;i++){
      e=elements[i];
      if(is_expanded_beam(&m,e)) beams[nbeams++]=e;
      else elements[j++]=e;
    }
    nelements=j;

    for(i=0;(i<132)&&(jobnamec[i]!='\0')&&(jobnamec[i]!=' ');i++)
      base[i]=jobnamec[i];
    snprintf(&base[i],sizeof(base)-i,"_%s",
	     (r->name[0]=='\0')?"elements":r->name);

    if(nbeams>0){
      int has_circle=0;
      for(i=0;i<nbeams;i++)
        if(is_circular_b32(&m,beams[i])&&
           (r->labels&(VTU_STRESS|VTU_SBEAM))) has_circle=1;
      if(has_circle){
        if((beam_force_cache!=NULL)&&(beam_force_cache_nk==*nk)&&
           (fabs(beam_force_cache_time-*time)<=
            1.e-10*fmax(1.0,fabs(*time)))){
          beam_forces=beam_force_cache;
        }else{
          NNEW(beam_forces,double,6*(*nk));
          NNEW(beam_inum,ITG,*nk);
          beam_forces_owned=1;
          beam_disp=vold;
          if(deformed_sections==0) NNEW(beam_disp,double,(mi[1]+1)**nk);
          FORTRAN(extrapolate,(stx,beam_forces,ipkon,beam_inum,kon,lakon,
                   &beam_nfield,nk,ne,mi,&beam_ndim,orab,ielorien,co,
                   &beam_iorienloc,&beam_cflag,beam_disp,&beam_iforce,ielmat,
                   thicke,ielprop,prop));
          if(deformed_sections==0) SFREE(beam_disp);
        }
      }
      if(!write_beam_vtu(r,&m,beams,nbeams,beam_forces,time,istep,iinc,
                         mode,base)) r->labels=0;
      if(beam_forces_owned) SFREE(beam_forces);
      SFREE(beam_inum);
    }

    if((nelements+nbushes)==0){
      SFREE(beams);SFREE(elements);SFREE(bushes);
      continue;
    }

    npoints=0;nplies=0;nurplies=0;nsection=0;nshells=0;
    for(i=0;i<nelements;i++){
      e=elements[i];
      npoints+=node_count(&m,e);
      if(!is_shell(&m,e)) continue;
      nshells++;
      if(is_layered(&m,e,&nlayer)){
	if(nlayer>nplies) nplies=nlayer;
      }else nsection++;
      if(nlayer>nurplies) nurplies=nlayer;
    }

    /* every element has every array: empty ply values of solids */

    if((nplies>0)&&(nshells<nelements)&&(told==0)){
      double waste=0.;
      for(i=0;i<nelements;i++)
	if(!is_shell(&m,elements[i])) waste+=node_count(&m,elements[i]);
      waste*=4.*nplies*(((r->labels&VTU_STRESS)?10:0)+
			((r->labels&VTU_STRAIN)?6:0));
      if(waste>1.e9){
	printf(" *INFO in elvtu: %.1f GB of every .vtu file are empty ply values of solids;\n"
	       "        requesting shells and solids with separate element sets avoids this\n\n",
	       waste/1.e9);
	told=1;
      }
    }
    nspiders=rigid_spiders(&m,elements,nelements,&spidernodes);
    npoints+=2*(uint64_t)(nspiders+nbushes);
    ncells=nelements+nspiders+nbushes;
    solid_results=(nshells<nelements)||((nbushes>0)&&(nelements==0));

    noutput=(nplies>nurplies)?nplies:nurplies;
    criteria=NULL;ncriteria=0;
    if((*mode<0)&&(r->labels&(VTU_UR|VTU_URMAX))){
      for(i=0;i<nelements;i++){
        e=elements[i];
        if(!is_shell(&m,e)) continue;
        for(l=0;l<mi[2];l++){
          ITG material=ielmat[e*mi[2]+l];
          if(material<=0) break;
          append_material_criteria(material,&criteria,&ncriteria);
        }
      }
    }
    NNEW(arrays,VtuArray,30+(3+ncriteria)*noutput);
    narrays=0;
    add_array(arrays,&narrays,"U",A_DISP,0,0,3);
    if((nshells>0)||(nbushes>0))
      add_array(arrays,&narrays,"ROTATION",A_ROT,0,0,3);
    add_array(arrays,&narrays,"NODE",A_NODE,0,0,1);
    add_array(arrays,&narrays,"THICKNESS",A_THICKNESS,0,0,1);
    if((r->labels&VTU_STRESS)&&solid_results){
      add_array(arrays,&narrays,"S",A_SOLID,0,0,6);
      add_array(arrays,&narrays,"S_MISES",A_SOLID_MISES,0,0,1);
      add_array(arrays,&narrays,"S_AVG",A_SOLID,0,1,6);
      add_array(arrays,&narrays,"S_AVG_MISES",A_SOLID_MISES,0,1,1);
    }
    if((r->labels&VTU_STRAIN)&&solid_results){
      add_array(arrays,&narrays,"E",A_SOLID,0,0,6);
      add_array(arrays,&narrays,"E_AVG",A_SOLID,0,1,6);
    }
    if((r->labels&VTU_STRESS)&&(nsection>0)){
      add_array(arrays,&narrays,"S_BOT",A_FACE,0,1,6);
      add_array(arrays,&narrays,"S_TOP",A_FACE,0,2,6);
      add_array(arrays,&narrays,"S_BOT_MISES",A_MISES,0,1,1);
      add_array(arrays,&narrays,"S_TOP_MISES",A_MISES,0,2,1);
    }
    if((r->labels&VTU_STRAIN)&&(nsection>0)){
      add_array(arrays,&narrays,"E_BOT",A_FACE,0,1,6);
      add_array(arrays,&narrays,"E_TOP",A_FACE,0,2,6);
    }
    for(l=1;l<=nplies;l++){
      if(r->labels&VTU_STRESS){
	snprintf(name,sizeof(name),"S_PLY%03d",(int)l);
	add_array(arrays,&narrays,name,A_PLY,(int)l,0,10);
      }
      if(r->labels&VTU_STRAIN){
	snprintf(name,sizeof(name),"E_PLY%03d",(int)l);
	add_array(arrays,&narrays,name,A_PLY,(int)l,0,6);
      }
    }

    /* contact: nodal values, layer is the component in contact_values,
       6 the magnitude of the slip */

    if((m.contact!=NULL)&&(r->labels&(VTU_CSTR|VTU_CDIS))){
      if(r->labels&VTU_CSTR){
	add_array(arrays,&narrays,"CPRESS",A_CONTACT,3,0,1);
	add_array(arrays,&narrays,"CSHEAR1",A_CONTACT,4,0,1);
	add_array(arrays,&narrays,"CSHEAR2",A_CONTACT,5,0,1);
      }
      if(r->labels&VTU_CDIS){
	add_array(arrays,&narrays,"COPEN",A_CONTACT,0,0,1);
	add_array(arrays,&narrays,"CSLIP1",A_CONTACT,1,0,1);
	add_array(arrays,&narrays,"CSLIP2",A_CONTACT,2,0,1);
	add_array(arrays,&narrays,"CSLIP",A_CONTACT,6,0,1);
      }
      if(!r->told_contact){
	int found=0;
	for(i=0;(i<nelements)&&!found;i++){
	  e=elements[i];
	  for(j=0;j<node_count(&m,e);j++)
	    if(!isnan(m.contact[6*(kon[ipkon[e]+j]-1)+3])){found=1;break;}
	}
	if(!found){
	  printf(" *INFO in elvtu: no contact results in the elements of *EL VTU%s%s;\n"
		 "        they exist at slave nodes only, all other values are NaN\n\n",
		 (r->name[0]=='\0')?"":", ELSET=",r->name);
	  r->told_contact=1;
	}
      }
    }

    npoint_arrays=narrays;

    /* utilization ratios: per element, not for eigenmodes */

    ratios=(*mode<0)&&(nurplies>0);
    if((r->labels&VTU_URMAX)&&ratios){
      add_array(arrays,&narrays,"URMAX",C_URMAX,0,0,1);
      add_array(arrays,&narrays,"URMAX_PLY",C_URMAX_PLY,0,0,1);
      add_array(arrays,&narrays,"URMAX_MODE",C_URMAX_MODE,0,0,1);
      add_array(arrays,&narrays,"URMAX_CRITERION",C_URMAX_CRITERION,0,0,1);
    }
    if((r->labels&VTU_UR)&&ratios){
      for(l=1;l<=nurplies;l++){
	snprintf(name,sizeof(name),"UR_PLY%03d",(int)l);
	add_array(arrays,&narrays,name,C_UR,(int)l,0,4);
        for(ITG c=0;c<ncriteria;c++){
          char criterion[13];
          criterion_name(criteria[c],criterion);
          snprintf(name,sizeof(name),"UR_PLY%03d_%s",(int)l,criterion);
          add_array(arrays,&narrays,name,C_UR,(int)l,0,4);
          arrays[narrays-1].criterion_slot=c+1;
        }
      }
    }

    snprintf(path,sizeof(path),"%s.%d.vtu",base,(int)(r->nframes+1));
    if((f=fopen(path,"wb"))==NULL){
      printf(" *ERROR in elvtu: cannot open %s\n\n",path);
      SFREE(elements);SFREE(arrays);
      SFREE(criteria);
      r->labels=0;
      continue;
    }

    offset=0;
    fprintf(f,"<?xml version=\"1.0\"?>\n<VTKFile type=\"UnstructuredGrid\" "
	    "version=\"1.0\" byte_order=\"LittleEndian\" "
	    "header_type=\"UInt64\">\n  <UnstructuredGrid>\n"
	    "    <FieldData>\n"
	    "      <DataArray type=\"Float64\" Name=\"TimeValue\" "
	    "NumberOfTuples=\"1\" format=\"ascii\">%.10g</DataArray>\n"
	    "      <DataArray type=\"Int32\" Name=\"STEP\" "
	    "NumberOfTuples=\"1\" format=\"ascii\">%d</DataArray>\n"
	    "      <DataArray type=\"Int32\" Name=\"%s\" "
	    "NumberOfTuples=\"1\" format=\"ascii\">%d</DataArray>\n",*time,(int)*istep,
	    (*mode>=0)?"MODE":"INCREMENT",(int)((*mode>=0)?*mode+1:*iinc));
    if(narrays>npoint_arrays) write_mode_legend(f,criteria,ncriteria);
    if(r->labels&VTU_PART) write_part_names(f);
    fprintf(f,"    </FieldData>\n    <Piece NumberOfPoints=\"%llu\" NumberOfCells=\"%lld\">\n"
	    "      <PointData Vectors=\"U\">\n",(unsigned long long)npoints,
	    (long long)ncells);
    for(k=0;k<npoint_arrays;k++)
      write_array_header(f,&arrays[k],&offset,npoints);
    fprintf(f,"      </PointData>\n      <CellData>\n");
    for(k=npoint_arrays;k<narrays;k++)
	write_array_header(f,&arrays[k],&offset,ncells);
    fprintf(f,"        <DataArray type=\"Int32\" Name=\"ELEMENT\" "
	    "format=\"appended\" offset=\"%llu\"/>\n",(unsigned long long)offset);
    offset+=8+4*(uint64_t)ncells;
    fprintf(f,"        <DataArray type=\"Int32\" Name=\"NPLIES\" "
	    "format=\"appended\" offset=\"%llu\"/>\n",(unsigned long long)offset);
    offset+=8+4*(uint64_t)ncells;
    if(r->labels&VTU_PART){
      fprintf(f,"        <DataArray type=\"Int32\" Name=\"part_id\" "
	      "format=\"appended\" offset=\"%llu\"/>\n",(unsigned long long)offset);
      offset+=8+4*(uint64_t)ncells;
    }
    fprintf(f,"      </CellData>\n      <Points>\n"
	    "        <DataArray type=\"Float32\" NumberOfComponents=\"3\" "
	    "format=\"appended\" offset=\"%llu\"/>\n      </Points>\n"
	    "      <Cells>\n",(unsigned long long)offset);
    offset+=8+12*npoints;
    fprintf(f,"        <DataArray type=\"Int64\" Name=\"connectivity\" "
	    "format=\"appended\" offset=\"%llu\"/>\n",(unsigned long long)offset);
    offset+=8+8*npoints;
    fprintf(f,"        <DataArray type=\"Int64\" Name=\"offsets\" "
	    "format=\"appended\" offset=\"%llu\"/>\n",(unsigned long long)offset);
    offset+=8+8*(uint64_t)ncells;
    fprintf(f,"        <DataArray type=\"UInt8\" Name=\"types\" "
	    "format=\"appended\" offset=\"%llu\"/>\n      </Cells>\n"
	    "    </Piece>\n  </UnstructuredGrid>\n"
	    "  <AppendedData encoding=\"raw\">\n_",(unsigned long long)offset);

    for(k=0;k<narrays;k++)
      write_point_array(f,&arrays[k],&m,elements,nelements,
			spidernodes,nspiders,bushes,nbushes,
			(k<npoint_arrays)?npoints:(uint64_t)ncells);

    NNEW(ints,int32_t,ncells);
    bytes=4*(uint64_t)ncells;
    for(i=0;i<nelements;i++) ints[i]=(int32_t)(elements[i]+1);
    for(i=0;i<nspiders;i++) ints[nelements+i]=-1;
    for(i=0;i<nbushes;i++) ints[nelements+nspiders+i]=(int32_t)(bushes[i]+1);
    fwrite(&bytes,8,1,f);fwrite(ints,4,ncells,f);
    for(i=0;i<nelements;i++){
      is_layered(&m,elements[i],&nlayer);
      ints[i]=(int32_t)nlayer;
    }
    for(i=nelements;i<ncells;i++) ints[i]=0;
    fwrite(&bytes,8,1,f);fwrite(ints,4,ncells,f);
    if(r->labels&VTU_PART){
      for(i=0;i<nelements;i++) ints[i]=(int32_t)part_number(elements[i]);
      for(i=0;i<nbushes;i++)
	ints[nelements+nspiders+i]=(int32_t)part_number(bushes[i]);
      fwrite(&bytes,8,1,f);fwrite(ints,4,ncells,f);
    }
    SFREE(ints);

    bytes=12*npoints;
    fwrite(&bytes,8,1,f);
    for(i=0;i<nelements;i++){
      e=elements[i];
      nope=node_count(&m,e);
      for(j=0;j<nope;j++){
	for(k=0;k<3;k++) x[k]=(float)co[3*(kon[ipkon[e]+j]-1)+k];
	fwrite(x,4,3,f);
      }
    }
    for(i=0;i<2*nspiders;i++){
      for(k=0;k<3;k++) x[k]=(float)co[3*spidernodes[i]+k];
      fwrite(x,4,3,f);
    }
    for(i=0;i<nbushes;i++)
      for(j=0;j<2;j++){
        ITG node=kon[ipkon[bushes[i]]+j]-1;
        for(k=0;k<3;k++) x[k]=(float)co[3*node+k];
        fwrite(x,4,3,f);
      }

    bytes=8*npoints;
    fwrite(&bytes,8,1,f);
    for(uint64_t p=0;p<npoints;p++) fwrite(&p,8,1,f);
    bytes=8*(uint64_t)ncells;
    fwrite(&bytes,8,1,f);
    offset=0;
    for(i=0;i<nelements;i++){
      offset+=node_count(&m,elements[i]);
      fwrite(&offset,8,1,f);
    }
    for(i=0;i<nspiders+nbushes;i++){
      offset+=2;
      fwrite(&offset,8,1,f);
    }
    bytes=(uint64_t)ncells;
    fwrite(&bytes,8,1,f);
    for(i=0;i<nelements;i++){

      /* VTK types; the nodes of the solids are in the same order */

      k=node_count(&m,elements[i]);
      if(is_shell(&m,elements[i])) k=(k==4)?9:5;
      else k=(k==4)?10:(k==6)?13:(k==8)?12:(k==10)?24:(k==15)?26:25;
      fputc(k,f);
    }
    for(i=0;i<nspiders+nbushes;i++)
      fputc(3,f); /* VTK line: rigid spider or UBUSH connector */

    fprintf(f,"\n  </AppendedData>\n</VTKFile>\n");
    if((nplies>0)||(ratios&&(r->labels&(VTU_UR|VTU_URMAX))))
      write_plies(f,arrays,narrays,&m,elements,nelements,noutput,nspiders,
                  nbushes,criteria,ncriteria);
    k=ferror(f);
    if((fclose(f)!=0)||(k!=0)){
      printf(" *ERROR in elvtu: writing %s failed (disk full?)\n\n",path);
      remove(path);
    }else{
      RENEW(r->times,double,r->nframes+1);
      r->times[r->nframes++]=*time;
      if(!write_pvd(r,base)) r->labels=0;
    }
    SFREE(spidernodes);
    SFREE(elements);SFREE(bushes);SFREE(beams);SFREE(arrays);
    SFREE(criteria);
  }
  SFREE(m.contact);
}
