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

/* *EL VTU: element results of the native S3 and S4 shells for ParaView.
   Every element has its own copy of its nodes, so that values extrapolated
   from the section points are neither averaged between elements nor mixed
   between layups. One file per element set and output time, and a .pvd file
   per element set with the time series. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <math.h>
#include "CalculiX.h"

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

typedef struct{
  char name[82];       /* element set, empty for all native shells */
  ITG labels;          /* requested results, 0: inactive */
  ITG nframes;
  double *times;       /* time of each frame */
}VtuRequest;

static VtuRequest *requests=NULL;
static ITG nrequests=0,request_step=0;

/* The results contain a strain record per composite element, not the layers;
   these are recovered at output with the material data of the last call of
   results() */

static double *mat_elcon=NULL;
static ITG *mat_nelcon=NULL,*mat_ncmat_=NULL,*mat_ntmat_=NULL;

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

void FORTRAN(mitc_ur_recover,(double *stxe,double *st,double *co,ITG *konl,
			      ITG *nope,ITG *nlayer,ITG *mi,ITG *ielmat,
			      ITG *ielorien,ITG *norien,double *orab,
			      double *ur)){
  FORTRAN(mitc_ply_utilization,(stxe,st,co,konl,nope,nlayer,mi,ielmat,ielorien,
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

/* the arrays of a file are described first, because their positions precede
   the data; then they are written one after the other */

typedef struct{
  char name[24];
  int kind,layer,face,ncomp;
  long long start;     /* position of the values in the file */
}VtuArray;

enum{A_DISP,A_ROT,A_NODE,A_PLY,A_FACE,A_MISES,
     C_UR,C_URMAX,C_URMAX_PLY,C_URMAX_MODE};      /* C_: value per element */

typedef struct{
  double *co,*v,*stx,*eme,*orab,*thicke;
  ITG *kon,*ipkon,*mi,*ielmat,*ielorien,*norien,*nelcon;
  char *lakon;
}VtuModel;

static int is_layered(VtuModel *m,ITG e,ITG *nlayer){

  /* composite shells and orthotropic shells of one layer have results per
     ply in material axes, isotropic shells section results in global axes */

  FORTRAN(mitc_layer_count,(m->mi,&m->ielmat[e*m->mi[2]],nlayer));
  return (*nlayer>1)||(m->nelcon[2*(m->ielmat[e*m->mi[2]]-1)]!=2);
}

static void write_point_array(FILE *f,VtuArray *a,VtuModel *m,ITG *elements,
			      ITG nelements,uint64_t npoints){
  uint64_t bytes=npoints*a->ncomp*4;
  ITG i,j,k,e,node,nope,nlayer,mt=m->mi[1]+1,face=a->face;
  float out[40];
  int32_t nodes[4];
  double q[24],*yi=(a->name[0]=='E')?m->eme:m->stx;

  fwrite(&bytes,8,1,f);
  a->start=VTU_TELL(f);
  if((a->kind==A_PLY)||(a->kind>=C_UR)){

    /* filled by write_plies */

    VTU_SEEK(f,a->start+bytes);
    return;
  }
  for(i=0;i<nelements;i++){
    e=elements[i];
    nope=(m->lakon[8*e+1]=='4')?4:3;
    if(a->kind==A_NODE){
      for(j=0;j<nope;j++) nodes[j]=(int32_t)m->kon[m->ipkon[e]+j];
      fwrite(nodes,4,nope,f);
      continue;
    }
    if((a->kind==A_DISP)||(a->kind==A_ROT)){
      for(j=0;j<nope;j++){
	node=m->kon[m->ipkon[e]+j]-1;
	for(k=0;k<3;k++)
	  out[3*j+k]=(float)m->v[mt*node+k+((a->kind==A_ROT)?4:1)];
      }
      fwrite(out,4,3*nope,f);
      continue;
    }
    if(is_layered(m,e,&nlayer)){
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
}

static void write_plies(FILE *f,VtuArray *arrays,int narrays,VtuModel *m,
			ITG *elements,ITG nelements,ITG nplies){

  /* all plies of an element are recovered together, whereas the file has one
     array after the other: groups of elements are buffered */

  ITG first,number,mi0=m->mi[0],mi2=m->mi[2];
  int k,want[3]={0,0,0},ncomp[3]={10,6,4};      /* stress, strain, ratio */
  long long point=0,npoints,size[3],at[VTU_CHUNK];
  float *buffer[3],*urmax=NULL;
  int32_t *urply=NULL,*urmode=NULL;

  for(k=0;k<narrays;k++){
    if(arrays[k].kind==A_PLY) want[(arrays[k].name[0]=='E')?1:0]=1;
    if(arrays[k].kind>=C_UR) want[2]=1;
  }

  /* buffer[type][ply][point or element][component] */

  for(k=0;k<3;k++){
    size[k]=(long long)VTU_CHUNK*((k<2)?4:1)*ncomp[k];
    buffer[k]=NULL;
    if(want[k]) NNEW(buffer[k],float,size[k]*(nplies>0?nplies:1));
  }
  NNEW(urmax,float,VTU_CHUNK);NNEW(urply,int32_t,VTU_CHUNK);
  NNEW(urmode,int32_t,VTU_CHUNK);

  for(first=0;first<nelements;first+=VTU_CHUNK){
    number=(nelements-first<VTU_CHUNK)?nelements-first:VTU_CHUNK;
    npoints=0;
    for(ITG i=0;i<number;i++){
      at[i]=npoints;
      npoints+=(m->lakon[8*elements[first+i]+1]=='4')?4:3;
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
	nope=(m->lakon[8*e+1]=='4')?4:3;
	orien=(*m->norien>0)?&m->ielorien[e*mi2]:NULL;
	layered=is_layered(m,e,&nlayer);
	if(layered&&(nlayer>1))
	  FORTRAN(mitc_layer_recover,(&nope,&m->stx[6*mi0*e],m->co,konl,m->mi,
				      &m->ielmat[e*mi2],orien,m->norien,m->orab,
				      &m->thicke[mi2*m->ipkon[e]],&label,st,ep));
	if(!layered) nlayer=0;
	for(istrain=0;istrain<2;istrain++){
	  long long n=(long long)nope*ncomp[istrain];
	  if(!want[istrain]) continue;
	  if(layered)
	    FORTRAN(mitc_vtu_plies,(&m->stx[6*mi0*e],&m->eme[6*mi0*e],st,ep,
				    m->co,konl,&nope,&nlayer,m->mi,orien,
				    m->norien,m->orab,&istrain,q));
	  for(l=0;l<nplies;l++){
	    float *b=&buffer[istrain][l*size[istrain]+at[i]*ncomp[istrain]];
	    for(j=0;j<n;j++) b[j]=(l<nlayer)?(float)q[l*n+j]:NAN;
	  }
	}
	if(want[2]){
	  if(layered)
	    FORTRAN(mitc_ur_recover,(&m->stx[6*mi0*e],st,m->co,konl,&nope,
				     &nlayer,m->mi,&m->ielmat[e*mi2],orien,
				     m->norien,m->orab,ur));
	  urmax[i]=NAN;urply[i]=0;urmode[i]=0;
	  for(l=0;l<nplies;l++){
	    float *b=&buffer[2][l*size[2]+i*4];
	    int known=(l<nlayer)&&(ur[4*l]>=0.);
	    for(j=0;j<4;j++) b[j]=known?(float)ur[4*l+j]:NAN;
	    if(known&&((urply[i]==0)||((float)ur[4*l]>urmax[i]))){
	      urmax[i]=(float)ur[4*l];
	      urply[i]=(int32_t)(l+1);
	      urmode[i]=(int32_t)(ur[4*l+3]+0.5);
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
	fwrite(&buffer[2][(a->layer-1)*size[2]],4,4*number,f);
      }else if(a->kind>C_UR){
	VTU_SEEK(f,a->start+4*(long long)first);
	fwrite((a->kind==C_URMAX)?(void *)urmax:
	       (a->kind==C_URMAX_PLY)?(void *)urply:(void *)urmode,4,number,f);
      }
    }
    point+=npoints;
  }
  for(k=0;k<3;k++) if(buffer[k]!=NULL) SFREE(buffer[k]);
  SFREE(urmax);SFREE(urply);SFREE(urmode);
}

static void write_mode_legend(FILE *f){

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
	  ((a->kind==A_NODE)||(a->kind==C_URMAX_PLY)||(a->kind==C_URMAX_MODE))?
	  "Int32":"Float32",
	  a->name,a->ncomp);
  for(k=0;k<a->ncomp;k++){
    if(a->kind==A_PLY){
      fprintf(f," ComponentName%d=\"%s_%s\"",k,ply[strain][k%(a->ncomp/2)],
	      (k<a->ncomp/2)?"BOT":"TOP");
    }else if(a->kind==A_FACE){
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
  (*n)++;
}

static int select_elements(VtuRequest *r,VtuModel *m,ITG *ne,char *set,
			   ITG *nset,ITG *istartset,ITG *iendset,ITG *ialset,
			   ITG **elements,ITG *nelements){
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
  NNEW(*elements,ITG,*ne);
  for(e=0;e<*ne;e++){
    if((mark[e])&&(m->ipkon[e]>=0)&&(m->lakon[8*e]=='S')&&
       ((m->lakon[8*e+1]=='3')||(m->lakon[8*e+1]=='4')))
      (*elements)[(*nelements)++]=e;
  }
  SFREE(mark);
  return *nelements>0;
}

static void write_pvd(VtuRequest *r,char *base){
  char path[300],*file;
  ITG i;
  FILE *f;

  /* rewritten at every frame: complete at any moment of the calculation */

  snprintf(path,sizeof(path),"%s.pvd",base);
  if((f=fopen(path,"wb"))==NULL) return;
  file=base;
  for(i=0;base[i]!='\0';i++) if((base[i]=='/')||(base[i]=='\\')) file=&base[i+1];
  fprintf(f,"<?xml version=\"1.0\"?>\n<VTKFile type=\"Collection\" "
	  "version=\"0.1\" byte_order=\"LittleEndian\">\n  <Collection>\n");
  for(i=0;i<r->nframes;i++){
    fprintf(f,"    <DataSet timestep=\"%.10g\" part=\"0\" file=\"%s.%d.vtu\"/>\n",
	    r->times[i],file,(int)(i+1));
  }
  fprintf(f,"  </Collection>\n</VTKFile>\n");
  fclose(f);
}

void elvtu(double *co,double *v,double *stx,double *eme,ITG *kon,ITG *ipkon,
	   char *lakon,ITG *ne,ITG *mi,ITG *ielmat,ITG *ielorien,ITG *norien,
	   double *orab,double *thicke,ITG *nelcon,char *set,ITG *nset,ITG *istartset,
	   ITG *iendset,ITG *ialset,char *jobnamec,double *time,ITG *istep,
	   ITG *iinc,ITG *mode){

  char base[250],path[300],name[24];
  int narrays,npoint_arrays,k,ratios;
  int32_t *ints=NULL;
  ITG i,j,l,n,e,nelements,*elements=NULL,nlayer,nplies,nope,nsection;
  uint64_t npoints,offset,bytes;
  float x[3];
  FILE *f;
  VtuRequest *r;
  VtuArray *arrays=NULL;
  VtuModel m={co,v,stx,eme,orab,thicke,kon,ipkon,mi,ielmat,ielorien,norien,nelcon,
	      lakon};

  for(n=0;n<nrequests;n++){
    r=&requests[n];
    if(r->labels==0) continue;

    if(!select_elements(r,&m,ne,set,nset,istartset,iendset,ialset,&elements,
			&nelements)){
      printf(" *WARNING in elvtu: no native S3 or S4 shells for *EL VTU%s%s\n\n",
	     (r->name[0]=='\0')?"":", ELSET=",r->name);
      SFREE(elements);
      r->labels=0;
      continue;
    }

    for(i=0;(i<132)&&(jobnamec[i]!='\0')&&(jobnamec[i]!=' ');i++)
      base[i]=jobnamec[i];
    snprintf(&base[i],sizeof(base)-i,"_%s",
	     (r->name[0]=='\0')?"shells":r->name);

    npoints=0;nplies=0;nsection=0;
    for(i=0;i<nelements;i++){
      e=elements[i];
      npoints+=(lakon[8*e+1]=='4')?4:3;
      if(is_layered(&m,e,&nlayer)){
	if(nlayer>nplies) nplies=nlayer;
      }else nsection++;
    }

    NNEW(arrays,VtuArray,14+3*nplies);
    narrays=0;
    add_array(arrays,&narrays,"U",A_DISP,0,0,3);
    add_array(arrays,&narrays,"ROTATION",A_ROT,0,0,3);
    add_array(arrays,&narrays,"NODE",A_NODE,0,0,1);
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

    npoint_arrays=narrays;

    /* utilization ratios: per element, not for eigenmodes */

    ratios=(*mode<0)&&(nplies>0);
    if((r->labels&VTU_URMAX)&&ratios){
      add_array(arrays,&narrays,"URMAX",C_URMAX,0,0,1);
      add_array(arrays,&narrays,"URMAX_PLY",C_URMAX_PLY,0,0,1);
      add_array(arrays,&narrays,"URMAX_MODE",C_URMAX_MODE,0,0,1);
    }
    if((r->labels&VTU_UR)&&ratios){
      for(l=1;l<=nplies;l++){
	snprintf(name,sizeof(name),"UR_PLY%03d",(int)l);
	add_array(arrays,&narrays,name,C_UR,(int)l,0,4);
      }
    }

    snprintf(path,sizeof(path),"%s.%d.vtu",base,(int)(r->nframes+1));
    if((f=fopen(path,"wb"))==NULL){
      printf(" *ERROR in elvtu: cannot open %s\n\n",path);
      SFREE(elements);SFREE(arrays);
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
    if(narrays>npoint_arrays) write_mode_legend(f);
    fprintf(f,"    </FieldData>\n    <Piece NumberOfPoints=\"%llu\" NumberOfCells=\"%lld\">\n"
	    "      <PointData>\n",(unsigned long long)npoints,
	    (long long)nelements);
    for(k=0;k<npoint_arrays;k++)
      write_array_header(f,&arrays[k],&offset,npoints);
    fprintf(f,"      </PointData>\n      <CellData>\n");
    for(k=npoint_arrays;k<narrays;k++)
      write_array_header(f,&arrays[k],&offset,nelements);
    fprintf(f,"        <DataArray type=\"Int32\" Name=\"ELEMENT\" "
	    "format=\"appended\" offset=\"%llu\"/>\n",(unsigned long long)offset);
    offset+=8+4*(uint64_t)nelements;
    fprintf(f,"        <DataArray type=\"Int32\" Name=\"NPLIES\" "
	    "format=\"appended\" offset=\"%llu\"/>\n",(unsigned long long)offset);
    offset+=8+4*(uint64_t)nelements;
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
    offset+=8+8*(uint64_t)nelements;
    fprintf(f,"        <DataArray type=\"UInt8\" Name=\"types\" "
	    "format=\"appended\" offset=\"%llu\"/>\n      </Cells>\n"
	    "    </Piece>\n  </UnstructuredGrid>\n"
	    "  <AppendedData encoding=\"raw\">\n_",(unsigned long long)offset);

    for(k=0;k<narrays;k++)
      write_point_array(f,&arrays[k],&m,elements,nelements,
			(k<npoint_arrays)?npoints:(uint64_t)nelements);

    NNEW(ints,int32_t,nelements);
    bytes=4*(uint64_t)nelements;
    for(i=0;i<nelements;i++) ints[i]=(int32_t)(elements[i]+1);
    fwrite(&bytes,8,1,f);fwrite(ints,4,nelements,f);
    for(i=0;i<nelements;i++){
      is_layered(&m,elements[i],&nlayer);
      ints[i]=(int32_t)nlayer;
    }
    fwrite(&bytes,8,1,f);fwrite(ints,4,nelements,f);
    SFREE(ints);

    bytes=12*npoints;
    fwrite(&bytes,8,1,f);
    for(i=0;i<nelements;i++){
      e=elements[i];
      nope=(lakon[8*e+1]=='4')?4:3;
      for(j=0;j<nope;j++){
	for(k=0;k<3;k++) x[k]=(float)co[3*(kon[ipkon[e]+j]-1)+k];
	fwrite(x,4,3,f);
      }
    }

    bytes=8*npoints;
    fwrite(&bytes,8,1,f);
    for(uint64_t p=0;p<npoints;p++) fwrite(&p,8,1,f);
    bytes=8*(uint64_t)nelements;
    fwrite(&bytes,8,1,f);
    offset=0;
    for(i=0;i<nelements;i++){
      offset+=(lakon[8*elements[i]+1]=='4')?4:3;
      fwrite(&offset,8,1,f);
    }
    bytes=(uint64_t)nelements;
    fwrite(&bytes,8,1,f);
    for(i=0;i<nelements;i++)
      fputc((lakon[8*elements[i]+1]=='4')?9:5,f);     /* quad, triangle */

    fprintf(f,"\n  </AppendedData>\n</VTKFile>\n");
    if(nplies>0)
      write_plies(f,arrays,narrays,&m,elements,nelements,nplies);
    k=ferror(f);
    if((fclose(f)!=0)||(k!=0)){
      printf(" *ERROR in elvtu: writing %s failed (disk full?)\n\n",path);
      remove(path);
    }else{
      RENEW(r->times,double,r->nframes+1);
      r->times[r->nframes++]=*time;
      write_pvd(r,base);
    }
    SFREE(elements);SFREE(arrays);
  }
}
