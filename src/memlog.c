/*     CalculiX - A 3-dimensional finite element program                 */
/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation(version 2);             */

/* Memory figures for the log file.

   The largest memory in use by the whole program is always printed. With

     *EXPERIMENTAL
     MEMORY_LOG=ON

   a table is added: the memory reserved by u_calloc, u_malloc and u_realloc
   for element results (fields per integration point), contact and other
   arrays, the memory needed for the first two, and the figures of the
   equation solver, which has its own memory management.

   "Needed" is calculated: the integration points of the type of every
   existing element, and one point for every place for a contact element. The
   contents of the arrays are not looked at. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <stdint.h>
#include <pthread.h>
#ifdef _WIN32
#define WIN32_LEAN_AND_MEAN
#include <windows.h>
#define PSAPI_VERSION 2
#include <psapi.h>
#else
#include <sys/resource.h>
#endif
#include "CalculiX.h"

typedef struct{void *ptr;size_t size;int values;double part[5];} Block;

/* part: reserved for element results, contact, other; needed for element
   results, contact */

static pthread_mutex_t lock=PTHREAD_MUTEX_INITIALIZER;
static Block *tab=NULL;static size_t ntab=0,nused=0;
static double cur[5],peak[5],npoints=0.;
static ITG ne=0,mi0=0,nstate=0;
static int enabled=1;                  /* until the input deck has been read */
static const char *solver=NULL;
static double solver_reserved=-1.,solver_used=-1.;

static size_t home(void *p){
  return (size_t)(((uint64_t)((uintptr_t)p>>4)*11400714819323198485ull)>>20)&(ntab-1);
}

static size_t slot(void *p){
  size_t h=home(p);
  while(tab[h].ptr&&(tab[h].ptr!=p)) h=(h+1)&(ntab-1);
  return h;
}

static int grow(void){
  Block *old=tab,*new;size_t n=ntab,i;
  new=(Block *)calloc(n?2*n:4096,sizeof(Block));
  if(!new) return 0;
  tab=new;ntab=n?2*n:4096;
  for(i=0;i<n;i++) if(old[i].ptr) tab[slot(old[i].ptr)]=old[i];
  free(old);
  return 1;
}

/* values per integration point; -1: contact field; 0: other */

static int values(const char *s){
  static const struct{const char *name;int n;} f[]={
    {"xstiff",27},{"stx",6},{"sti",6},{"eme",6},{"eei",6},{"stiini",6},
    {"emeini",6},{"prestr",6},{"ener",2},{"enerini",2},{"qfx",3},{"dam",1},
    {"springarea",-1},{"pslavsurf",-1},{"pslavsurfold",-1},{"pmastsurf",-1},
    {"clearini",-1},{"islavsurf",-1},{"islavsurfold",-1},{NULL,0}};
  int i;
  while((*s=='*')||(*s=='(')||(*s=='&')) s++;
  if(!strcmp(s,"xstate")||!strcmp(s,"xstateini")) return nstate?(int)nstate:1;
  for(i=0;f[i].name;i++) if(!strcmp(s,f[i].name)) return f[i].n;
  return 0;
}

static double total(const double *m){return m[0]+m[1]+m[2];}

static void account(const Block *b,int sign){
  int k;
  for(k=0;k<5;k++) cur[k]+=sign*b->part[k];
  if(total(cur)>total(peak)) memcpy(peak,cur,sizeof(cur));
}

static void divide(Block *b){
  double one,slots=0.,copies=1.,s=(double)b->size;
  memset(b->part,0,sizeof(b->part));
  if(b->values<0) b->part[1]=b->part[4]=s;
  else if(!b->values) b->part[2]=s;
  else{
    one=(double)sizeof(double)*b->values;
    b->part[0]=b->part[3]=s;
    if((ne>0)&&(b->size%(sizeof(double)*(size_t)b->values*(size_t)mi0)==0)){
      slots=s/(one*mi0)-ne;
      if(slots==ne){copies=2.;slots=0.;}     /* real and imaginary part */
      if(slots>=0.){                 /* behind the last element: contact */
	b->part[1]=slots*mi0*one;b->part[4]=slots*one;
	b->part[0]=s-b->part[1];b->part[3]=copies*npoints*one;
      }
    }
  }
}

static void drop(void *p){
  size_t h,j,k;
  if(!ntab) return;
  h=slot(p);
  if(!tab[h].ptr) return;
  account(&tab[h],-1);nused--;
  for(j=h;;){                         /* close the hole in the hash table */
    tab[h].ptr=NULL;
    do{
      j=(j+1)&(ntab-1);
      if(!tab[j].ptr) return;
      k=home(tab[j].ptr);
    }while((h<=j)?((h<k)&&(k<=j)):((h<k)||(k<=j)));
    tab[h]=tab[j];h=j;
  }
}

/* returns the size, 0 if it is not known */

size_t ccx_memlog_free(void *p){
  size_t size=0,h;
  if(!p||!enabled) return 0;
  pthread_mutex_lock(&lock);
  if(ntab){h=slot(p);if(tab[h].ptr) size=tab[h].size;}
  drop(p);
  pthread_mutex_unlock(&lock);
  return size;
}

void ccx_memlog_new(void *p,size_t size,const char *name){
  size_t h;Block b;
  if(!p||!enabled) return;
  pthread_mutex_lock(&lock);
  drop(p);
  if((2*(nused+1)<=ntab)||grow()){
    b.ptr=p;b.size=size;b.values=values(name);
    divide(&b);
    h=slot(p);tab[h]=b;nused++;
    account(&b,1);
  }
  pthread_mutex_unlock(&lock);
}

static void disable(void){
  enabled=0;
  free(tab);tab=NULL;ntab=nused=0;
}

/* looks for MEMORY_LOG under *EXPERIMENTAL in the input deck (upper case, no
   blanks) */

void ccx_memlog_scan(const char *inpc,const ITG *ipoinpc,ITG nline){
  static const char name[]="MEMORY_LOG=";
  const size_t k=sizeof(name)-1;
  ITG i;size_t n;const char *l;int experimental=0,on=0;
  for(i=0;i<nline;i++){
    l=&inpc[ipoinpc[i]];n=(size_t)(ipoinpc[i+1]-ipoinpc[i]);
    if((n>1)&&(l[0]=='*')) experimental=(n>=13)&&!strncmp(l,"*EXPERIMENTAL",13);
    else if(experimental&&(n>=k)&&!strncmp(l,name,k)){
      l+=k;n-=k;
      while((n>0)&&((l[n-1]==' ')||(l[n-1]=='\0')||(l[n-1]=='\r'))) n--;
      if((n==2)&&!strncmp(l,"ON",2)) on=1;
      else if((n==3)&&!strncmp(l,"OFF",3)) on=0;
      else{
	printf(" *ERROR: invalid MEMORY_LOG=%.*s (expected ON or OFF)\n",(int)n,l);
	fflush(stdout);
	exit(201);
      }
    }
  }
  if(!on) disable();
}

/* numbers of the nodes and elements in the input deck */

typedef struct{ITG *num;size_t n,size;int sorted;} List;

static List elem={NULL,0,0,1},node={NULL,0,0,1};

static void add(List *a,ITG i){
  if(i<1) return;
  if(a->n==a->size){
    size_t size=a->size?2*a->size:1024;
    ITG *p=(ITG *)realloc(a->num,size*sizeof(ITG));
    if(!p){printf(" *ERROR in memlog: out of memory\n");exit(16);}
    a->num=p;a->size=size;
  }
  if(a->n&&(i<=a->num[a->n-1])) a->sorted=0;
  a->num[a->n++]=i;
}

static int compare(const void *a,const void *b){
  ITG x=*(const ITG *)a,y=*(const ITG *)b;
  return (x>y)-(x<y);
}

/* number of different entries and the highest one; empties the list */

static void count(List *a,ITG *n,ITG *highest){
  size_t i;
  if(!a->sorted) qsort(a->num,a->n,sizeof(ITG),compare);
  *n=0;
  for(i=0;i<a->n;i++) if(!i||(a->num[i]!=a->num[i-1])) (*n)++;
  *highest=a->n?a->num[a->n-1]:0;
  free(a->num);a->num=NULL;a->n=a->size=0;a->sorted=1;
}

void FORTRAN(deckelement,(ITG *i)){add(&elem,*i);}

void FORTRAN(decknode,(ITG *i)){add(&node,*i);}

void FORTRAN(deckcount,(ITG *nelem,ITG *maxelem,ITG *nnode,ITG *maxnode)){
  count(&elem,nelem,maxelem);
  count(&node,nnode,maxnode);
}

/* integration points of an element, see resultsmech.f */

static int type_points(const char *l,ITG nlayer,ITG nmethod){
  const char *t=l+3;
  if(l[0]=='U') return (unsigned char)l[5];
  if(!strncmp(l,"S3",2)) return (nlayer>1)?36:12;
  if(!strncmp(l,"S4",2)) return (nlayer>1)?36:16;
  if(!strncmp(l,"MASS",4)||!strncmp(l,"DCOUP",5)) return 0;
  if(l[0]=='C'){
    if(!strncmp(t,"8R",2)) return (nmethod==4)?8:1;
    if(!strncmp(t,"20RB",4)) return (int)mi0;
    if(!strncmp(l+6,"LC",2)) return (int)(((*t=='1')?6:8)*nlayer);
    if(!strncmp(t,"20R",3)) return (nmethod==4)?27:8;
    if(*t=='2') return 27;
    if(*t=='8') return 8;
    if(!strncmp(t,"10",2)) return 4;
    if(!strncmp(t,"15",2)) return 9;
    if(*t=='4') return (nmethod==4)?4:1;
    if(*t=='6') return 2;
    return (int)mi0;
  }
  return 1;                                      /* springs, dashpots, .. */
}

/* start of a step: the elements and their integration points */

void ccx_memlog_step(ITG *nelem,ITG *mi,char *lakon,ITG *ipkon,ITG *ielmat,
		     ITG *nstate_,ITG *nmethod){
  ITG i,k,nlayer,p;size_t j;
  if(!enabled) return;
  pthread_mutex_lock(&lock);
  ne=*nelem;mi0=mi[0];nstate=*nstate_;npoints=0.;
  for(i=0;i<ne;i++){
    if(ipkon[i]==-1) continue;
    for(nlayer=0,k=0;k<mi[2];k++) if(ielmat[mi[2]*i+k]!=0) nlayer++;
    p=type_points(&lakon[8*i],nlayer,*nmethod);
    npoints+=(p<mi0)?p:mi0;
  }
  memset(cur,0,sizeof(cur));
  for(j=0;j<ntab;j++) if(tab[j].ptr){divide(&tab[j]);account(&tab[j],1);}
  pthread_mutex_unlock(&lock);
}

/* figures of an equation solver after a factorization, in bytes; negative:
   not reported */

void ccx_memlog_solver(const char *name,double reserved,double used){
  if(!solver||strcmp(solver,name)){solver=name;solver_reserved=solver_used=-1.;}
  if(reserved>solver_reserved) solver_reserved=reserved;
  if(used>solver_used) solver_used=used;
}

static void table(const double *m){
  printf("                          reserved      needed\n");
  printf("   element results   %10.3f GB %10.3f GB\n",m[0]/1.e9,m[3]/1.e9);
  printf("   contact           %10.3f GB %10.3f GB\n",m[1]/1.e9,m[4]/1.e9);
  printf("   other arrays      %10.3f GB\n",m[2]/1.e9);
  printf("   total             %10.3f GB\n\n",total(m)/1.e9);
  if(!solver) return;
  printf(" Equation solver %s, largest factorization:\n",solver);
  if((solver_reserved<0.)&&(solver_used<0.)) printf("   not reported by the solver\n");
  if(solver_reserved>=0.) printf("   reserved          %10.3f GB\n",solver_reserved/1.e9);
  if(solver_used>=0.) printf("   used              %10.3f GB\n",solver_used/1.e9);
  printf("\n");
}

/* a memory request was refused */

void ccx_memlog_failed(void){
  if(!enabled){
    printf(" MEMORY_LOG=ON under *EXPERIMENTAL shows what the memory is reserved for\n");
  }else{
    printf("\n Memory reserved when the request was refused:\n");
    table(cur);
  }
  fflush(stdout);
}

/* end of the calculation */

void ccx_memlog_end(void){
  double rss=0.;
#ifdef _WIN32
  PROCESS_MEMORY_COUNTERS c;
  if(K32GetProcessMemoryInfo(GetCurrentProcess(),&c,sizeof(c)))
    rss=(double)c.PeakWorkingSetSize;
#else
  struct rusage u;
  if(!getrusage(RUSAGE_SELF,&u))
#ifdef __APPLE__
    rss=(double)u.ru_maxrss;
#else
    rss=1024.*(double)u.ru_maxrss;
#endif
#endif
  if(enabled){
    printf("\n Arrays of CalculiX when their total was largest:\n");
    table(peak);
    printf(" The peaks can come at different times and reserved memory is not always\n"
	   " touched: the figures do not add up to the peak of the whole program.\n");
  }
  printf("\n Peak memory of the whole program: %.3f GB\n\n",rss/1.e9);
}
