/*     CALCULIX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998 Guido Dhondt                          */
/*     This program is free software; you can redistribute it and/or     */
/*     modify it under the terms of the GNU General Public License as    */
/*     published by the Free Software Foundation; either version 2 of    */
/*     the License, or (at your option) any later version.               */

/*     This program is distributed in the hope that it will be useful,   */
/*     but WITHOUT ANY WARRANTY; without even the implied warranty of    */ 
/*     MERCHANTABILITY or FITNESS FOR A PARTICULAR PURPOSE. See the      */
/*     GNU General Public License for more details.                      */

/*     You should have received a copy of the GNU General Public License */
/*     along with this program; if not, write to the Free Software       */
/*     Foundation, Inc., 675 Mass Ave, Cambridge, MA 02139, USA.         */

/* data of the *CLEARANCE cards which is not kept in the Fortran fields

   - clearances per slave node (TABULAR). key=contact pair for a card before
     the first step, key=contact pair+ntie for a card within a step. The last
     value given for a node counts.
   - the definition given within a step: value, transition, and in which step
     it was applied.
   - the clearance at the start of the step in which a new definition is
     applied (field clearini contains the new one).

   Filled by clearances.f, used by precontact.c, adjustcontactnodes.f and
   gencontelem_f2f.f. Nothing of this is needed after the step in which a
   clearance is applied: field clearini is stored in the restart file. */

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include "CalculiX.h"

typedef struct { ITG key,node,order,used; double value; } clearance_entry;

/* defined: step in which the card was given (0: none); applied: step in which
   it was applied (0: not yet); transition: 0=RAMP, 1=STEP */

typedef struct { ITG defined,applied,transition,hasvalue; double value; } clearance_def;

static clearance_entry *table=NULL;
static size_t ntable=0,ntable_=0;
static ITG norder=0;
static int sorted=1;

static clearance_def *def=NULL;
static ITG ndef=0;

/* per key: 0=absolute clearance (VALUE), 1=added to the clearance as meshed
   (OFFSET), and the offset for the complete contact pair */

static clearance_def *offset=NULL;
static ITG noffset=0;

static double *start=NULL;
static ITG startstep=0;

static void *checked(void *p){
  if(p==NULL){
    printf(" *ERROR in clearancetable: no memory\n");
    exit(201);
  }
  return p;
}

static int compare(const void *a,const void *b){
  const clearance_entry *p=a,*q=b;
  if(p->key!=q->key) return p->key<q->key ? -1 : 1;
  if(p->node!=q->node) return p->node<q->node ? -1 : 1;
  return p->order<q->order ? -1 : (p->order>q->order);
}

/* sort and keep the last entry for each node of a key */

static void sort_table(void){
  size_t i,n=0;
  if(sorted) return;
  qsort(table,ntable,sizeof(clearance_entry),compare);
  for(i=0;i<ntable;i++){
    if(n>0 && table[n-1].key==table[i].key && table[n-1].node==table[i].node){
      table[n-1]=table[i];
    }else{
      table[n++]=table[i];
    }
  }
  ntable=n;
  sorted=1;
}

void FORTRAN(clearancetable_add,(ITG *key,ITG *node,double *value)){
  if(ntable==ntable_){
    ntable_=ntable_ ? 2*ntable_ : 1024;
    table=checked(realloc(table,ntable_*sizeof(clearance_entry)));
  }
  table[ntable].key=*key;
  table[ntable].node=*node;
  table[ntable].order=norder++;
  table[ntable].used=0;
  table[ntable].value=*value;
  ntable++;
  sorted=0;
}

/* number of nodes with a value for key */

void FORTRAN(clearancetable_count,(ITG *key,ITG *count)){
  size_t i;
  sort_table();
  *count=0;
  for(i=0;i<ntable;i++) if(table[i].key==*key) (*count)++;
}

/* number of these nodes which were never asked for */

void FORTRAN(clearancetable_unused,(ITG *key,ITG *count)){
  size_t i;
  *count=0;
  for(i=0;i<ntable;i++) if(table[i].key==*key && !table[i].used) (*count)++;
}

void FORTRAN(clearancetable_get,(ITG *key,ITG *node,double *value,ITG *ifound)){
  size_t lo=0,hi,mid;
  sort_table();
  hi=ntable;
  *ifound=0;
  while(lo<hi){
    mid=lo+(hi-lo)/2;
    if(table[mid].key<*key || (table[mid].key==*key && table[mid].node<*node)) lo=mid+1;
    else hi=mid;
  }
  if(lo<ntable && table[lo].key==*key && table[lo].node==*node){
    table[lo].used=1;
    *value=table[lo].value;
    *ifound=1;
  }
}

static void remove_key(ITG key){
  size_t i,n=0;
  for(i=0;i<ntable;i++) if(table[i].key!=key) table[n++]=table[i];
  ntable=n;
  if(key<=noffset) memset(&offset[key-1],0,sizeof(clearance_def));
}

/* kind of the card for key: ioffset=1 for OFFSET, else 0. If it differs from
   the former card the values of that card are dropped (ichanged=1) */

void FORTRAN(clearanceoffset_set,(ITG *key,ITG *ioffset,double *value,
				  ITG *ichanged)){
  *ichanged=0;
  if(noffset<*key){
    offset=checked(realloc(offset,*key*sizeof(clearance_def)));
    memset(offset+noffset,0,(*key-noffset)*sizeof(clearance_def));
    noffset=*key;
  }
  if(offset[*key-1].defined!=*ioffset){
    remove_key(*key);
    *ichanged=1;
  }
  offset[*key-1].defined=*ioffset;
  if(*ioffset) offset[*key-1].value=*value;
}

void FORTRAN(clearanceoffset_get,(ITG *key,ITG *ioffset,double *value)){
  *ioffset=(*key<=noffset) ? offset[*key-1].defined : 0;
  if(*ioffset) *value=offset[*key-1].value;
}

/* card within a step: a new step replaces the former definition of the contact
   pair, further cards in the same step add to it. hasvalue=-1: drop the value, -2: drop the
   table as well (RESET). transition<0: not given */

void FORTRAN(clearancedef_set,(ITG *tie,ITG *ntie,ITG *istep,ITG *hasvalue,
			       double *value,ITG *transition)){
  clearance_def *d;
  if(ndef<*ntie){
    def=checked(realloc(def,*ntie*sizeof(clearance_def)));
    memset(def+ndef,0,(*ntie-ndef)*sizeof(clearance_def));
    ndef=*ntie;
  }
  d=&def[*tie-1];
  if(d->defined!=*istep){
    memset(d,0,sizeof(*d));
    remove_key(*tie+*ntie);
  }
  d->defined=*istep;
  d->applied=0;
  if(*hasvalue>0){d->hasvalue=1;d->value=*value;}
  if(*hasvalue<0) d->hasvalue=0;
  if(*hasvalue==-2) remove_key(*tie+*ntie);
  if(*transition>=0) d->transition=*transition;
}

/* definition to be applied in step istep? */

void FORTRAN(clearancedef_get,(ITG *tie,ITG *istep,ITG *active,ITG *hasvalue,
			       double *value)){
  *active=0;
  if(*tie>ndef || !def[*tie-1].defined) return;
  if(def[*tie-1].applied!=0 && def[*tie-1].applied!=*istep) return;
  *active=1;
  *hasvalue=def[*tie-1].hasvalue;
  if(*hasvalue) *value=def[*tie-1].value;
}

/* transition in step istep: -1=none, 0=RAMP, 1=STEP */

void FORTRAN(clearancetransition,(ITG *tie,ITG *istep,ITG *transition)){
  *transition=(*tie<=ndef && def[*tie-1].applied==*istep) ?
    def[*tie-1].transition : -1;
}

/* clearance at the start of the step for the nodes of slave face jj */

void FORTRAN(clearancestart_get,(ITG *jj,double *clearstart)){
  memcpy(clearstart,&start[27*(*jj-1)],27*sizeof(double));
}

/* called at the start of each step (also repeatedly, after a cut-back of the
   first increment): returns 1 if a new clearance has to be applied, and keeps
   the clearance valid up to now */

ITG clearance_begin_step(ITG istep,ITG nfaces,double *clearini){
  ITG i,pending=0;
  size_t n=27*(size_t)nfaces*sizeof(double);
  for(i=0;i<ndef;i++){
    if(!def[i].defined) continue;
    if(def[i].applied==0) def[i].applied=istep;
    if(def[i].applied==istep) pending=1;
  }
  if(!pending) return 0;
  if(startstep==istep){
    memcpy(clearini,start,n);
  }else{
    start=checked(realloc(start,n));
    memcpy(start,clearini,n);
    startstep=istep;
  }
  return 1;
}
