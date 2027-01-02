/*     CalculiX - A 3-dimensional finite element program                 */
/*              Copyright (C) 1998-2026 Guido Dhondt                     */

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

/*     author: east_electric                                             */


#include <stdio.h>
#include <math.h>
#include <float.h>
#include <stdlib.h>
#include <string.h>
#if defined(_OPENMP)
#include <omp.h>
#endif
#include "CalculiX.h"
#ifdef SPOOLES
#include "spooles.h"
#endif
#ifdef PARDISO
#include "pardiso.h"
#endif
#ifdef PASTIX
#include "pastix.h"
#endif
#ifdef MUMPS
#include "mumps.h"
#endif

/* checks the eigenpairs (d,z) of K*x=lambda*M*x obtained by ARPACK with the
   shift sigma (*FREQUENCY, symmetric case) and corrects them if needed.

   ARPACK assumes that OP=(K-sigma*M)^-1*M is symmetric (w.r.t. M) and that
   sigma is suited to the eigenvalues. Rounding errors disturb both: if
   there are rigid body modes, if multiple eigenvalues occur, if the
   structure is very thin or if the eigenvalues are small in the units used.
   Moreover, ARPACK starts from one vector: in exact arithmetic it finds
   one copy of a multiple eigenvalue only, the others may be missing.
   Here OP only supplies directions; the eigenvalues are obtained from K
   and M in the space spanned by the columns of s:

   1. s contains the vectors z. Cyclic symmetry: K and M have the form
      |A -B|
      |B  A|, so with (xr,xi) also (-xi,xr) is an eigenvector for the same
      eigenvalue. This partner is added to s, no solution is needed.
   2. Search: ARPACK is asked for EC_NPLUS more eigenvectors outside s. A
      missing copy is an ordinary eigenvalue there. They are added to s. A
      vector found with the tolerance t may be a mixture of eigenvectors
      whose eigenvalues differ by t. So EC_TOLS is the accuracy which is
      wanted for the list, with and without count: the count does not
      detect such a mixture. If ARPACK returns a vector without mass (see
      eigenorth) the search has failed, unless no mass is left outside s
      (eigenfull): then s contains all eigenvectors, up to parts without
      mass. OP removes these parts from all vectors of s which are not
      known to be accurate, and the list is complete.
      If s contains fewer than nev vectors now, random vectors to which OP
      is applied are added: the vectors z may be useless.
   3. Rayleigh-Ritz: the stationary values u of x^T*K*x/x^T*M*x in the
      space s. The i-th lowest u is not smaller than the i-th lowest
      eigenvalue (Courant-Fischer): an additional vector can only improve
      the result, whatever its origin.
   4. r=K*x-u*M*x, w=(K-sigma*M)^-1*r. x-w is a better eigenvector (inverse
      iteration), the error of u is about w^T*r.
   5. The set is accepted if all w^T*r are small and the search did not
      change u, i.e. two lists in a row agree (at first: u and d). At first
      the vectors z themselves are checked too: they have to be
      M-orthogonal and the Rayleigh quotient of each one has to agree with
      d. Else steps 2 to 5 are repeated; s contains x, the vectors of the
      new search and w.
      Without count one more condition: a missing eigenvector which is
      hidden in the vectors of s is not found outside s. So the vectors x
      are verified before the search (eigenverify), those beyond nev are
      removed if they are not accurate, and the search only counts if the
      nev vectors are. The first search never does: z is not verified.
   6. Count (SPOOLES, PaStiX, MUMPS): the number of negative pivots of K-tau*M is
      the number of eigenvalues below tau (Sylvester). tau is just below
      the last value. If the count is higher than the number of values
      found, steps 2 to 5 are continued with the shift tau. If the last
      value has become smaller, the values are counted once more. If the
      count is refused or if tau is more than EC_DTAU below the last value,
      steps 2 to 5 are done once more, since values may be missing which
      were not counted. The count proves how many eigenvalues there are
      below tau, not that each value of the list is accurate.
   7. If a warning remains, everything is repeated for EC_NEV1 and, if
      needed, EC_NEV2 more eigenvalues. The user gets the number requested.
      The last shift is kept, and so are the vectors x (without solution in
      step 3: those of the previous call). A count remains valid: if there
      is no new one the list has to contain as many values below the old
      tau.
   8. Very small models (neq<=EC_NDIR or neq-nev<=EC_NCV): the final list is
      compared with the solution of the complete dense matrices (eigendense).
      The first limit is chosen: two matrices of 100 x 100 and about 0.1 s are
      no cost, and steps 1 to 7 can still fail for such models if the vectors
      contain parts without mass. The second one covers step 2 with random
      vectors; there ARPACK needs nearly neq vectors anyway. It needs no
      search, no random vector, no factorization and no shift, so nothing
      which happened in steps 1 to 7 has any influence. If the two agree the
      list is kept as it is, else it is replaced. In both cases it is
      complete and there is no warning. If the dense solution is not
      accurate the result of steps 1 to 7 remains, with its warnings.

   If d and z are accepted at once they are not changed.

   ARPACK may fail in a new calculation (after a new shift or in step 7). The
   first shifts follow from a list which is not accurate yet, so they may be
   larger than the wanted eigenvalues u by many orders of magnitude. Then all
   1/(u-sigma) are nearly equal, the off-diagonal terms b of the Lanczos
   matrix are small compared with its diagonal terms a, and if M is singular
   the part without mass of the Lanczos vectors, which consists of rounding
   errors, grows by about |a/b| in each step, until x^T*M*x is noise. The
   Lanczos matrix falls apart and ARPACK stops (info=3) or does not proceed
   (info=1, after all its iterations). More iterations do not help, a better
   shift does.
   Such a failure is no error: step 1 is left out, d and z are not used, and
   steps 2 to 6 start with the vectors x of the previous call. They need the
   factorization only, and every condition for the list remains. In step 7
   the number of eigenvalues remains that of the previous call. The better
   shift follows from their result. A line *INFO tells of each failure. There
   are three kinds: info of dsaupd, info of dseupd, or fewer converged values
   than requested. The last failure of each kind is remembered, also if a later
   calculation converges. Only if the list is not accepted at the end the
   message *ERROR is printed for each kind which occurred. A failure in the
   first calculation is not treated here.

   The factorization may be in an external solver library which gives no
   signs. Then there is no count, and a message in the .dat file says so.

   Without count a missing eigenvalue is searched for, but its absence is
   not proved: ARPACK starts from one random vector and stops if it has found
   eigenvectors, which need not be those closest to sigma. Only if no mass is
   left outside s nothing can be missing. In all other cases a message on the
   screen and in the .dat file says that there is no proof.
   The count may be wrong if K-tau*M is nearly singular within the rounding
   errors of K: tau keeps a distance from all known values, else there is no
   count.

   K and M may have a common null vector y, K*y=M*y=0: a zero energy mode of
   C3D20R or S8R elements, e.g. in a bar with one element in its cross section.
   K-sigma*M is singular for each sigma, so a solution contains an arbitrary
   large multiple of y. ARPACK does not see it (M*y=0), but x^T*K*x is lost in
   rounding errors. These vectors are determined after step 1 (eigennull) and
   removed from s and from each solution (eigenpurge). This changes neither K*x
   nor M*x. There is no count: the sign of a pivot zero is accidental.

   A vector y with M*y=0 and K*y!=0 belongs to an infinite eigenvalue:
   1/lambda=y^T*M*y/y^T*K*y=0. The number of finite eigenvalues is the rank of
   M: with reduced integration (C3D8R, S4R, CPS4R) at most 3 (plane: 2) for
   each integration point. If more are requested ARPACK returns rounding errors
   of 1/lambda=0, i.e. arbitrary, mostly huge values of either sign. The vectors
   of s have mass (eigenorth). If s contains fewer than nev vectors although
   random vectors were added, and if no mass is left outside s (eigenfull),
   their number is the number of finite eigenvalues: nev is reduced to it.

   All products with K and M in 3. and 4. are accumulated in twice the
   working precision, else K*x of very thin structures is not accurate
   enough. Errors of the factorization slow down the convergence but do not
   change the result.

   Shift: if K has no negative eigenvalue and a>=2*sigma (a: largest of the
   nev values u), no eigenvalue in [0,a] is farther from sigma than a: the
   eigenvalues closest to sigma are the lowest ones. Else the calculation
   is repeated with a negative shift, which is below all eigenvalues: -0.1
   times the largest of the nev values if it exceeds EC_SHI times the
   rounding errors of K, else of nev+EC_NPLUS values: an elastic value fixes
   the shift if only rigid body modes are requested. The additional values
   may be far too large before the first accurate pass. A shift at the level
   of the rounding errors leads to a nearly singular matrix. If a
   negative shift is too large the first pass is never the last one: seen
   from there all wanted values are nearly equal, so the search may return a
   mixture (step 2).

   return value: 1: factorize with the new sigma, call ARPACK with the new
                    nev and ncv and this routine again
                 0: d and z are final, nev and ncv are those of the user
   ieig[12]: data in between calls; to be initialized to 0
          [0] number of new shifts   [1] number of repetitions in step 7
          [2] nev of the user        [3] ncv of the user
          [4] number of vectors in sp [5] number of factorizations
          [6] last count (number of eigenvalues below taumin)
          failures in new calculations, the last one of each kind:
          [7] info of dsaupd         [8] converged values in that calculation
          [9] info of dseupd
          [10] number of values requested if fewer converged, although both
               info are zero         [11] converged values in that calculation
   taumin: shift of this count, kept in between calls
   sp:    storage in between calls; to be initialized to NULL */

#define EC_NPLUS 3      /* step 2: number of eigenvectors */
#define EC_NCV 20       /* step 2: number of Lanczos vectors */
#define EC_MXITER 300   /* step 2: maximum number of iterations */
#define EC_TOLS 1.e-3   /* step 2: tolerance (frequencys.f: 1.e-2) */
#define EC_NADD 10      /* number of vectors x kept beyond nev */
#define EC_NPASS 10     /* maximum number of repetitions of steps 2 to 5 */
#define EC_NCALC 6      /* maximum number of shifts */
#define EC_TOL 1.e-4    /* step 5: relative difference of two sets */
#define EC_ERR 1.e-5    /* step 5: relative error w^T*r */
#define EC_LOW 1.e-6    /* |u|<EC_LOW*umax: may be a rigid body mode; such
			   values are compared with the rounding errors */
#define EC_RND 10.      /* safety factor for the rounding errors */
#define EC_SHI 1.e4     /* shift: smallest ratio of u to the rounding errors */
#define EC_PART 1.e-2   /* step 1: smallest part outside s of a new vector;
			   step 5: largest error of a verified vector */
#define EC_RES 1.e-2    /* message if the rounding errors exceed EC_RES*|u| */
#define EC_COUNT 1      /* step 6: 1: count, 0: no count */
#define EC_DTAU 1.e-3   /* step 6: relative distance of tau from the last u */
#define EC_NCOUNT 5     /* step 6: maximum number of counts */
#define EC_NEV1 3       /* step 7: additional eigenvalues, first time */
#define EC_NEV2 10      /* step 7: additional eigenvalues, second time */
#define EC_NDIR 100     /* step 8: largest number of equations */
#define EC_NDENSE 30    /* step 8: maximum number of shifts */
#define EC_NRETRY 10    /* step 3 if ARPACK failed: maximum number of shifts */
#define EC_NNULL 20     /* maximum number of common null vectors of K and M */
#define EC_NNULLIT 10   /* maximum number of iterations for one of them */
#define EC_NTHREAD 8    /* largest number of threads for the products in twice the
			   working precision */
#define EC_NULL 1.e-9   /* largest relative value of K*y and M*y */

/* common null vectors y of K and M, D-orthonormal, D=|diag(K)|; each one is
   followed by D*y. Kept in between calls */

static double *ynull=NULL;
static ITG nnull=0;

/* s+c:=s+c+a*b; c collects the rounding errors of s (Ogita, Rump, Oishi,
   SIAM J. Sci. Comput. 26 (2005)). Do not compile with -ffast-math; p must
   not be contracted with the sum (gcc: -ffp-contract=off if there is fma) */

static void addprod(double *a,double *b,double *s,double *c){

  double p,t,z;

  p=(*a)*(*b);
  t=*s+p;
  z=t-*s;
  *c+=((*s-(t-z))+(p-z))+fma(*a,*b,-p);
  *s=t;
  return;
}

/* number of threads for k independent vectors. Each one is treated by one
   thread as a whole, so the results do not depend on this number. The limit
   keeps the work space (up to 4 vectors for each thread) small */

static ITG eigenthreads(ITG k){

  ITG nt=1;

#if defined(_OPENMP)
  nt=omp_get_max_threads();
#endif
  if(nt>EC_NTHREAD) nt=EC_NTHREAD;
  if(nt>k) nt=k;
  if(nt<1) nt=1;

  return nt;
}

static ITG eigenthread(void){
#if defined(_OPENMP)
  return omp_get_thread_num();
#else
  return 0;
#endif
}

/* y+c=A*x; storage of A as in op.f */

static void opacc(ITG *n,double *x,double *y,double *c,double *ad,double *au,
		  ITG *jq,ITG *irow){

  ITG i,j,l;

  for(i=0;i<*n;i++){
    y[i]=0.;c[i]=0.;
    addprod(&ad[i],&x[i],&y[i],&c[i]);
  }
  for(j=0;j<*n;j++){
    for(l=jq[j]-1;l<jq[j+1]-1;l++){
      i=irow[l]-1;
      addprod(&au[l],&x[j],&y[i],&c[i]);
      addprod(&au[l],&x[i],&y[j],&c[j]);
    }
  }
  return;
}

/* x^T*(y+c) */

static double dotacc(ITG *n,double *x,double *y,double *c){

  ITG i;

  double s=0.,e=0.;

  for(i=0;i<*n;i++){
    addprod(&x[i],&y[i],&s,&e);
    e+=x[i]*c[i];
  }
  return s+e;
}

/* x is made M-orthogonal to the m columns of s and normalized; y=M*x
   return value: length (M-norm) of the part of x outside s, relative to x;
                 0 if x depends on s
                 -1 if x is not finite or has practically no mass

   M may be singular (C3D20R, S8R, nodes without mass). A part y of x with
   M*y=0 is not seen by ARPACK and may grow without limit because of rounding
   errors. |m_ij|<=sqrt(m_ii*m_jj), so a change of all terms of M in the last
   digit changes x^T*M*x by at most eps*k*sumd, sumd: sum of m_ii*x_i^2, k:
   number of terms in a row (average taken here; most of them are zero in M).
   This must not exceed EC_TOL*x^T*M*x: beyond that the length of x and its
   products with s are not known, and s^T*M*s need not be positive definite */

static double eigenorth(double *s,ITG *m,ITG *neq,double *x,double *y,
			double *adb,double *aub,ITG *jq,ITG *irow){

  ITG i,j,k;

  long long n=*neq;

  double sum,sumd,part=1.,tol;

  tol=(1.+2.*(jq[n]-1)/n)*DBL_EPSILON/EC_TOL;

  for(k=0;k<5;k++){
    opmain(neq,x,y,adb,aub,jq,irow);
    sum=0.;sumd=0.;
    for(i=0;i<n;i++){sum+=x[i]*y[i];sumd+=fabs(adb[i])*x[i]*x[i];}
    if(!((sum>tol*sumd)&&(sum<=DBL_MAX))) return (k==0)?-1.:0.;
    sum=sqrt(sum);
    for(i=0;i<n;i++){x[i]/=sum;y[i]/=sum;}

    /* accepted if the last orthogonalization hardly changed x */

    if(k==1) part=sum;
    if((k>0)&&(sum>0.7)) return part;
    for(j=0;j<*m;j++){
      sum=0.;
      for(i=0;i<n;i++){sum+=s[j*n+i]*y[i];}
      for(i=0;i<n;i++){x[i]-=sum*s[j*n+i];}
    }
  }
  return 0.;
}

/* 1 if no vector outside the m columns of s has mass, i.e. s contains all
   eigenvectors with a finite eigenvalue, up to parts y with M*y=0: these are
   not seen here (step 2 in eigencheck). R=M-M*s*s^T*M is the mass outside s;
   it has no negative eigenvalue. For x outside s with x^T*M*x=1 the i-th term
   of M*x is at most sqrt(r_ii), so x^T*M*x/sumd (see eigenorth) is at most
   the sum of r_ii/m_ii. If this is less than the limit in eigenorth there is
   no vector which eigenorth would accept. A mode with little mass is not
   overlooked: its r_ii is compared with m_ii at the same place */

static ITG eigenfull(double *s,ITG *m,ITG *neq,double *y,double *adb,
		     double *aub,ITG *jq,ITG *irow){

  ITG i,j;

  long long n=*neq;

  double *r=NULL,sum=0.;

  NNEW(r,double,n);
  memcpy(r,adb,sizeof(double)*n);
  for(j=0;j<*m;j++){
    opmain(neq,&s[j*n],y,adb,aub,jq,irow);
    for(i=0;i<n;i++){r[i]-=y[i]*y[i];}
  }
  for(i=0;i<n;i++){
    if(adb[i]>0.){sum+=fabs(r[i])/adb[i];}else if(r[i]!=0.){sum=1.;}
  }
  SFREE(r);

  return (sum<=(1.+2.*(jq[n]-1)/n)*DBL_EPSILON/EC_TOL);
}

/* Rayleigh-Ritz in the space of the m columns of s: the ms lowest values
   u; the vectors replace the first ms columns of s. q: Rayleigh quotients
   of the first nev columns of s before this replacement. With h=s^T*K*s,
   g=s^T*M*s the eigenvalues v of g*q=v*(h+a*g)*q are determined, u=1/v-a.
   So the lowest u are the largest v: they are not disturbed by the large
   values which s contains as well. If s contains a negative eigenvalue below
   -a, h+a*g is not positive definite and there is no solution.
   nretry: number of new attempts with 10*a. Without the vectors of ARPACK
   there is no other list to go on with
   return value: 0 if there is no solution, else 1 */

static ITG eigenritz(double *s,ITG *m,ITG *ms,ITG *nev,ITG *neq,double *ad,
		     double *au,double *adb,double *aub,ITG *jq,ITG *irow,
		     double *sigma,double *u,double *q,ITG nretry){

  char jobz[2]="V",uplo[2]="U";

  ITG i,j,k,mm=*m,itype=1,lwork=34*mm,info,itry,nt;

  long long n=*neq;

  double *h=NULL,*g=NULL,*v=NULL,*work=NULL,*h0=NULL,*g0=NULL,*yc=NULL,a=fabs(*sigma),
    sum;

  NNEW(h,double,mm*mm);
  NNEW(g,double,mm*mm);
  NNEW(v,double,mm);
  NNEW(work,double,lwork);

  nt=eigenthreads(mm);
  NNEW(yc,double,2*nt*n);
#pragma omp parallel for private(i) schedule(dynamic,1) num_threads(nt)
  for(j=0;j<mm;j++){
    double *yt=&yc[2*eigenthread()*n],*ct=yt+n;
    opacc(neq,&s[j*n],yt,ct,ad,au,jq,irow);
    for(i=0;i<=j;i++){h[j*mm+i]=dotacc(neq,&s[i*n],yt,ct);}
    opacc(neq,&s[j*n],yt,ct,adb,aub,jq,irow);
    for(i=0;i<=j;i++){g[j*mm+i]=dotacc(neq,&s[i*n],yt,ct);}
  }
  SFREE(yc);
  for(j=0;j<*nev;j++){
    if(2.*fabs(h[j*mm+j])>a) a=2.*fabs(h[j*mm+j]);
    q[j]=h[j*mm+j]/g[j*mm+j];
  }
  if(nretry>0){
    NNEW(h0,double,mm*mm);
    NNEW(g0,double,mm*mm);
    memcpy(h0,h,sizeof(double)*mm*mm);
    memcpy(g0,g,sizeof(double)*mm*mm);
  }
  for(i=0;i<mm*mm;i++){h[i]+=a*g[i];}

  FORTRAN(dsygv,(&itype,jobz,uplo,m,g,m,h,m,v,work,&lwork,&info));

  for(itry=0;(itry<nretry)&&(info>mm);itry++){
    a*=10.;
    for(i=0;i<mm*mm;i++){g[i]=g0[i];h[i]=h0[i]+a*g0[i];}
    FORTRAN(dsygv,(&itype,jobz,uplo,m,g,m,h,m,v,work,&lwork,&info));
  }
  if(nretry>0){SFREE(h0);SFREE(g0);}

  /* v is in ascending order: the last ms are used */

  if((info==0)&&(v[mm-*ms]>0.)){
    for(j=0;j<*ms;j++){
      u[j]=1./v[mm-1-j]-a;
      for(k=0;k<mm;k++){g[(mm-1-j)*mm+k]/=sqrt(v[mm-1-j]);}
    }
    for(i=0;i<n;i++){
      for(j=0;j<*ms;j++){
	sum=0.;
	for(k=0;k<mm;k++){sum+=s[k*n+i]*g[(mm-1-j)*mm+k];}
	work[j]=sum;
      }
      for(j=0;j<*ms;j++){s[j*n+i]=work[j];}
    }
    info=1;
  }else{
    info=0;
  }
  SFREE(h);SFREE(g);SFREE(v);SFREE(work);

  return info;
}

/* removes the common null vectors of K and M from x (twice, because of
   rounding) */

static void eigenpurge(double *x,ITG *neq){

  ITG i,j,k;

  long long n=*neq;

  double *y,sum;

  for(k=0;k<2;k++){
    for(j=0;j<nnull;j++){
      y=&ynull[2*j*n];
      sum=0.;
      for(i=0;i<n;i++){sum+=y[n+i]*x[i];}
      for(i=0;i<n;i++){x[i]-=sum*y[i];}
    }
  }
  return;
}

/* b:=(K-sigma*M)^-1*b with the factorization in memory. The return value
   of pastix_solve is not needed: its error only slows down the convergence */

static void eigensolve(double *b,ITG *neq,ITG *isolver,ITG *symmetryflag,
		       ITG *inputformat){

#if defined(PARDISO) || defined(PASTIX) || defined(MUMPS)
  ITG nrhs=1;
#endif

  if(*isolver==0){
#ifdef SPOOLES
    spooles_solve(b,neq);
#endif
  }
  else if(*isolver==7){
#ifdef PARDISO
    pardiso_solve(b,neq,symmetryflag,inputformat,&nrhs);
#endif
  }
  else if(*isolver==8){
#ifdef PASTIX
#ifdef PARDISO
    pardiso_solve(b,neq,symmetryflag,inputformat,&nrhs);
#else
    pastix_solve(b,neq,symmetryflag,&nrhs);
#endif
#endif
  }
  else if(*isolver==9){
#ifdef MUMPS
    mumps_solve(b,neq,symmetryflag,inputformat,&nrhs);
#endif
  }
  eigenpurge(b,neq);
  return;
}

/* common null vectors of K and M: inverse iteration with D. The m vectors in
   s are M-orthonormal; their part is removed in each iteration, since the
   lowest eigenvectors are amplified nearly as much as a null vector. Then the
   null vectors are removed from s. y,c: work space */

static void eigennull(double *s,ITG *m,ITG *neq,double *ad,double *au,
		      double *adb,double *aub,ITG *jq,ITG *irow,ITG *isolver,
		      ITG *symmetryflag,ITG *inputformat,double *y,double *c){

  ITG i,j,it,idist=2,iseed[4]={1,3,5,7},ifound=1;

  long long n=*neq;

  double *x,sum,sumk,summ,sumd;

  while(ifound&&(nnull<EC_NNULL)){
    ifound=0;
    if(ynull==NULL){NNEW(ynull,double,2*n);}
    else{RENEW(ynull,double,2*(nnull+1)*n);}
    x=&ynull[2*nnull*n];
    FORTRAN(dlarnv,(&idist,iseed,neq,x));
    for(it=0;it<EC_NNULLIT;it++){
      for(i=0;i<n;i++){x[i]*=fabs(ad[i]);}
      eigensolve(x,neq,isolver,symmetryflag,inputformat);
      opmain(neq,x,y,adb,aub,jq,irow);
      for(j=0;j<*m;j++){
	sum=0.;
	for(i=0;i<n;i++){sum+=s[j*n+i]*y[i];}
	for(i=0;i<n;i++){x[i]-=sum*s[j*n+i];}
      }
      eigenpurge(x,neq);
      sum=0.;
      for(i=0;i<n;i++){sum+=fabs(ad[i])*x[i]*x[i];}
      if(!((sum>0.)&&(sum<=DBL_MAX))) break;
      sum=sqrt(sum);
      for(i=0;i<n;i++){x[i]/=sum;}

      /* K*x and M*x, relative to the diagonal terms */

      opmain(neq,x,y,ad,au,jq,irow);
      opmain(neq,x,c,adb,aub,jq,irow);
      sumk=0.;summ=0.;sumd=0.;
      for(i=0;i<n;i++){
	if(ad[i]!=0.) sumk+=y[i]*y[i]/fabs(ad[i]);
	if(adb[i]>0.) summ+=c[i]*c[i]/adb[i];
	sumd+=fabs(adb[i])*x[i]*x[i];
      }
      if((sumk<=EC_NULL*EC_NULL)&&(summ<=EC_NULL*EC_NULL*sumd)){
	for(i=0;i<n;i++){x[n+i]=fabs(ad[i])*x[i];}
	nnull++;ifound=1;
	break;
      }
    }
  }
  if(nnull>0){for(j=0;j<*m;j++){eigenpurge(&s[j*n],neq);}}
  return;
}

/* r=K*x-u*M*x, u: Rayleigh quotient of x (return value)
   y,c,xm,cm: work space */

static double eigenres(double *x,double *r,ITG *neq,double *ad,double *au,
		       double *adb,double *aub,ITG *jq,ITG *irow,double *y,
		       double *c,double *xm,double *cm){

  ITG i;

  double u,a;

  opacc(neq,x,y,c,ad,au,jq,irow);
  opacc(neq,x,xm,cm,adb,aub,jq,irow);
  u=dotacc(neq,x,y,c)/dotacc(neq,x,xm,cm);
  a=-u;
  for(i=0;i<*neq;i++){
    addprod(&a,&xm[i],&y[i],&c[i]);
    r[i]=y[i]+(c[i]+a*cm[i]);
  }
  return u;
}

/* verification of the ms vectors x in s before a search without count. An
   eigenvector e with the eigenvalue v, of which x contains the part p, is
   contained in w=(K-sigma*M)^-1*r with p*(v-u)/(v-sigma). In contrast to
   w^T*r nothing cancels in the length of w, whatever the side of sigma. The
   part of w in the space of the x is left out: it is large for values close
   to sigma, but it does not lead out of the space.
   s: the nev vectors and the verified ones of the others, m: their number
   ww: w of the nev vectors
   return value: number of the nev vectors which are not verified */

static ITG eigenverify(double *s,ITG *m,ITG *ms,ITG *nev,double *ww,ITG *neq,
		       double *ad,double *au,double *adb,double *aub,ITG *jq,
		       ITG *irow,ITG *isolver,ITG *symmetryflag,
		       ITG *inputformat,double *y,double *c,double *xm,
		       double *cm,double *r){

  ITG i,j,k,nunv=0,*iok=NULL;

  long long n=*neq;

  double sum;

  NNEW(iok,ITG,*ms);
  for(j=0;j<*ms;j++){
    if(j<*nev){
      memcpy(r,&ww[j*n],sizeof(double)*n);
    }else{
      eigenres(&s[j*n],r,neq,ad,au,adb,aub,jq,irow,y,c,xm,cm);
      eigensolve(r,neq,isolver,symmetryflag,inputformat);
    }
    opmain(neq,r,y,adb,aub,jq,irow);
    for(k=0;k<*ms;k++){
      sum=0.;
      for(i=0;i<n;i++){sum+=s[k*n+i]*y[i];}
      for(i=0;i<n;i++){r[i]-=sum*s[k*n+i];}
    }
    opmain(neq,r,y,adb,aub,jq,irow);
    sum=0.;
    for(i=0;i<n;i++){sum+=r[i]*y[i];}
    iok[j]=(sum<=EC_PART*EC_PART);
  }
  *m=*nev;
  for(j=0;j<*ms;j++){
    if(j<*nev){
      if(iok[j]==0) nunv++;
    }else if(iok[j]){
      if(j!=*m) memcpy(&s[*m*n],&s[j*n],sizeof(double)*n);
      (*m)++;
    }
  }
  SFREE(iok);

  return nunv;
}

/* removing the factorization before a recalculation (PaStiX and MUMPS reuse
   their data, MUMPS its analysis, in the next factorization) */

static void eigencleanup(ITG *isolver,ITG *neq,ITG *symmetryflag,
			 ITG *inputformat){

  if(*isolver==0){
#ifdef SPOOLES
    spooles_cleanup();
#endif
  }
  else if((*isolver==7)||(*isolver==8)){
#ifdef PARDISO
    pardiso_cleanup(neq,symmetryflag,inputformat);
#endif
  }
  return;
}
/* OP=(K-sigma*M)^-1*M is applied to the vectors k,k+1,.. of s: this removes
   their parts without mass (step 2). m: number of vectors in s */

static void eigenop(double *s,ITG *k,ITG *m,ITG *neq,double *adb,double *aub,
		    ITG *jq,ITG *irow,ITG *isolver,ITG *symmetryflag,
		    ITG *inputformat,double *y){

  ITG j;

  long long n=*neq;

  double *x;

  for(j=*k;j<*m;j++){
    opmain(neq,&s[j*n],y,adb,aub,jq,irow);
    x=&s[*k*n];
    memcpy(x,y,sizeof(double)*n);
    eigensolve(x,neq,isolver,symmetryflag,inputformat);
    if(eigenorth(s,k,neq,x,y,adb,aub,jq,irow)>0.) (*k)++;
  }
  *m=*k;
  return;
}

/* step 2: EC_NPLUS eigenvectors outside the m columns of s are added to s,
   for cyclic symmetry with their partners. After each solution the part in
   s is removed (twice, because of rounding), so ARPACK works with P*OP*P, P:
   M-orthogonal projection. ARPACK applies this operator to the start vector
   first: the latter need not be projected.
   return value: 0 if ARPACK did not converge or if a vector has no mass,
                 2 if no mass is left outside s: the list is complete,
                 else 1 */

static ITG eigensearch(double *s,ITG *m,ITG *neq,double *adb,double *aub,
		       ITG *jq,ITG *irow,double *sigma,ITG *isolver,
		       ITG *symmetryflag,ITG *inputformat,ITG *icyclic,
		       ITG *iseed,double *b){

  char bmat[2]="G",which[3]="LM",howmny[2]="A";

  ITG i,j,k,idist=2,ido=0,nplus=EC_NPLUS,ncv=EC_NCV,iparam[11],ipntr[14],
    lworkl=EC_NCV*(EC_NCV+8),info=1,rvec=1,*select=NULL,nh=*neq/2,
    nrest=*neq-*m,nout=0,nfew=0;

  long long n=*neq;

  double *resid=NULL,*v=NULL,*workd=NULL,*workl=NULL,*x,*y,d[EC_NPLUS],
    tol=EC_TOLS,sum,part;

  /* only few directions are left: random vectors are added until there is no
     mass outside s. If M*y=0 each eigenvector x with a finite eigenvalue
     fulfills y^T*K*x=0, and so does each vector to which OP is applied. A
     random vector does not: x^T*K*x would be far too large, and an
     eigenvector which is still missing would not get into the list. The
     vectors x of Rayleigh-Ritz are not quite M-orthogonal, but eigenfull
     needs this: they are orthogonalized once more. If eigenorth rejects one
     of them (return value <=0, not used here) a remainder without mass stays
     in s: Rayleigh-Ritz may fail or the proof may be lost, which is
     reported. Leaving such a vector out was tried with test models: no list
     became better and one became worse. Step 8 checks the small models */

  if(nrest<=EC_NCV){
    for(j=0;j<*m;j++){
      eigenorth(s,&j,neq,&s[j*n],b,adb,aub,jq,irow);
    }
    for(k=0;k<nrest;k++){
      x=&s[*m*n];
      FORTRAN(dlarnv,(&idist,iseed,neq,b));
      opmain(neq,b,x,adb,aub,jq,irow);
      eigensolve(x,neq,isolver,symmetryflag,inputformat);
      if(eigenorth(s,m,neq,x,b,adb,aub,jq,irow)>0.) (*m)++;
    }
    return 1+eigenfull(s,m,neq,b,adb,aub,jq,irow);
  }

  NNEW(resid,double,n);
  NNEW(v,double,EC_NCV*n);
  NNEW(workd,double,3*n);
  NNEW(workl,double,lworkl);
  NNEW(select,ITG,EC_NCV);
  for(i=0;i<11;i++){iparam[i]=0;}
  iparam[0]=1;iparam[2]=EC_MXITER;iparam[3]=1;iparam[6]=3;

  /* info=1: start vector in resid */

  FORTRAN(dlarnv,(&idist,iseed,neq,resid));

  while(1){
    FORTRAN(dsaupd,(&ido,bmat,neq,which,&nplus,&tol,resid,&ncv,v,neq,iparam,
		    ipntr,workd,workl,&lworkl,&info));
    if((ido!=-1)&&(ido!=1)&&(ido!=2)) break;
    x=&workd[ipntr[0]-1];y=&workd[ipntr[1]-1];
    if(ido==1){
      memcpy(y,&workd[ipntr[2]-1],sizeof(double)*n);
    }else{
      opmain(neq,x,y,adb,aub,jq,irow);
    }
    if(ido==2) continue;
    eigensolve(y,neq,isolver,symmetryflag,inputformat);
    for(k=0;k<2;k++){
      opmain(neq,y,b,adb,aub,jq,irow);
      for(j=0;j<*m;j++){
	sum=0.;
	for(i=0;i<n;i++){sum+=s[j*n+i]*b[i];}
	for(i=0;i<n;i++){y[i]-=sum*s[j*n+i];}
      }
    }
  }

  if((info==0)&&(iparam[4]>=nplus)){
    FORTRAN(dseupd,(&rvec,howmny,select,d,v,neq,sigma,bmat,neq,which,&nplus,
		    &tol,resid,&ncv,v,neq,iparam,ipntr,workd,workl,&lworkl,
		    &info));
  }else{
    nfew=(info==-9999);
    info=1;
  }
  if(info==0){
    for(j=0;j<nplus;j++){
      for(k=0;k<=*icyclic;k++){
	x=&s[*m*n];
	if(k==0){
	  memcpy(x,&v[j*n],sizeof(double)*n);
	}else{
	  for(i=0;i<nh;i++){x[i]=-v[j*n+nh+i];x[nh+i]=v[j*n+i];}
	}
	part=eigenorth(s,m,neq,x,b,adb,aub,jq,irow);
	if(part>EC_PART){(*m)++;}else{nout++;}
	if(part<0.) info=1;
      }
    }
  }
  SFREE(resid);SFREE(v);SFREE(workd);SFREE(workl);SFREE(select);

  /* info=-9999: fewer than EC_NCV independent vectors with mass exist outside
     s. This is no failure: all of them are added */

  if(nfew){
    for(k=0;k<EC_NCV;k++){
      x=&s[*m*n];
      FORTRAN(dlarnv,(&idist,iseed,neq,b));
      opmain(neq,b,x,adb,aub,jq,irow);
      eigensolve(x,neq,isolver,symmetryflag,inputformat);
      if(!(eigenorth(s,m,neq,x,b,adb,aub,jq,irow)>0.)) break;
      (*m)++;
    }
  }

  /* ARPACK fails too if there is nothing left to be found */

  if((info!=0)||(nout>0)){
    if(eigenfull(s,m,neq,b,adb,aub,jq,irow)) return 2;
  }

  return (info==0);
}

/* new factorization K-shift*M; the old one is removed
   return value: number of negative pivots, -1: not known, -2: an external
   solver library has the factorization and gives no signs, -3: there is no
   factorization (MUMPS; for SPOOLES this is -1)
   There is no branch for PARDISO: this routine is called only where
   there is a count, and eigensigns() is 0 for PARDISO */

static ITG eigenfactor(double *shift,ITG *nfac,double *ad,double *au,
		       double *adb,double *aub,ITG *icol,ITG *irow,ITG *neq,
		       ITG *nzs,ITG *jq,ITG *nzs3,ITG *isolver,
		       ITG *symmetryflag,ITG *inputformat){

  ITG nneg=-1;

  eigencleanup(isolver,neq,symmetryflag,inputformat);
  (*nfac)++;
  if(*isolver==0){
#ifdef SPOOLES
    nneg=spooles_inertia(ad,au,adb,aub,shift,icol,irow,neq,nzs,symmetryflag,
			 inputformat,nzs3);
#endif
  }else if(*isolver==9){
#ifdef MUMPS
    nneg=mumps_inertia(ad,au,adb,aub,shift,icol,irow,neq,nzs,symmetryflag,
		       inputformat,jq,nzs3);
#endif
  }else{
#if defined(PASTIX) && !defined(PARDISO)
    ITG k=pastix_nfactor;

    pastix_factor_main(ad,au,adb,aub,shift,icol,irow,neq,nzs,symmetryflag,
		       inputformat,jq,nzs3);
    nneg=(pastix_nfactor>k)?pastix_inertia(neq):-2;
#endif
  }
  return nneg;
}

/* 1 if the solver gives the signs of the pivots */

static ITG eigensigns(ITG *isolver){

#ifdef SPOOLES
  if(*isolver==0) return EC_COUNT;
#endif
#if defined(PASTIX) && !defined(PARDISO)
  if(*isolver==8) return EC_COUNT;
#endif
#ifdef MUMPS
  if((*isolver==9)&&mumps_has_inertia()) return EC_COUNT;
#endif
  return 0;
}

/* step 6: number of eigenvalues below tau. tau is EC_DTAU below the last
   value, at least EC_RND times the rounding errors away from every known
   value (rounding errors of that value). At most two shifts are tried. On
   return the factorization of K-tau*M is in memory if the result is >=0
   return value: <0: no count, -1: no pivot signs (external solver library)
			      -2: pivots were replaced, or singular matrix
			      -3: rounding errors
			      -4: rigid body modes only */

static ITG eigencount(double *u,double *rnd,ITG *nev,double *tau,ITG *nfac,
		      double *ad,double *au,double *adb,double *aub,
		      ITG *icol,ITG *irow,ITG *neq,ITG *nzs,ITG *jq,ITG *nzs3,
		      ITG *isolver,ITG *symmetryflag,ITG *inputformat,
		      ITG *icyclic){

  ITG j,k,itry,kbest,kold=-1,nneg=-1,nfound,ierr=-3;

  double a=fabs(u[*nev-1]),dl,gap,best,t,f[3]={1.,0.5,2.};

  k=0;
  for(j=0;j<*nev;j++){if(fabs(u[j])<=EC_RND*rnd[j]) k++;}
  if(k==*nev) return -4;

  dl=EC_DTAU*a;
  if(dl<EC_RND*rnd[*nev-1]) dl=EC_RND*rnd[*nev-1];
  if(!(dl<=0.1*a)) return -3;

  for(itry=0;itry<2;itry++){

    /* the shift which is farthest from the known values; a distance of
       dl/2 is sufficient */

    kbest=-1;best=0.;
    for(k=0;k<3;k++){
      if(k==kold) continue;
      t=u[*nev-1]-f[k]*dl;
      gap=0.5*dl;
      for(j=0;j<*nev;j++){
	if(fabs(u[j]-t)<gap) gap=fabs(u[j]-t);
	if(fabs(u[j]-t)<EC_RND*rnd[j]) gap=0.;
      }
      if(gap>best*(1.+EC_TOL)){best=gap;kbest=k;}
    }
    if(kbest<0) return ierr;
    kold=kbest;
    *tau=u[*nev-1]-f[kbest]*dl;

    nneg=eigenfactor(tau,nfac,ad,au,adb,aub,icol,irow,neq,nzs,jq,nzs3,isolver,
		     symmetryflag,inputformat);
    if(nneg==-2) return -1;
    if(nneg<0){ierr=-2;continue;}

    /* fewer eigenvalues than found, or an odd number for cyclic symmetry:
       wrong pivot signs */

    nfound=0;
    for(j=0;j<*nev;j++){if(u[j]<*tau) nfound++;}
    if((nneg>=nfound)&&((*icyclic==0)||(nneg%2==0))) return nneg;
    ierr=-3;
  }
  return ierr;
}

/* step 8: largest error which is accepted for the value u: tol*|u|. Only a
   value which is zero within the rounding errors (rigid body mode) is
   compared with rndlow: it is at most EC_SHI times the rounding errors of K,
   or, if the node has no stiffness at all (rnd=0), negligible even compared
   with rndlow. A small value of any other kind has to be accurate relative to
   itself, even if rndlow, which follows the largest values, exceeds it */

static double eigenlimit(double *u,double *rnd,double *umax,double *rndlow,
			 double tol){

  double a=fabs(*u),e=tol*a;

  if((a<EC_LOW**umax)&&(e<*rndlow)&&
     ((a<=EC_SHI**rnd)||(a<=EC_RND*DBL_EPSILON**rndlow))) e=*rndlow;

  return e;
}

/* step 8: the nev lowest eigenvalues of a very small model from the complete
   dense matrices, i.e. Rayleigh-Ritz with all unit vectors:

   M*x=v*(K+a*M)*x, v=1/(u+a)

   The common null vectors y of K and M are fixed by h=h+D*y*y^T*D: then they
   belong to v=0 and all other vectors remain as they are.

   K+a*M is positive definite if -a is below all eigenvalues. A direction y
   with M*y=0 is an eigenvector for v=0; the lowest u belong to the largest v,
   and their vectors x fulfill y^T*K*x=0 by themselves. So the n values v
   contain every finite eigenvalue, each with its multiplicity: none can be
   missing, and parts without mass cannot occur (LAPACK is backward stable).

   a: the smallest k_ii/m_ii is a Rayleigh quotient, hence not below the
   lowest eigenvalue; k_ii=0 fixes no scale and is left out, wherever it
   occurs. a is multiplied by 10 as long as K+a*M is not positive definite.
   Then it is set to twice the largest |u| of the nev values, as in steps 1 to
   7: the error of u=1/v-a is about DBL_EPSILON*a, so a must not follow values
   beyond nev, which may be larger by any factor. Only if all nev values are
   zero within the rounding errors (rigid body modes) a is twice the largest
   |u| of nev+EC_NPLUS values, but not below EC_SHI times the rounding errors
   of K. For this decision the smaller one of 1/v-a and of the Rayleigh
   quotient is used: the first one has the error DBL_EPSILON*a, the second one
   is too large if x contains a part without mass.

   check: the error of u is about r^T*(K+a*M)^-1*r, r=K*x-u*M*x. The vectors
   of all n values give (K+a*M)^-1=X*X^T, so this is the sum of (X^T*r)^2:
   nothing cancels. This is too small for a mixture of two vectors of the list
   whose values are both far below a: they are equal seen from -a. Such a
   mixture is contained in h=x_k^T*r=x_k^T*K*x_j. It changes u_j by about
   h^2/|u_k-u_j| and by not more than |h|; this is added. So a list whose
   values differ by more than about 1/DBL_EPSILON is not accepted. The limits
   are those of eigenlimit.

   s,u,rnd: at least nev, at most nev+EC_NPLUS vectors, eigenvalues and
	    rounding errors; the vectors are M-orthogonal and normalized
   umax: largest |u|, rndlow: absolute error of values below EC_LOW*umax
   return value: 1 if all nev values are accurate, else 0 */

static ITG eigendense(ITG *nev,ITG *neq,double *ad,double *au,double *adb,
		      double *aub,ITG *jq,ITG *irow,double *s,double *u,
		      double *rnd,double *umax,double *rndlow){

  char jobz[2]="V",uplo[2]="U";

  ITG i,j,m=0,itry,itype=1,lwork=34**neq,info,iok=0;

  long long n=*neq,k,l;

  double *g=NULL,*h=NULL,*v=NULL,*work=NULL,*y,*c,*xm,*cm,*r,*x,a=0.,b,sum,
    err,ushift,a1,gap;

  for(i=0;i<n;i++){
    if(adb[i]>0.){
      b=2.*fabs(ad[i])/adb[i];
      if((b>0.)&&((a==0.)||(b<a))) a=b;
    }
  }
  if(!((a>0.)&&(a<=DBL_MAX))) return 0;

  NNEW(g,double,n*n);
  NNEW(h,double,n*n);
  NNEW(v,double,n);
  NNEW(work,double,(lwork>5*n)?lwork:5*n);
  y=work;c=&work[n];xm=&work[2*n];cm=&work[3*n];r=&work[4*n];

  for(itry=0;itry<EC_NDENSE;itry++){

    /* upper triangles: g=M, h=K+a*M; storage as in op.f */

    for(l=0;l<n*n;l++){g[l]=0.;h[l]=0.;}
    for(j=0;j<n;j++){
      g[j*n+j]=adb[j];h[j*n+j]=ad[j]+a*adb[j];
      for(l=jq[j]-1;l<jq[j+1]-1;l++){
	i=irow[l]-1;
	k=(i<j)?j*n+i:i*n+j;
	g[k]=aub[l];h[k]=au[l]+a*aub[l];
      }
      for(k=0;k<nnull;k++){
	r=&ynull[(2*k+1)*n];
	for(i=0;i<=j;i++){h[j*n+i]+=r[i]*r[j];}
      }
    }
    r=&work[4*n];
    FORTRAN(dsygv,(&itype,jobz,uplo,neq,g,neq,h,neq,v,work,&lwork,&info));
    if(info>n){a*=10.;continue;}
    if((info!=0)||(!(v[n-*nev]>0.))) break;

    /* the largest v belong to the lowest u. A vector without mass ends the
       list */

    *umax=0.;ushift=0.;b=0.;
    for(m=0;(m<n)&&(m<*nev+EC_NPLUS);m++){
      x=&s[m*n];
      memcpy(x,&g[(n-1-m)*n],sizeof(double)*n);
      if(!(eigenorth(s,&m,neq,x,y,adb,aub,jq,irow)>0.)) break;
      u[m]=1./v[n-1-m]-a;
      rnd[m]=0.;
      for(i=0;i<n;i++){rnd[m]+=fabs(ad[i])*x[i]*x[i];}
      rnd[m]*=DBL_EPSILON;
      if(fabs(u[m])>*umax) *umax=fabs(u[m]);
      if(m<*nev){
	if(rnd[m]>b) b=rnd[m];
	a1=fabs(eigenres(x,r,neq,ad,au,adb,aub,jq,irow,y,c,xm,cm));
	if(a1>fabs(u[m])) a1=fabs(u[m]);
	if(a1>ushift) ushift=a1;
      }
    }
    if(m<*nev) break;

    /* the new a: from the nev values if one of them is not zero (the second
       limit is that of eigenlimit), else from nev+EC_NPLUS values */

    b*=EC_SHI;
    if((ushift>b)&&(ushift>EC_RND*DBL_EPSILON*100.*DBL_EPSILON*a)){
      b=2.*ushift;
    }else if(b<2.**umax){
      b=2.**umax;
    }
    if((a>=0.5*b)&&(a<=2.*b)){iok=1;break;}
    a=b;
  }

  /* g: all n vectors X */

  if(iok){
    *rndlow=0.;
    for(j=0;j<*nev;j++){
      u[j]=eigenres(&s[j*n],r,neq,ad,au,adb,aub,jq,irow,y,c,xm,cm);
      if((fabs(u[j])<EC_LOW**umax)&&(rnd[j]>*rndlow)) *rndlow=rnd[j];
    }
    *rndlow=EC_RND**rndlow+100.*DBL_EPSILON*a;
    for(j=0;(j<*nev)&&iok;j++){
      eigenres(&s[j*n],r,neq,ad,au,adb,aub,jq,irow,y,c,xm,cm);
      err=0.;
      for(k=0;k<n;k++){
	sum=0.;
	for(i=0;i<n;i++){sum+=g[k*n+i]*r[i];}
	err+=sum*sum;
      }

      /* mixture with the other vectors of the list */

      for(k=0;k<*nev;k++){
	sum=0.;
	for(i=0;i<n;i++){sum+=s[k*n+i]*r[i];}
	sum=fabs(sum);gap=fabs(u[k]-u[j]);
	err+=(sum<gap)?sum*(sum/gap):sum;
      }
      if(!(err<=eigenlimit(&u[j],&rnd[j],umax,rndlow,EC_ERR))) iok=0;
    }
  }
  SFREE(g);SFREE(h);SFREE(v);SFREE(work);

  return iok;
}

/* 1 if tau is at most EC_DTAU below the last value: the complete list is
   counted */

static ITG eigenclose(double *u,ITG *nev,double *tau){

  double a=u[*nev-1];

  return (a-*tau<=EC_DTAU*(1.+EC_TOL)*fabs(a));
}

/* arguments which are changed (all scalars are passed by address, as in the
   other solver routines; the steps are described at the top of this file):
   d,z        eigenvalues and eigenvectors of ARPACK; changed if not accepted
   nev,ncv    a repeated calculation may ask for more values; at the end they
              are those of the user again. nev is smaller if the model has
              fewer finite eigenvalues
   sigma      new shift if the return value is 1; at the end it may be the
              shift of the count (the caller does not use it any more)
   info       info of dseupd; set to 0 if d and z are replaced
   ieig       counters, see above
   taumin     see above
   sp         address of a pointer: the field is allocated here in the first
              call, may be moved by RENEW, is needed in the next call and
              freed in the last one
   arguments which are only read:
   ad..aub    K and M, icol,jq,irow,nzs,nzs3: their structure (see arpack.c)
   isolver    0: SPOOLES, 7: PARDISO, 8: PaStiX, 9: MUMPS
   infoaupd   info of dsaupd, nconv: number of converged values (iparam[4])
   icyclic    1 for cyclic symmetry (arpackcs.c), else 0 */

ITG eigencheck(double *d,double *z,ITG *nev,ITG *ncv,ITG *neq,double *ad,
	       double *au,double *adb,double *aub,ITG *icol,ITG *jq,
	       ITG *irow,ITG *nzs,ITG *nzs3,double *sigma,ITG *isolver,
	       ITG *infoaupd,ITG *info,ITG *nconv,ITG *symmetryflag,
	       ITG *inputformat,ITG *icyclic,ITG *ieig,double *taumin,
	       double **sp){

  char *env;

  const char *reason[6]={"no pivot signs with this solver",
			 "pivots were replaced or the matrix is singular",
			 "rounding errors","rigid body modes only",
			 "too many skipped eigenvalues",
			 "modes with neither stiffness nor mass"};

  ITG i,j,k,m=0,ms=0,ipass=0,npass=EC_NPASS,iarfail,ifirst,iritz=0,isearch=0,
    nbad=*nev,nchg=0,nzero=0,nlow=0,nlower=0,nh=*neq/2,iseed[4]={2,4,6,9},nz=0,
    icount=0,nneg=-1,nmiss=0,nskip=0,nosign,isigns=eigensigns(isolver),icorr=0,
    iconf=0,idist=2,ishift,nt,iunv=0,nopen,mz,idense=0,nnulold,
    *ncalc=&ieig[0],*istep=&ieig[1],*nevuser=&ieig[2],*ncvuser=&ieig[3],
    *nvec=&ieig[4],*nfac=&ieig[5],*nmin=&ieig[6],*iaupd=&ieig[7],
    *naupd=&ieig[8],*ieupd=&ieig[9],*nask=&ieig[10],*nfew=&ieig[11];

  /* sizes such as (2*nev+30)*neq may exceed a 4-byte ITG */

  long long n=*neq;

  /* nfin: number of finite eigenvalues, 0: at least nev */

  ITG nfin=0;

  double *s=*sp,*wt=NULL,*work=NULL,*u=NULL,*uold=NULL,*err=NULL,*rnd=NULL,*q=NULL,
    *x,*y,*c,*r,*xm,*cm,a,umax=0.,ushift,uplus,rndlow,rndmax=0.,rndnev,
    tolu,tole,part,tau=0.,sigma0=*sigma,*sd=NULL,*ud=NULL,*rd=NULL,umaxd,
    rndlowd;

  /* only the symmetric case; eigensolve and eigencleanup cover SPOOLES,
     PARDISO, PaStiX and MUMPS only */

  if((*isolver!=0)&&(*isolver!=7)&&(*isolver!=8)&&(*isolver!=9)) return 0;
  if(*symmetryflag!=0) return 0;

  /* CCX_EIGENCHECK=0: list of ARPACK as it is */

  env=getenv("CCX_EIGENCHECK");
  if((env!=NULL)&&(strcmp(env,"0")==0)){
    printf(" *INFO in eigencheck: the eigenvalues are not checked");
    printf(" (CCX_EIGENCHECK=0)\n\n");
    return 0;
  }

  /* ARPACK failed (the info of dsaupd is overwritten by dseupd) */

  ifirst=(*ncalc==0)&&(*istep==0);
  iarfail=(*infoaupd!=0)||(*info!=0)||(*nconv<*nev);
  if(ifirst&&iarfail) return 0;

  /* in a new calculation s contains the vectors x of the previous call. If
     ARPACK fails now steps 2 to 6 are done with them alone */

  if(iarfail){
    printf(" *INFO in eigencheck: ARPACK did not converge in a repeated\n");
    printf("       calculation (shift: %e, ",*sigma);
    if(*infoaupd!=0){
      *iaupd=*infoaupd;*naupd=*nconv;
      printf("dsaupd: info=%" ITGFORMAT ");\n",*infoaupd);
    }else if(*info!=0){
      *ieupd=*info;
      printf("dseupd: info=%" ITGFORMAT ");\n",*info);
    }else{
      *nask=*nev;*nfew=*nconv;
      printf("converged: %" ITGFORMAT " of %" ITGFORMAT ");\n",*nconv,*nev);
    }
    printf("       its result is not used, the eigenvalues are determined\n");
    printf("       without it\n\n");
  }

  (*nfac)++;

  /* another start vector for the search in each call: the parts of the old one
     in the eigenspaces are in s already */

  iseed[0]=*nfac%4096;
  if(ifirst){
    *nevuser=*nev;*ncvuser=*ncv;
    NNEW(s,double,((2+*icyclic)**nev+EC_NADD+EC_NCV)*n);
  }else{
    m=*nvec;
    if(iarfail&&(m>0)){*nev=m;nbad=m;}
  }
  NNEW(work,double,5*n);
  y=work;c=&work[n];xm=&work[2*n];cm=&work[3*n];r=&work[4*n];
  NNEW(u,double,*nev+EC_NADD);
  NNEW(rnd,double,*nev+EC_NADD);
  NNEW(uold,double,*nev);
  NNEW(err,double,*nev);
  NNEW(q,double,*nev);

  /* step 1: z and, for cyclic symmetry, the partners (-xi,xr)
     nz: number of vectors z which are M-orthogonal to the previous ones.
     A vector with a very small part outside s is not added to s: this part
     consists of errors */

  if(!iarfail){
    for(k=0;k<=*icyclic;k++){
      for(j=0;j<*nev;j++){
	x=&s[m*n];
	if(k==0){
	  memcpy(x,&z[j*n],sizeof(double)*n);
	}else{
	  for(i=0;i<nh;i++){x[i]=-z[j*n+nh+i];x[nh+i]=z[j*n+i];}
	}
	part=eigenorth(s,&m,neq,x,y,adb,aub,jq,irow);
	if((k==0)&&(part>0.)&&(part*part>1.-EC_TOL)) nz++;
	if(part>EC_PART) m++;
      }
    }
  }

  /* common null vectors of K and M; nnulold: those of the previous call */

  nnulold=nnull;
  eigennull(s,&m,neq,ad,au,adb,aub,jq,irow,isolver,symmetryflag,inputformat,
	    y,c);
  if(nnull>nnulold){
    printf(" *INFO in eigencheck: %" ITGFORMAT " mode(s) with neither",nnull);
    printf(" stiffness\n       nor mass (reduced integration) are left out\n\n");
  }
  if(nnull>0) isigns=0;

  mz=m;
  memcpy(uold,d,sizeof(double)**nev);

  while(1){
    for(;ipass<npass;ipass++){

      /* without count: verification of the vectors x; the vectors z are not
	 verified */

      iunv=(isigns==0);
      if(iunv&&(ipass>0)){
	iunv=(eigenverify(s,&m,&ms,nev,&s[(ms+EC_NCV)*n],neq,ad,au,adb,aub,jq,
			  irow,isolver,symmetryflag,inputformat,y,c,xm,cm,
			  r)>0);
      }

      /* step 2 */

      isearch=eigensearch(s,&m,neq,adb,aub,jq,irow,sigma,isolver,
			  symmetryflag,inputformat,icyclic,iseed,y);

      /* the vectors w of the previous pass come last: if x is accurate, w
	 consists of rounding errors. If no mass is left outside s there is no
	 w: it would be rejected by eigenorth. But the vectors of s may contain
	 parts without mass, and the value of an eigenvector which is still
	 missing in the list would be too large. OP removes these parts. It is
	 applied to all vectors of s, except the nev vectors x if they are
	 accurate and, at first, the vectors z, which are checked in step 5 */

      if(isearch==2){
	k=(nbad>0)?0:*nev;
	if(ifirst&&(ipass==0)) k=mz;
	eigenop(s,&k,&m,neq,adb,aub,jq,irow,isolver,symmetryflag,
		inputformat,y);
	if(!eigenfull(s,&m,neq,y,adb,aub,jq,irow)) isearch=1;
      }else if(ipass>0){
	for(j=0;j<*nev;j++){
	  x=&s[m*n];
	  if(m!=ms+EC_NCV+j){
	    memcpy(x,&s[(ms+EC_NCV+j)*n],sizeof(double)*n);
	  }
	  if(eigenorth(s,&m,neq,x,y,adb,aub,jq,irow)>0.) m++;
	}
      }

      /* fewer than nev vectors with mass: random vectors, OP applied. The
	 vectors of s may contain large parts without mass: then the mass
	 outside s is not accurate */

      if((m<*nev)&&(isearch!=2)){
	k=0;
	eigenop(s,&k,&m,neq,adb,aub,jq,irow,isolver,symmetryflag,
		inputformat,y);
      }
      for(k=0;(k<*nev)&&(m<*nev);k++){
	x=&s[m*n];
	FORTRAN(dlarnv,(&idist,iseed,neq,y));
	opmain(neq,y,x,adb,aub,jq,irow);
	eigensolve(x,neq,isolver,symmetryflag,inputformat);
	if(eigenorth(s,&m,neq,x,y,adb,aub,jq,irow)>0.) m++;
      }

      /* no mass is left outside s: all other eigenvalues are infinite */

      if((m>0)&&(m<*nev)&&
	 ((isearch==2)||eigenfull(s,&m,neq,y,adb,aub,jq,irow))){
	nfin=m;*nev=m;
	if(m<*nevuser){
	  printf(" *INFO in eigencheck: the mass matrix is singular, the model");
	  printf(" has only\n       %" ITGFORMAT " finite eigenvalue(s);",m);
	  printf(" number requested: %" ITGFORMAT "\n\n",*nevuser);
	  *nevuser=m;
	}
      }

      /* step 3 */

      if(m<*nev) break;
      k=*nev+EC_NADD;
      if(k>m) k=m;
      if(!eigenritz(s,&m,&k,nev,neq,ad,au,adb,aub,jq,irow,sigma,u,q,
		    iarfail?EC_NRETRY:0)){

	/* without count the previous list need not be verified */

	if(isigns==0) nchg++;
	break;
      }
      ms=k;
      iritz=1;

      /* rnd: estimate of the rounding errors of K, i.e. of the change of u if
	 the terms of K are changed in the last digit
	 umax: largest of nev+EC_NPLUS values: if only rigid body modes are
	 requested an elastic one shows that they are zero
	 uplus: the same without values at the level of the rounding errors,
	 at least such that the shift -0.1*uplus is EC_RND*rndnev or more
	 ushift: largest of the nev values of this kind
	 rndnev: largest rnd of the nev values */

      umax=0.;ushift=0.;uplus=0.;rndnev=0.;
      for(j=0;(j<ms)&&(j<*nev+EC_NPLUS);j++){
	x=&s[j*n];
	rnd[j]=0.;
	for(i=0;i<n;i++){rnd[j]+=fabs(ad[i])*x[i]*x[i];}
	rnd[j]*=DBL_EPSILON;
	a=fabs(u[j]);
	if(a>umax) umax=a;
	if((a>EC_RND*rnd[j])&&(a>uplus)) uplus=a;
	if(j<*nev){
	  ushift=uplus;
	  if(rnd[j]>rndnev) rndnev=rnd[j];
	}
      }
      if((uplus>0.)&&(uplus<10.*EC_RND*rndnev)) uplus=10.*EC_RND*rndnev;

      /* sigma is not suited to the eigenvalues: new shift. A negative one
	 which is too large is no error, but the convergence is slow and
	 w^T*r is too small by a factor of about 1+|sigma|/u: it is only
	 changed after a pass, when the values u are accurate; there is one
	 more pass for it (step 5). The shift tau of the count is not
	 changed */

      a=(*sigma>0.)?0.5*ushift:2.*uplus;
      ishift=(icount==0)&&(fabs(*sigma)>a)&&(a>0.)&&(*ncalc<EC_NCALC-1);
      if(ishift&&((*sigma>0.)||(ipass>0))){
	*sigma=-0.1*((ushift>EC_SHI*rndnev)?ushift:uplus);
	(*ncalc)++;
	*nvec=*nev;
	*sp=s;
	eigencleanup(isolver,neq,symmetryflag,inputformat);
	SFREE(work);SFREE(u);SFREE(uold);SFREE(err);SFREE(rnd);SFREE(q);
	return 1;
      }

      /* step 4: w is stored behind the vectors x and the room for step 2 */

      nt=eigenthreads(*nev);
      NNEW(wt,double,4*nt*n);
#pragma omp parallel for schedule(dynamic,1) num_threads(nt)
      for(j=0;j<*nev;j++){
	double *yt=&wt[4*eigenthread()*n];
	u[j]=eigenres(&s[j*n],&s[(ms+EC_NCV+j)*n],neq,ad,au,adb,aub,jq,irow,
		      yt,yt+n,yt+2*n,yt+3*n);
      }
      SFREE(wt);

      rndlow=0.;
      for(j=0;j<*nev;j++){
	if((fabs(u[j])<EC_LOW*umax)&&(rnd[j]>rndlow)) rndlow=rnd[j];

	x=&s[(ms+EC_NCV+j)*n];
	memcpy(r,x,sizeof(double)*n);
	eigensolve(x,neq,isolver,symmetryflag,inputformat);
	err[j]=0.;
	for(i=0;i<n;i++){err[j]+=x[i]*r[i];}
	err[j]=fabs(err[j]);
      }
      rndlow=EC_RND*rndlow+100.*DBL_EPSILON*fabs(*sigma);

      /* step 5: nbad: values which are not accurate, nchg: values which
	 differ from the previous list. Cyclic symmetry: the eigenvalues have
	 to occur in pairs (the last one may be cut off). If nz=nev the
	 vectors z are the first nev columns of s, up to parts which change
	 the Rayleigh quotients by less than EC_TOL */

      nbad=0;nchg=(isearch==0)||ishift;
      for(j=0;j<*nev;j++){
	a=fabs(u[j]);
	tolu=EC_TOL*a;tole=EC_ERR*a;
	if(a<EC_LOW*umax){
	  if(tolu<rndlow) tolu=rndlow;
	  if(tole<rndlow) tole=rndlow;
	}
	if(!(err[j]<=tole)){
	  nbad++;
	}else if((*icyclic==1)&&(j%2==1)&&(fabs(u[j]-u[j-1])>2.*tolu)){
	  nbad++;
	}else if(!(fabs(u[j]-uold[j])<=tolu)){
	  nchg++;
	}else if(ifirst&&(ipass==0)&&
		 ((nz<*nev)||(!(fabs(q[j]-uold[j])<=tolu)))){
	  nchg++;
	}
      }

      /* eigenvalues below tau which are still missing */

      if(nneg>=0){
	nmiss=nneg;
	for(j=0;j<ms;j++){if(u[j]<tau) nmiss--;}
      }
      if(isearch==2) iunv=0;
      if((nbad>0)||(nchg>0)||(nmiss>0)){
	icorr=1;
      }else if(iunv==0){
	break;
      }

      /* s: x; w is added after the next step 2 */

      m=ms;
      memcpy(uold,u,sizeof(double)**nev);
    }
    if((ipass==npass)&&iunv) nchg++;

    /* step 6: only for accurate values; isigns=0: there is no (more) count */

    if((iritz==0)||(nbad>0)||(nmiss!=0)||(isigns==0)) break;

    /* the count is confirmed by the nev values, which are accurate. If some
       of the values below tau are beyond nev, they are upper bounds only:
       new count below the new last value */

    if(icount>0){
      k=0;
      for(j=0;j<*nev;j++){if(u[j]<tau) k++;}
      if(k==nneg){
	if(eigenclose(u,nev,&tau)) break;

	/* the values between tau and the last one are not counted: one more
	   search */

	isigns=0;
      }else if(icount==EC_NCOUNT){
	nneg=-5;nchg++;
	break;
      }
    }
    if(isigns!=0){
      icount++;
      k=*nfac;
      nneg=eigencount(u,rnd,nev,&tau,nfac,ad,au,adb,aub,icol,irow,neq,nzs,jq,
		      nzs3,isolver,symmetryflag,inputformat,icyclic);
      if(nneg>=0){
	*nmin=nneg;*taumin=tau;
	nmiss=nneg;
	for(j=0;j<*nev;j++){if(u[j]<tau) nmiss--;}
	if((nmiss==0)&&eigenclose(u,nev,&tau)) break;

	/* the search is continued close to tau */

	*sigma=tau;
	if(nmiss>0){nskip+=nmiss;icorr=1;}
      }else{
	if(icount>1) nchg++;
	if(nchg>0) break;

	/* no count: back to the factorization for sigma */

	if(*nfac>k){
	  k=eigenfactor(sigma,nfac,ad,au,adb,aub,icol,irow,neq,nzs,jq,nzs3,
			isolver,symmetryflag,inputformat);
	  if(((k<0)&&(*isolver==0))||(k==-3)){nchg++;break;}
	}
      }

      /* nothing is missing below tau, or no count: one more search only */

      if(nmiss==0) isigns=0;
    }
    m=ms;
    memcpy(uold,u,sizeof(double)**nev);
    ipass++;
    npass=ipass+EC_NPASS;
  }

  /* the count shows whether the list is complete, not whether its values are
     accurate: it does not change nbad */

  if(nmiss<0){nneg=-3;nmiss=0;}

  /* no count now, but a previous one: it has to agree with the list (which may
     end below taumin) */

  if((nneg<0)&&(*nmin>0)){
    k=0;
    for(j=0;j<*nev;j++){if(u[j]<*taumin) k++;}
    if((k<*nmin)&&(k<*nev)){nneg=*nmin;nmiss=nneg-k;tau=*taumin;}
  }
  if(nneg>=0){

    /* iconf: all values were counted, except the last EC_DTAU */

    k=0;
    for(j=0;j<*nev;j++){if(u[j]<tau) k++;}
    iconf=(k==nneg)&&eigenclose(u,nev,&tau);
    if((nmiss==0)&&(nbad==0)){
      if(iconf) nchg=0;
      printf(" *INFO in eigencheck: %" ITGFORMAT " eigenvalue(s) below %e",
	     nneg,tau);
      printf(" were\n       counted with the pivot signs; none is missing\n");
      if(iconf==0){
	printf("       there. The values between %e and %e\n",tau,u[*nev-1]);
	printf("       are not counted\n");
      }
      if(*icyclic==1){
	printf("       (cyclic symmetry: each one is counted twice)\n");
      }
      if(nskip>0){
	printf("       %" ITGFORMAT " skipped eigenvalue(s) were found and",
	       nskip);
	printf(" added\n");
      }
      printf("\n");
    }
  }else if((iritz==1)&&(nbad==0)){
    printf(" *INFO in eigencheck: the eigenvalues could not be counted\n");
    printf("       (%s)%s\n\n",reason[((nneg==-1)&&(nnull>0))?5:-nneg-1],
	   (nchg==0)?"; the search\n       did not find a skipped eigenvalue":
	   "");
  }

  /* nopen: no sign that eigenvalues are missing, but no proof either that the
     list is complete */

  nopen=(nchg==0)&&(nmiss==0)&&(iconf==0)&&((nbad>0)||(isearch!=2));

  /* nosign: a count was tried, but an external solver library has the
     factorization */

  nosign=(icount>0)&&(nneg==-1);

  /* step 7: a warning remains: new calculation with more eigenvalues (nev<neq
     and, for cyclic symmetry, complete pairs). The vectors x are kept, and
     the shift of the last call as well */

  if((iritz==0)||(nbad>0)||(nchg>0)||(nmiss>0)){
    while(*istep<2){
      k=*nevuser+((*istep==0)?EC_NEV1:EC_NEV2);
      (*istep)++;
      if(*icyclic==1) k+=k%2;
      if(k>*neq-1) k=*neq-1;
      if((nfin>0)&&(k>nfin)) k=nfin;
      if(*icyclic==1) k-=k%2;
      if(k<=*nev) continue;
      printf(" *INFO in eigencheck: the eigenvalues could not be confirmed;\n");
      printf("       new calculation with %" ITGFORMAT " eigenvalues\n\n",k);
      if(iritz==1) *nvec=*nev;
      *nev=k;
      *ncv=5*k;
      if(*ncv>*neq) *ncv=*neq;
      *sigma=sigma0;
      RENEW(s,double,((2+*icyclic)*k+EC_NADD+EC_NCV)*n);
      *sp=s;
      eigencleanup(isolver,neq,symmetryflag,inputformat);
      SFREE(work);SFREE(u);SFREE(uold);SFREE(err);SFREE(rnd);SFREE(q);
      return 1;
    }
  }

  /* step 8: idense: 0: no accurate dense solution, 1: the list agrees with it,
     2: the list is replaced. Only the values requested by the user count */

  if((*neq<=EC_NDIR)||(*neq-*nevuser<=EC_NCV)){
    NNEW(sd,double,(*nevuser+EC_NPLUS)*n);
    NNEW(ud,double,*nevuser+EC_NPLUS);
    NNEW(rd,double,*nevuser+EC_NPLUS);
    if(eigendense(nevuser,neq,ad,au,adb,aub,jq,irow,sd,ud,rd,&umaxd,
		  &rndlowd)){
      idense=((iritz==1)&&(nbad==0))?1:2;
      rndlowd+=100.*DBL_EPSILON*fabs(*sigma);
      for(j=0;j<*nevuser;j++){
	a=(icorr||(!ifirst))?u[j]:d[j];
	tolu=eigenlimit(&ud[j],&rd[j],&umaxd,&rndlowd,EC_TOL);
	if(!(fabs(a-ud[j])<=tolu)) idense=2;
      }
      if(idense==2){
	memcpy(s,sd,sizeof(double)**nevuser*n);
	memcpy(u,ud,sizeof(double)**nevuser);
	memcpy(rnd,rd,sizeof(double)**nevuser);
	umax=umaxd;
	iritz=1;icorr=1;
      }
      nbad=0;nchg=0;nmiss=0;nopen=0;
    }
    SFREE(sd);SFREE(ud);SFREE(rd);
  }

  /* storing the result; d and z are not changed if they were accepted. info
     belongs to the values of ARPACK, which are replaced here */

  if(iritz&&(icorr||(!ifirst))){
    memcpy(d,u,sizeof(double)**nev);
    memcpy(z,s,sizeof(double)**nev*n);
    *info=0;
    printf(" *INFO in eigencheck: the eigenvalues and eigenmodes of ARPACK\n");
    printf("       were corrected; shift: %e,\n",*sigma);
    printf("       factorizations: %" ITGFORMAT "\n\n",*nfac);
  }

  /* messages on the screen and in the .dat file */

  if(idense>0){
    printf(" *INFO in eigencheck: very small model: the list %s\n",
	   (idense==1)?"agrees with":"was replaced by");
    printf("       the solution of the complete dense matrices:\n");
    printf("       no eigenvalue is missing\n\n");
  }
  if(nbad>0){
    printf(" *WARNING in eigencheck: %" ITGFORMAT " eigenvalue(s) could",nbad);
    printf(" not be verified\n\n");
  }
  if(nmiss>0){
    printf(" *WARNING in eigencheck: %" ITGFORMAT " eigenvalue(s) below %e",
	   nneg,tau);
    printf(" were\n          counted, but only %" ITGFORMAT " were found:",
	   nneg-nmiss);
    printf(" %" ITGFORMAT " eigenvalue(s)\n          are missing\n\n",nmiss);
  }else if(nchg>0){
    printf(" *WARNING in eigencheck: the search for skipped eigenvalues did\n");
    printf("          not come to an end: eigenvalues may be missing.\n");
    printf("          Request more eigenvalues and compare\n\n");
  }else if(nopen>0){
    printf(" *INFO in eigencheck: it was not proven that the list of\n");
    printf("       eigenvalues is complete\n\n");
  }else if((iconf==0)&&(isearch==2)&&(idense<2)){
    printf(" *INFO in eigencheck: no mass is left outside the eigenmodes\n");
    printf("       which were found: no eigenvalue is missing\n\n");
  }
  if(iritz&&
     (u[0]<-((EC_RND*rnd[0]>EC_LOW*umax)?EC_RND*rnd[0]:EC_LOW*umax))){
    nlower=(nneg<0)&&(nopen>0||nchg>0);
    printf(" *WARNING in eigencheck: negative eigenvalue %e:\n",u[0]);
    printf("          the stiffness matrix is not positive definite%s\n\n",
	   (nlower)?";\n          lower eigenvalues may be missing":"");
  }

  /* a failure of ARPACK in a new calculation: an error if the list was not
     accepted (same text as in arpack.c). If info is still not zero
     (iritz=0) arpack.c prints the message of dseupd */

  if((iritz==0)||(nbad>0)||(nchg>0)||(nmiss>0)||(nlower>0)){
    if(*iaupd!=0){
      printf(" *ERROR in d[n,s]aupd: info=%" ITGFORMAT "\n",*iaupd);
      printf("       # of converged eigenvalues=%" ITGFORMAT "\n\n",*naupd);
    }
    if((*ieupd!=0)&&(*info==0)){
      printf(" *ERROR in d[n,s]eupd: info=%" ITGFORMAT "\n\n",*ieupd);
    }
    if(*nask>0){
      printf(" *ERROR in d[n,s]aupd: %" ITGFORMAT " eigenvalue(s)",*nask);
      printf(" requested,\n       # of converged eigenvalues=%" ITGFORMAT,
	     *nfew);
      printf("\n\n");
    }
  }

  if((nbad>0)||(nchg>0)||(nmiss>0)||(nlower>0)||(nopen>0)||(nosign>0)){
    FORTRAN(eigenwarn,(&nbad,&nchg,&nmiss,&nlower,&nopen,&nosign));
  }

  /* from here on: the values requested by the user */

  *nev=*nevuser;*ncv=*ncvuser;

  if(iritz){

    /* influence of the rounding errors in the terms of K itself */

    for(j=0;j<*nev;j++){
      a=fabs(u[j]);
      if(rnd[j]<=EC_RES*a) continue;
      if((a<=EC_RND*rnd[j])||(a<EC_LOW*umax)){nzero++;}else{nlow++;}
      if(rnd[j]>rndmax) rndmax=rnd[j];
    }
    if(nzero==*nev) nlow++;
    if(nzero+nlow>0){
      printf(" *%s in eigencheck: rounding errors in the stiffness\n",
	     (nlow>0)?"WARNING":"INFO");
      printf("       matrix may change the eigenvalues by about %e;\n",rndmax);
      printf("       eigenvalues of this size are zero (rigid body modes)\n");
      printf("       or not accurate\n\n");
    }
  }
  SFREE(s);SFREE(work);SFREE(u);SFREE(uold);SFREE(err);SFREE(rnd);SFREE(q);
  *sp=NULL;
  SFREE(ynull);ynull=NULL;nnull=0;
  for(i=0;i<12;i++){ieig[i]=0;}

  return 0;
}
