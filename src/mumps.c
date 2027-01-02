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

#ifdef MUMPS

#include <stdio.h>
#include <stdint.h>
#include <math.h>
#include <stdlib.h>
#include <string.h>
#include "CalculiX.h"
#include "mumps.h"
#include "json_export.h"
#include <dmumps_c.h>

#if defined(INTSIZE64) && !defined(MUMPS_INTSIZE64)
#error "CCX_INT64=ON (-DINTSIZE64) requires a 64-bit MUMPS library (MUMPS_INTSIZE64)"
#endif
#if !defined(INTSIZE64) && defined(MUMPS_INTSIZE64)
#error "Linked MUMPS library uses 64-bit integers (MUMPS_INTSIZE64), which requires CCX_INT64=ON"
#endif

/*
 * MUMPS 5.x Interface for CalculiX CCX
 * 
 * Note on Linux Linking:
 * On Debian/Ubuntu systems, link with 'libmumps-seq-dev' (sequential/OpenMP)
 * rather than 'libmumps-dev' (MPI). The sequential package bundles the 'mpiseq'
 * stub library, enabling multi-threaded OpenMP execution without requiring MPI_Init.
 */

static DMUMPS_STRUC_C id;
static ITG mumps_initialized = 0;
static ITG mumps_analyzed = 0;
static ITG mumps_prev_neq = 0;
static MUMPS_INT8 mumps_prev_nnz = 0;
static ITG mumps_prev_sym = -1;
static ITG mumps_prev_inputformat = -1;
static ITG mumps_prev_nzs = -1;
static uint64_t mumps_prev_pattern = 0;
static ITG mumps_analysis_kept = 0;      /* analysis is from an earlier matrix */
static double mumps_fresh_flops = 0.;    /* elimination work right after analysis */
static MUMPS_INT *mumps_prev_irn = NULL;
static MUMPS_INT *mumps_prev_jcn = NULL;
static double *mumps_prev_a = NULL;
static ITG mumps_prev_matrix_valid = 0;
static MUMPS_INT8 mumps_snapshot_nnz = 0;
static ITG mumps_snapshot_neq = 0;
static ITG mumps_snapshot_sym = -1;
static ITG mumps_snapshot_inputformat = -1;
static ITG mumps_snapshot_nzs = -1;
static uint64_t mumps_snapshot_pattern = 0;

/* 1: a failed factorization does not stop the program (mumps_inertia) */

static ITG mumps_nostop = 0;
static ITG mumps_failed = 0;

/* negative pivots of the last factorization, MUMPS_NO_COUNT if some pivots
   were replaced */

static ITG mumps_nneg = MUMPS_NO_COUNT;

static ITG mumps_reuse_factor_enabled(void){
  char *env = getenv("CCX_MUMPS_REUSE_FACTOR");
  return (env && atoi(env) != 0) ? 1 : 0;
}

/* keep the symbolic analysis between solves of mumps_main (default on) */

static ITG mumps_keep_analysis_enabled(void){
  char *env = getenv("CCX_MUMPS_KEEP_ANALYSIS");
  return (env && atoi(env) == 0) ? 0 : 1;
}

static void mumps_free_snapshot(void){
  if(mumps_prev_irn){ SFREE(mumps_prev_irn); mumps_prev_irn = NULL; }
  if(mumps_prev_jcn){ SFREE(mumps_prev_jcn); mumps_prev_jcn = NULL; }
  if(mumps_prev_a){ SFREE(mumps_prev_a); mumps_prev_a = NULL; }
  mumps_prev_matrix_valid = 0;
  mumps_snapshot_nnz = 0;
  mumps_snapshot_neq = 0;
  mumps_snapshot_sym = -1;
  mumps_snapshot_inputformat = -1;
  mumps_snapshot_nzs = -1;
  mumps_snapshot_pattern = 0;
}

/* memory in millions of bytes, one process: INFOG(16) and (26) are the
   estimates for in-core and out-of-core factorization, INFOG(36) and (38)
   the same with low-rank factors. A new line only if it is larger. */

static double mumps_printed_estimate = 0.;

static void mumps_print_estimate(void){
  int ooc = (id.icntl[21] != 0);
  int blr = (id.icntl[34] == 1 || id.icntl[34] == 2);
  double e = (double)id.infog[blr ? (ooc ? 37 : 35) : (ooc ? 25 : 15)];
  if(e <= 1.05*mumps_printed_estimate) return;
  mumps_printed_estimate = e;
  printf(" MUMPS estimates %.3f GB for the factorization (%d %% extra working space included)\n",
         e/1000., (int)id.icntl[13]);
  fflush(stdout);
}

static void mumps_print_error_hint(int error_code){
  if(error_code == -13){
    ccx_memlog_failed();
    if(id.icntl[21] != 1){
      printf(" *HINT: MUMPS could not allocate workspace. You can try out-of-core mode\n"
             "        with CCX_MUMPS_OUT_OF_CORE=1; this uses disk space for factor data.\n");
    }else{
      printf(" *INFO: Out-of-core mode was already enabled. MUMPS still could not allocate\n"
             "        workspace; this error does not identify whether RAM, disk, or another\n"
             "        system allocation limit caused the failure.\n");
    }
  }else if(error_code == -10){
    printf(" *HINT: MUMPS found a numerically singular matrix or a zero pivot.\n"
           "        In modal ARPACK runs this is the shifted matrix K-sigma*M;\n"
           "        an eigenvalue at or near sigma can cause this even when K is\n"
           "        nonsingular. Also check for unsupported DOFs, zero stiffness,\n"
           "        and severe ill-conditioning. INFOG(2) is the number of pivots\n"
           "        eliminated before the zero pivot, not a count of singular DOFs.\n");
  }
}

void mumps_cleanup(ITG *neq, ITG *symmetryflag, ITG *inputformat){
  if(mumps_initialized){
    printf(" Releasing retained MUMPS factors and workspace\n");
    id.job = -2; /* End / Release all internal MUMPS memory */
    dmumps_c(&id);
    mumps_initialized = 0;
    mumps_analyzed = 0;
    mumps_analysis_kept = 0;
    mumps_prev_neq = 0;
    mumps_prev_nnz = 0;
    mumps_prev_sym = -1;
    mumps_prev_inputformat = -1;
    mumps_prev_nzs = -1;
    mumps_prev_pattern = 0;
  }
  if(id.irn){ SFREE(id.irn); id.irn = NULL; }
  if(id.jcn){ SFREE(id.jcn); id.jcn = NULL; }
  if(id.a)  { SFREE(id.a);   id.a = NULL; }
  mumps_free_snapshot();
}

/* Frees the factors and the matrix after a solve, but keeps the analysis
   (JOB = -4, MUMPS 5.6 and newer): mumps_factor uses it again if the sparsity
   pattern is the same. For face-to-face contact the pattern is constant
   during an increment. */

static void mumps_release_factors(ITG *neq, ITG *symmetryflag, ITG *inputformat){
  if(!mumps_initialized) return;
  id.job = -4;
  dmumps_c(&id);
  if(id.infog[0] < 0){
    /* not available in this MUMPS version: release everything */
    mumps_cleanup(neq, symmetryflag, inputformat);
    return;
  }
  if(id.irn){ SFREE(id.irn); id.irn = NULL; }
  if(id.jcn){ SFREE(id.jcn); id.jcn = NULL; }
  if(id.a)  { SFREE(id.a);   id.a = NULL; }
  mumps_free_snapshot();
  if(mumps_analyzed) mumps_analysis_kept = 1;
}

static void mumps_analyze(ITG *neq, ITG *symmetryflag, ITG *inputformat){
  id.job = 1;
  dmumps_c(&id);
  if(id.infog[0] < 0){
    printf(" *ERROR in MUMPS analysis phase: INFOG(1) = %d, INFOG(2) = %d\n",
           (int)id.infog[0], (int)id.infog[1]);
    mumps_print_error_hint((int)id.infog[0]);
    fflush(stdout);
    mumps_cleanup(neq, symmetryflag, inputformat);
    FORTRAN(stop,());
  }
  mumps_analyzed = 1;
  mumps_analysis_kept = 0;
  mumps_print_estimate();
}

void mumps_factor(double *ad, double *au, double *adb, double *aub,
                  double *sigma, ITG *icol, ITG *irow,
                  ITG *neq, ITG *nzs, ITG *symmetryflag, ITG *inputformat,
                  ITG *jq, ITG *nzs3){

  ITG i, j, l;
  MUMPS_INT8 k, nnz = 0, assembled_nnz = 0;
  char *env;
  ITG nthread = 1;
  ITG target_sym = (*symmetryflag == 0) ? 2 : 0;
  ITG reuse_requested = mumps_reuse_factor_enabled();
  ITG matrix_unchanged = 0;

  if(*neq == 0) return;

  if(!reuse_requested){
    mumps_free_snapshot();
  }

  /* Signature of the sparsity pattern (FNV-1a over icol and irow). Symbolic
     analysis is only valid for the sparsity pattern and inputformat it was
     built from. */
  uint64_t pattern = 14695981039346656037ULL;
  for(i = 0; i < *neq; i++){
    pattern = (pattern ^ (uint64_t)icol[i]) * 1099511628211ULL;
  }
  for(i = 0; i < *nzs; i++){
    pattern = (pattern ^ (uint64_t)irow[i]) * 1099511628211ULL;
  }

  /* If symmetry type or dimensions changed, reset MUMPS instance */
  if(mumps_initialized && (mumps_prev_sym != target_sym || mumps_prev_neq != *neq)){
    mumps_cleanup(neq, symmetryflag, inputformat);
  }

  if(mumps_analyzed && (mumps_prev_inputformat != *inputformat ||
                        mumps_prev_nzs != *nzs ||
                        mumps_prev_pattern != pattern)){
    mumps_analyzed = 0;
  }
  mumps_prev_inputformat = *inputformat;
  mumps_prev_nzs = *nzs;
  mumps_prev_pattern = pattern;

  if(*symmetryflag == 0){
    printf(" Factoring the system of equations using the symmetric MUMPS solver\n");
  }else{
    printf(" Factoring the system of equations using the unsymmetric MUMPS solver\n");
  }

  /* 1. Initialize MUMPS instance if not active */
  if(!mumps_initialized){
    id.comm_fortran = -987654; /* USE_COMM_WORLD (sequential MPI stub) */
    id.par = 1;                /* Host participates in computation */
    id.sym = target_sym;       /* 2 = symmetric general, 0 = unsymmetric */
    id.job = -1;               /* Initialize MUMPS */
    dmumps_c(&id);
    mumps_initialized = 1;
    mumps_analyzed = 0;
    mumps_prev_sym = target_sym;
    mumps_prev_neq = *neq;

    /* 2. Configure thread count */
    env = getenv("CCX_NPROC_EQUATION_SOLVER");
    if(env){
      nthread = atoi(env);
    }else{
      env = getenv("OMP_NUM_THREADS");
      if(env){ nthread = atoi(env); }
    }
    if(nthread < 1) nthread = 1;
    json_set_num_threads(nthread);

    /* 3. Configure MUMPS control parameters (Fortran index - 1 in C) */
    id.icntl[0] = -1;  /* ICNTL(1): Error output stream suppressed (quiet) */
    id.icntl[1] = -1;  /* ICNTL(2): Diagnostic output stream suppressed */
    id.icntl[2] = -1;  /* ICNTL(3): Global info output stream suppressed */
    id.icntl[3] = 0;   /* ICNTL(4): Printing level (0 = quiet) */

    /* Column permutation (ICNTL(6)): Must be 0 for symmetric matrices to preserve symmetry */
    id.icntl[5] = getenv("CCX_MUMPS_ICNTL6") ? atoi(getenv("CCX_MUMPS_ICNTL6")) : (*symmetryflag == 0 ? 0 : 7);
    id.icntl[6] = getenv("CCX_MUMPS_ICNTL7") ? atoi(getenv("CCX_MUMPS_ICNTL7")) : 7;
    /* Disable automatic scaling by default (0) to avoid numerical drift on reduced diagonal contact DOFs */
    id.icntl[7] = getenv("CCX_MUMPS_ICNTL8") ? atoi(getenv("CCX_MUMPS_ICNTL8")) : 0;
    id.icntl[13] = 80; /* ICNTL(14): 80% memory increase for dynamic pivoting */
    id.icntl[15] = getenv("CCX_MUMPS_ICNTL16") ? atoi(getenv("CCX_MUMPS_ICNTL16")) : (MUMPS_INT)nthread;
    /* Out-of-core factorization is opt-in (ICNTL(22) = 1, Fortran index 21 in C) */
    id.icntl[21] = (getenv("CCX_MUMPS_OUT_OF_CORE") &&
                    atoi(getenv("CCX_MUMPS_OUT_OF_CORE")) != 0) ? 1 : 0;
    if(id.icntl[21] == 1){
      printf(" MUMPS out-of-core factorization enabled (ICNTL(22)=1)\n");
    }
    /* Enable null pivot detection (ICNTL(24) = 1) */
    id.icntl[23] = 1;

    if (getenv("CCX_MUMPS_ICNTL13")) id.icntl[12] = atoi(getenv("CCX_MUMPS_ICNTL13"));
    if (getenv("CCX_MUMPS_ICNTL48")) id.icntl[47] = atoi(getenv("CCX_MUMPS_ICNTL48"));

    /* Pivoting threshold: For symmetric indefinite matrices (SYM=2), default CNTL(1) is 0.0 */
    id.cntl[0] = getenv("CCX_MUMPS_CNTL1") ? atof(getenv("CCX_MUMPS_CNTL1")) : (*symmetryflag == 0 ? 0.0 : 0.01);

    /* 4. Optional Block Low-Rank (BLR) compression for memory reduction */
    if(getenv("CCX_MUMPS_BLR")){
      id.icntl[34] = 1;    /* ICNTL(35): Enable BLR compression */
      id.icntl[35] = 0;    /* ICNTL(36): BLR variant (0 = default) */
      id.cntl[1]   = 1e-7; /* CNTL(2): BLR dropping threshold */
      printf(" MUMPS Block Low-Rank (BLR) compression enabled (epsilon = 1e-7)\n");
    }
  }

  id.n = (MUMPS_INT)(*neq);

  /* 5. Sparse matrix coordinate format (COO) assembly */
  if(*symmetryflag == 0){
    nnz = (MUMPS_INT8)(*neq) + (MUMPS_INT8)(*nzs);
    if(id.irn == NULL || mumps_prev_nnz != nnz){
      if(id.irn) SFREE(id.irn);
      if(id.jcn) SFREE(id.jcn);
      if(id.a)   SFREE(id.a);
      NNEW(id.irn, MUMPS_INT, (size_t)nnz);
      NNEW(id.jcn, MUMPS_INT, (size_t)nnz);
      NNEW(id.a, double, (size_t)nnz);
      if(mumps_prev_nnz != nnz) mumps_analyzed = 0;
      mumps_prev_nnz = nnz;
    }
    id.nnz = nnz;

    k = 0;
    l = 0;
    for(i = 0; i < *neq; i++){
      for(j = 0; j < icol[i]; j++){
        id.irn[k] = (MUMPS_INT)irow[l];
        id.jcn[k] = (MUMPS_INT)(i + 1);
        id.a[k]   = (*sigma == 0.) ? au[l] : (au[l] - (*sigma)*aub[l]);
        k++;
        l++;
      }
      /* Diagonal element */
      id.irn[k] = (MUMPS_INT)(i + 1);
      id.jcn[k] = (MUMPS_INT)(i + 1);
      id.a[k]   = (*sigma == 0.) ? ad[i] : (ad[i] - (*sigma)*adb[i]);
      k++;
    }
  }else{
    if(*inputformat == 3){
      nnz = (MUMPS_INT8)(*neq) + (MUMPS_INT8)(*nzs);
      if(id.irn == NULL || mumps_prev_nnz != nnz){
        if(id.irn) SFREE(id.irn);
        if(id.jcn) SFREE(id.jcn);
        if(id.a)   SFREE(id.a);
        NNEW(id.irn, MUMPS_INT, (size_t)nnz);
        NNEW(id.jcn, MUMPS_INT, (size_t)nnz);
        NNEW(id.a, double, (size_t)nnz);
        if(mumps_prev_nnz != nnz) mumps_analyzed = 0;
        mumps_prev_nnz = nnz;
      }
      id.nnz = nnz;

      l = 0;
      MUMPS_INT8 k2 = 0;
      for(i = 0; i < *neq; i++){
        for(j = 0; j < icol[i]; j++){
          id.irn[k2] = (MUMPS_INT)irow[l];
          id.jcn[k2] = (MUMPS_INT)(i + 1);
          id.a[k2]   = (*sigma == 0.) ? au[l] : (au[l] - (*sigma)*aub[l]);
          k2++;
          l++;
        }
      }
      for(i = 0; i < *neq; i++){
        id.irn[k2] = (MUMPS_INT)(i + 1);
        id.jcn[k2] = (MUMPS_INT)(i + 1);
        id.a[k2]   = (*sigma == 0.) ? ad[i] : (ad[i] - (*sigma)*adb[i]);
        k2++;
      }
      id.nnz = k2;
    }else{
      nnz = (MUMPS_INT8)(*neq) + 2 * (MUMPS_INT8)(*nzs);
      if(id.irn == NULL || mumps_prev_nnz != nnz){
        if(id.irn) SFREE(id.irn);
        if(id.jcn) SFREE(id.jcn);
        if(id.a)   SFREE(id.a);
        NNEW(id.irn, MUMPS_INT, (size_t)nnz);
        NNEW(id.jcn, MUMPS_INT, (size_t)nnz);
        NNEW(id.a, double, (size_t)nnz);
        if(mumps_prev_nnz != nnz) mumps_analyzed = 0;
        mumps_prev_nnz = nnz;
      }
      id.nnz = nnz;

      l = 0;
      MUMPS_INT8 idx = 0;
      for(i = 0; i < *neq; i++){
        for(j = 0; j < icol[i]; j++){
          id.irn[idx] = (MUMPS_INT)irow[l];
          id.jcn[idx] = (MUMPS_INT)(i + 1);
          id.a[idx]   = (*sigma == 0.) ? au[l] : (au[l] - (*sigma)*aub[l]);
          idx++;
          l++;
        }
      }
      for(i = 0; i < *neq; i++){
        for(j = jq[i]-1; j < jq[i+1]-1; j++){
          id.irn[idx] = (MUMPS_INT)(i + 1);
          id.jcn[idx] = (MUMPS_INT)irow[j];
          id.a[idx]   = (*sigma == 0.) ? au[j+*nzs3] : (au[j+*nzs3] - (*sigma)*aub[j+*nzs3]);
          idx++;
        }
      }
      for(i = 0; i < *neq; i++){
        id.irn[idx] = (MUMPS_INT)(i + 1);
        id.jcn[idx] = (MUMPS_INT)(i + 1);
        id.a[idx]   = (*sigma == 0.) ? ad[i] : (ad[i] - (*sigma)*adb[i]);
        idx++;
      }
    }
  }
  assembled_nnz = id.nnz;
  /* Reuse the retained numeric factorization only when reuse is enabled and
     the complete assembled coordinate matrix and its pattern metadata are
     unchanged since the previous numerical factorization. */
  if(reuse_requested && mumps_initialized && mumps_analyzed &&
     mumps_prev_matrix_valid &&
     mumps_snapshot_nnz == assembled_nnz &&
     mumps_snapshot_neq == *neq && mumps_snapshot_sym == target_sym &&
     mumps_snapshot_inputformat == *inputformat &&
     mumps_snapshot_nzs == *nzs &&
     mumps_snapshot_pattern == pattern &&
     mumps_prev_irn && mumps_prev_jcn && mumps_prev_a &&
     memcmp(mumps_prev_irn,id.irn,(size_t)assembled_nnz*sizeof(MUMPS_INT)) == 0 &&
     memcmp(mumps_prev_jcn,id.jcn,(size_t)assembled_nnz*sizeof(MUMPS_INT)) == 0 &&
     memcmp(mumps_prev_a,id.a,(size_t)assembled_nnz*sizeof(double)) == 0){
    matrix_unchanged = 1;
    printf(" Reusing MUMPS numeric factorization (assembled matrix unchanged)\n");
  }else if(reuse_requested && mumps_prev_matrix_valid){
    printf(" MUMPS matrix changed; numeric factorization required\n");
  }

  /* 6. Symbolic Analysis (JOB = 1) - only needed on first call or when sparsity changes */
  if(!mumps_analyzed){
    mumps_analyze(neq, symmetryflag, inputformat);
  }else if(mumps_analysis_kept && !matrix_unchanged){
    printf(" Using the MUMPS analysis of the previous matrix (same structure)\n");
  }

  /* 7. Numerical Factorization (JOB = 2) with automatic ICNTL(14) retry on -8/-9.
     Skipped only for an exact matrix match when factor reuse is enabled. */
  if(!matrix_unchanged){
    id.job = 2;
    dmumps_c(&id);
    if(id.infog[0] < 0 && mumps_analysis_kept){
      /* the kept analysis depends on the values of an earlier matrix (column
         permutation): analyze the present matrix before anything else */
      printf(" *INFO in MUMPS factorization: INFOG(1) = %d, repeating the analysis\n",
             (int)id.infog[0]);
      mumps_analyze(neq, symmetryflag, inputformat);
      id.job = 2;
      dmumps_c(&id);
    }
    while((id.infog[0] == -8 || id.infog[0] == -9) && id.icntl[13] < 400){
      MUMPS_INT next_icntl14 = id.icntl[13] * 2;
      if(next_icntl14 > 400) next_icntl14 = 400;
      printf(" *INFO in MUMPS factorization: INFOG(1) = %d, increasing ICNTL(14) from %d to %d and retrying\n",
             (int)id.infog[0], (int)id.icntl[13], (int)next_icntl14);
      id.icntl[13] = next_icntl14;
      id.job = 2;
      dmumps_c(&id);
    }
    if(id.infog[0] < 0 && mumps_nostop){
      printf(" *INFO in MUMPS factorization: INFOG(1) = %d; no factorization for this shift\n",
             (int)id.infog[0]);
      mumps_cleanup(neq, symmetryflag, inputformat);
      mumps_failed = 1;
      return;
    }
    if(id.infog[0] < 0){
      printf(" *ERROR in MUMPS factorization phase: INFOG(1) = %d, INFOG(2) = %d\n",
             (int)id.infog[0], (int)id.infog[1]);
      mumps_print_error_hint((int)id.infog[0]);
      fflush(stdout);
      mumps_cleanup(neq, symmetryflag, inputformat);
      FORTRAN(stop,());
    }
    /* INFOG(12): negative pivots (symmetric matrix), INFOG(25): tiny pivots
       which were changed, INFOG(28): null pivots */
    mumps_nneg = ((id.infog[24] == 0) && (id.infog[27] == 0)) ?
      (ITG)id.infog[11] : MUMPS_NO_COUNT;
    /* RINFOG(3): operations of the elimination, including delayed pivots. If
       they grow, the kept analysis no longer suits the matrix: renew it in the
       next factorization. */
    if(!mumps_analysis_kept){
      mumps_fresh_flops = id.rinfog[2];
    }else if(id.rinfog[2] > 1.1*mumps_fresh_flops){
      mumps_analyzed = 0;
    }
    /* INFOG(18): allocated, INFOG(21): effectively used in the factorization */
    ccx_memlog_solver("MUMPS",1.e6*id.infog[17],1.e6*id.infog[20]);
    if(reuse_requested){
      mumps_free_snapshot();
      NNEW(mumps_prev_irn, MUMPS_INT, (size_t)assembled_nnz);
      NNEW(mumps_prev_jcn, MUMPS_INT, (size_t)assembled_nnz);
      NNEW(mumps_prev_a, double, (size_t)assembled_nnz);
      memcpy(mumps_prev_irn,id.irn,(size_t)assembled_nnz*sizeof(MUMPS_INT));
      memcpy(mumps_prev_jcn,id.jcn,(size_t)assembled_nnz*sizeof(MUMPS_INT));
      memcpy(mumps_prev_a,id.a,(size_t)assembled_nnz*sizeof(double));
      mumps_prev_matrix_valid = 1;
      mumps_snapshot_nnz = assembled_nnz;
      mumps_snapshot_neq = *neq;
      mumps_snapshot_sym = target_sym;
      mumps_snapshot_inputformat = *inputformat;
      mumps_snapshot_nzs = *nzs;
      mumps_snapshot_pattern = pattern;
    }
  }
}

/* 1 if the signs of the pivots can be used: with low-rank factors the matrix
   which is factorized differs from K-sigma*M by more than rounding errors */

ITG mumps_has_inertia(void){
  return getenv("CCX_MUMPS_BLR") ? 0 : 1;
}

/* factorizes K-sigma*M (symmetric) and counts the negative pivots, i.e. the
   eigenvalues below sigma (Sylvester). K-sigma*M is indefinite: pivoting with
   a threshold, unless the user has chosen one, else large multipliers may
   change the signs. The factorization stays in memory for mumps_solve.
   return value: number of negative pivots, MUMPS_NO_COUNT or MUMPS_NO_FACTOR
   (mumps_solve must not be called then) */

ITG mumps_inertia(double *ad, double *au, double *adb, double *aub,
                  double *sigma, ITG *icol, ITG *irow,
                  ITG *neq, ITG *nzs, ITG *symmetryflag, ITG *inputformat,
                  ITG *jq, ITG *nzs3){
  double cntl1 = id.cntl[0];
  ITG was_initialized = mumps_initialized;

  if(!getenv("CCX_MUMPS_CNTL1")){
    if(was_initialized) id.cntl[0] = 0.01;
  }
  mumps_nneg = MUMPS_NO_COUNT;
  mumps_failed = 0;
  mumps_nostop = 1;
  mumps_factor(ad, au, adb, aub, sigma, icol, irow, neq, nzs,
               symmetryflag, inputformat, jq, nzs3);
  mumps_nostop = 0;
  if(mumps_failed) return MUMPS_NO_FACTOR;
  if(was_initialized) id.cntl[0] = cntl1;
  return (*symmetryflag == 0) ? mumps_nneg : MUMPS_NO_COUNT;
}

void mumps_solve(double *b, ITG *neq, ITG *symmetryflag, ITG *inputformat, ITG *nrhs){
  id.rhs  = b;
  id.nrhs = (MUMPS_INT)(*nrhs < 0 ? -(*nrhs) : *nrhs);
  id.lrhs = (MUMPS_INT)(*neq);

  /* Handle Adjoint Transpose Solve for Sensitivity Analysis (A^T x = b vs A x = b) */
  if (*nrhs < 0) {
    id.icntl[8] = 0; /* ICNTL(9) = 0: solve A^T x = b */
  } else {
    id.icntl[8] = 1; /* ICNTL(9) = 1: solve A x = b */
  }

  id.job  = 3; /* Solve / Forward-Backward substitution */
  dmumps_c(&id);
  if(id.infog[0] < 0){
    printf(" *ERROR in MUMPS solve phase: INFOG(1) = %d, INFOG(2) = %d\n",
           (int)id.infog[0], (int)id.infog[1]);
    mumps_print_error_hint((int)id.infog[0]);
    fflush(stdout);
    mumps_cleanup(neq, symmetryflag, inputformat);
    FORTRAN(stop,());
  }
}

void mumps_main(double *ad, double *au, double *adb, double *aub,
                double *sigma, double *b, ITG *icol, ITG *irow,
                ITG *neq, ITG *nzs, ITG *symmetryflag, ITG *inputformat,
                ITG *jq, ITG *nzs3, ITG *nrhs){

  if(*neq == 0) return;

  mumps_factor(ad, au, adb, aub, sigma, icol, irow, neq, nzs,
               symmetryflag, inputformat, jq, nzs3);

  mumps_solve(b, neq, symmetryflag, inputformat, nrhs);

  if(!mumps_reuse_factor_enabled()){
    if(mumps_keep_analysis_enabled()){
      mumps_release_factors(neq, symmetryflag, inputformat);
    }else{
      mumps_cleanup(neq, symmetryflag, inputformat);
    }
  }
}

#endif
