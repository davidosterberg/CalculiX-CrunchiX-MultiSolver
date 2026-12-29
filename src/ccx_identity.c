/* CalculiX Enhanced distribution identity; independent of solver numerics.
   SPDX-License-Identifier: GPL-2.0-only */
#include "ccx_identity.h"
#include <string.h>

#ifdef CCX_HAVE_BUILD_IDENTITY
#include "ccx_build_identity.h"
#else
/* Legacy Makefile builds are visibly branded, but must not claim provenance
   or configuration information which the build system did not collect. */
#define CCX_PRODUCT_NAME "CalculiX Enhanced"
#define CCX_PRODUCT_VERSION "0.1.0-dev"
#define CCX_EXECUTABLE_NAME "ccx_enh"
#define CCX_CALCULIX_VERSION "2.24"
#define CCX_SOURCE_REVISION "unknown"
#define CCX_SOURCE_STATE "unknown"
#define CCX_BUILT_SOLVERS "unknown"
#define CCX_DEFAULT_SOLVER "unknown"
#define CCX_C_COMPILER "unknown"
#define CCX_FORTRAN_COMPILER "unknown"
#define CCX_BUILD_INT64 "unknown"
#define CCX_BUILD_OPENMP "unknown"
#define CCX_BUILD_NATIVE "unknown"
#endif

extern const char ccx_compiletime[];
const char ccx_product_name[]=CCX_PRODUCT_NAME;
const char ccx_product_version[]=CCX_PRODUCT_VERSION;
const char ccx_executable_name[]=CCX_EXECUTABLE_NAME;
const char ccx_source_revision[]=CCX_SOURCE_REVISION;
const char ccx_source_state[]=CCX_SOURCE_STATE;

void ccx_print_identity(FILE *stream){
  fprintf(stream,"%s %s (%s)\n",ccx_product_name,ccx_product_version,ccx_executable_name);
  fprintf(stream,"Source revision: %s (%s)\n",ccx_source_revision,ccx_source_state);
  fprintf(stream,"Build: %s; CalculiX base: %s\n",ccx_compiletime,CCX_CALCULIX_VERSION);
}

static void json_string(FILE *stream,const char *value){
  const unsigned char *p=(const unsigned char *)value;
  fputc('"',stream);
  for(;*p;p++){
    if((*p=='"')||(*p=='\\')) fputc('\\',stream);
    if(*p<32) fprintf(stream,"\\u%04x",(unsigned int)*p);
    else fputc(*p,stream);
  }
  fputc('"',stream);
}

void ccx_write_build_manifest(const char *jobname){
  char path[144];
  size_t n=0;
  FILE *stream;
  int failed;
  const char *keys[]={"product","product_version","executable_name",
    "calculix_version","source_revision","source_state","compiled_at",
    "direct_solvers","default_direct_solver","c_compiler","fortran_compiler",
    "int64","openmp","native_cpu"};
  const char *values[]={ccx_product_name,ccx_product_version,ccx_executable_name,
    CCX_CALCULIX_VERSION,ccx_source_revision,ccx_source_state,ccx_compiletime,
    CCX_BUILT_SOLVERS,CCX_DEFAULT_SOLVER,CCX_C_COMPILER,CCX_FORTRAN_COMPILER,
    CCX_BUILD_INT64,CCX_BUILD_OPENMP,CCX_BUILD_NATIVE};
  size_t i;
  while((n<132)&&jobname[n]) n++;
  while(n&&jobname[n-1]==' ') n--;
  if(!n) return;
  memcpy(path,jobname,n);
  strcpy(path+n,".build.json");
  stream=fopen(path,"w");
  if(!stream){
    fprintf(stderr," *WARNING: cannot write build identity to %s\n",path);
    return;
  }
  fputs("{\n  \"schema_version\": 1",stream);
  for(i=0;i<sizeof(keys)/sizeof(keys[0]);i++){
    fputs(",\n  ",stream);
    json_string(stream,keys[i]);
    fputs(": ",stream);
    json_string(stream,values[i]);
  }
  fputs("\n}\n",stream);
  failed=ferror(stream);
  if(fclose(stream)!=0) failed=1;
  if(failed){
    remove(path);
    fprintf(stderr," *WARNING: writing build identity to %s failed\n",path);
  }
}
