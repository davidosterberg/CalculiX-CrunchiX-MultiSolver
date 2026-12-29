#ifndef CCX_IDENTITY_H
#define CCX_IDENTITY_H

#include <stdio.h>

extern const char ccx_product_name[];
extern const char ccx_product_version[];
extern const char ccx_executable_name[];
extern const char ccx_source_revision[];
extern const char ccx_source_state[];

void ccx_print_identity(FILE *stream);
void ccx_write_build_manifest(const char *jobname);

#endif
