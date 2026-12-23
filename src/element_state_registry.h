#ifndef CCX_ELEMENT_STATE_REGISTRY_H
#define CCX_ELEMENT_STATE_REGISTRY_H

#include "CalculiX.h"

/* Generic model-setup entry point. Formulation providers are selected by the
 * registry; solver drivers do not know formulation-specific state schemas.
 */
int ccx_element_state_create_for_model(CcxElementState **state,
                                       size_t element_count,
                                       const ITG *formulation_by_element,
                                       const double *coordinates,
                                       const ITG *kon, const ITG *ipkon);

int ccx_element_state_restore_for_model(CcxElementState **state,
                                        size_t element_count,
                                        ITG *formulation_by_element,
                                        const double *coordinates,
                                        const ITG *kon, const ITG *ipkon,
                                        const char *jobname);

#endif
