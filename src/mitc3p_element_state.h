#ifndef CCX_MITC3P_ELEMENT_STATE_H
#define CCX_MITC3P_ELEMENT_STATE_H

#include "CalculiX.h"
#include "element_state.h"

/* Create the formulation-owned state service if the model contains native
 * MITC3+ or MITC4+ elements. Existing services are left unchanged.
 */
int ccx_mitc3p_element_state_create(CcxElementState **state,
                                    size_t element_count,
                                    const ITG *ielform,
                                    const double *coordinates,
                                    const ITG *kon, const ITG *ipkon);

#endif
