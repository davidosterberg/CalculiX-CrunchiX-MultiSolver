#include "element_state_registry.h"
#include "mitc3p_element_state.h"

typedef int (*CcxElementStateProvider)(CcxElementState **, size_t,
                                       const ITG *, const double *,
                                       const ITG *, const ITG *);

typedef struct {
    ITG formulation_id;
    CcxElementStateProvider create;
} CcxElementStateProviderEntry;

/* Formulation-specific registration belongs here, not in solver drivers or
 * the generic state service. Provider functions ignore models they do not
 * support. Providers will be composed into a mixed model service as more
 * formulations adopt element state.
 */
static const CcxElementStateProviderEntry providers[] = {
    {2, ccx_mitc3p_element_state_create}
};

int ccx_element_state_create_for_model(CcxElementState **state,
                                       size_t element_count,
                                       const ITG *formulation_by_element,
                                       const double *coordinates,
                                       const ITG *kon, const ITG *ipkon)
{
    size_t i, p;
    int has_registered_formulation = 0;

    if (state == NULL) return -1;
    if (*state != NULL) return 0;
    if (element_count == 0) return 0;
    if (formulation_by_element == NULL) return -1;

    for (i = 0; i < element_count; ++i) {
        for (p = 0; p < sizeof(providers) / sizeof(providers[0]); ++p) {
            if (formulation_by_element[i] == providers[p].formulation_id) {
                has_registered_formulation = 1;
                break;
            }
        }
        if (has_registered_formulation) break;
    }
    if (!has_registered_formulation) return 0;

    for (p = 0; p < sizeof(providers) / sizeof(providers[0]); ++p) {
        if (providers[p].create(state, element_count, formulation_by_element,
                                coordinates, kon, ipkon) != 0)
            return -1;
    }
    return *state == NULL ? -1 : 0;
}
