#include "element_state_registry.h"
#include "mitc3p_element_state.h"
#include <stdlib.h>

typedef int (*CcxElementStateProvider)(CcxElementState **, size_t,
                                       const ITG *, const double *,
                                       const ITG *, const ITG *);

typedef struct {
    ITG formulation_id;
    uint64_t schema_version;
    size_t record_length;
    CcxElementStateProvider create;
} CcxElementStateProviderEntry;

/* Formulation-specific registration belongs here, not in solver drivers or
 * the generic state service. Provider functions ignore models they do not
 * support. Providers will be composed into a mixed model service as more
 * formulations adopt element state.
 */
static const CcxElementStateProviderEntry providers[] = {
    {1, 1, 1, ccx_mitc3p_element_state_create},
    {2, 1, 3, ccx_mitc3p_element_state_create}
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

int ccx_element_state_restore_for_model(CcxElementState **state,
                                        size_t element_count,
                                        ITG *formulation_by_element,
                                        const double *coordinates,
                                        const ITG *kon, const ITG *ipkon,
                                        const char *jobname)
{
    uint64_t *length = NULL, *schema = NULL;
    size_t i, p;
    int status;
    if (state == NULL || formulation_by_element == NULL) return -1;
    if (*state != NULL) return 0;
    if (element_count != 0) {
        length = (uint64_t *)calloc(element_count, sizeof(*length));
        schema = (uint64_t *)calloc(element_count, sizeof(*schema));
        if (length == NULL || schema == NULL) {
            free(length);
            free(schema);
            return -1;
        }
    }
    status = ccx_element_state_restart_layout(jobname, element_count,
                                              length, schema);
    if (status == 0) {
        for (i = 0; i < element_count; ++i) {
            if (length[i] == 0) continue;
            for (p = 0; p < sizeof(providers) / sizeof(providers[0]); ++p) {
                if (length[i] == providers[p].record_length &&
                    schema[i] == providers[p].schema_version) break;
            }
            if (p == sizeof(providers) / sizeof(providers[0]) ||
                (formulation_by_element[i] != 0 &&
                 formulation_by_element[i] != providers[p].formulation_id)) {
                free(length);
                free(schema);
                return -1;
            }
            formulation_by_element[i] = providers[p].formulation_id;
        }
    }
    free(length);
    free(schema);
    if (status < 0) return -1;
    if (ccx_element_state_create_for_model(state, element_count,
            formulation_by_element, coordinates, kon, ipkon) != 0) return -1;
    if (status == 1) {
        /* Legacy restart files have no sidecar. They remain valid for models
         * without formulation-owned state, but cannot safely restart one.
         */
        return ccx_element_state_has_records(*state) ? -1 : 0;
    }
    if (ccx_element_state_has_records(*state) &&
        ccx_element_state_read_restart(*state, jobname) != 0) return -1;
    return 0;
}
