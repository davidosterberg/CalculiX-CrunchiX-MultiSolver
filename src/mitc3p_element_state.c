#include "mitc3p_element_state.h"

#include <math.h>
#include <stdlib.h>

typedef struct {
    const double *coordinates;
    const ITG *kon;
    const ITG *ipkon;
} Mitc3pInitContext;

static int initialize_bubble_director(size_t element, void *record,
                                      size_t record_length, void *context)
{
    const Mitc3pInitContext *init = (const Mitc3pInitContext *)context;
    double *director = (double *)record;
    double edge1[3], edge2[3], normal[3], norm;
    ITG start, node[3];
    int i;

    if (init == NULL || init->coordinates == NULL || init->kon == NULL ||
        init->ipkon == NULL || director == NULL || record_length != 3)
        return -1;

    start = init->ipkon[element];
    for (i = 0; i < 3; ++i) {
        if (init->kon[start + i] < 1) return -1;
        node[i] = init->kon[start + i] - 1;
    }
    for (i = 0; i < 3; ++i) {
        edge1[i] = init->coordinates[3 * node[1] + i] -
                   init->coordinates[3 * node[0] + i];
        edge2[i] = init->coordinates[3 * node[2] + i] -
                   init->coordinates[3 * node[0] + i];
    }
    normal[0] = edge1[1] * edge2[2] - edge1[2] * edge2[1];
    normal[1] = edge1[2] * edge2[0] - edge1[0] * edge2[2];
    normal[2] = edge1[0] * edge2[1] - edge1[1] * edge2[0];
    norm = sqrt(normal[0] * normal[0] + normal[1] * normal[1] +
                normal[2] * normal[2]);
    if (!isfinite(norm) || norm <= 1.e-14) return -1;
    for (i = 0; i < 3; ++i) director[i] = normal[i] / norm;
    return 0;
}

static int initialize_mitc4p_marker(size_t element, void *record,
                                    size_t record_length, void *context)
{
    double *marker = (double *)record;
    (void)element;
    (void)context;
    if (marker == NULL || record_length != 1) return -1;
    marker[0] = 1.0;
    return 0;
}

int ccx_mitc3p_element_state_create(CcxElementState **state,
                                    size_t element_count,
                                    const ITG *ielform,
                                    const double *coordinates,
                                    const ITG *kon, const ITG *ipkon)
{
    CcxElementStateType types[] = {
        {"MITC3P", 1, 3, initialize_bubble_director, NULL},
        {"MITC4P", 1, 1, initialize_mitc4p_marker, NULL}
    };
    const char **type_by_element;
    Mitc3pInitContext context;
    size_t i;
    int found = 0;

    if (state == NULL) return -1;
    if (*state != NULL) return 0;
    if (element_count == 0) return 0;
    if (ielform == NULL || coordinates == NULL || kon == NULL || ipkon == NULL)
        return -1;

    type_by_element = (const char **)calloc(element_count,
                                             sizeof(*type_by_element));
    if (type_by_element == NULL) return -1;
    for (i = 0; i < element_count; ++i) {
        if (ielform[i] == 2 || ielform[i] == 1) {
            type_by_element[i] = ielform[i] == 2 ? "MITC3P" : "MITC4P";
            found = 1;
        }
    }
    if (!found) {
        free(type_by_element);
        return 0;
    }

    context.coordinates = coordinates;
    context.kon = kon;
    context.ipkon = ipkon;
    /* The descriptor context is consumed synchronously by create(). */
    types[0].context = &context;
    *state = ccx_element_state_create(element_count, type_by_element,
                                      types, 2, 1);
    free(type_by_element);
    return *state == NULL ? -1 : 0;
}
