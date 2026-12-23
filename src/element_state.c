#include "element_state.h"

#include <stdlib.h>
#include <string.h>

struct CcxElementState {
    size_t element_count;
    uint64_t *offset;
    uint64_t *size;
    uint64_t *schema;
    double *committed;
    double *baseline;
    double *trial;
    size_t payload_size;
    int increment_open;
};

static const CcxElementStateType *find_type(
    const char *name, const CcxElementStateType *types, size_t count)
{
    size_t i;
    if (name == NULL) return NULL;
    for (i = 0; i < count; ++i) {
        if (types[i].type != NULL && strcmp(name, types[i].type) == 0)
            return &types[i];
    }
    return NULL;
}

CcxElementState *ccx_element_state_create(
    size_t element_count, const char *const *type_by_element,
    const CcxElementStateType *types, size_t type_count, int initialize)
{
    CcxElementState *state;
    size_t i, total = 0;

    if ((element_count != 0 && type_by_element == NULL) ||
        (type_count != 0 && types == NULL)) return NULL;

    state = (CcxElementState *)calloc(1, sizeof(*state));
    if (state == NULL) return NULL;
    state->element_count = element_count;

    /* Avoid even per-element metadata arrays for a stateless model. */
    for (i = 0; i < element_count; ++i) {
        const CcxElementStateType *entry =
            find_type(type_by_element[i], types, type_count);
        if (entry != NULL && entry->record_length != 0) {
            if (total > (size_t)-1 - entry->record_length) goto fail;
            total += entry->record_length;
        }
    }
    if (total == 0) return state;

    total = 0;
    state->offset = (uint64_t *)calloc(element_count + 1, sizeof(uint64_t));
    state->size = (uint64_t *)calloc(element_count, sizeof(uint64_t));
    state->schema = (uint64_t *)calloc(element_count, sizeof(uint64_t));
    if (state->offset == NULL || (element_count != 0 &&
        (state->size == NULL || state->schema == NULL))) goto fail;

    for (i = 0; i < element_count; ++i) {
        const CcxElementStateType *entry =
            find_type(type_by_element[i], types, type_count);
        state->offset[i] = total;
        if (entry != NULL && entry->record_length != 0) {
            if (total > (size_t)-1 - entry->record_length) goto fail;
            state->size[i] = entry->record_length;
            state->schema[i] = entry->schema_version;
            total += entry->record_length;
        }
    }
    state->offset[element_count] = total;
    state->payload_size = total;

    /* Crucially, a stateless model allocates no record payloads. */
    if (total != 0) {
        state->committed = (double *)calloc(total, sizeof(double));
        state->baseline = (double *)calloc(total, sizeof(double));
        state->trial = (double *)calloc(total, sizeof(double));
        if (state->committed == NULL || state->baseline == NULL ||
            state->trial == NULL) goto fail;
        if (initialize) {
            for (i = 0; i < element_count; ++i) {
                const CcxElementStateType *entry;
                if (state->size[i] == 0) continue;
                entry = find_type(type_by_element[i], types, type_count);
                if (entry->initialize != NULL &&
                    entry->initialize(i, state->committed + state->offset[i],
                                      state->size[i], entry->context) != 0)
                    goto fail;
            }
            memcpy(state->baseline, state->committed, total * sizeof(double));
            memcpy(state->trial, state->committed, total * sizeof(double));
        }
    }
    return state;

fail:
    ccx_element_state_destroy(state);
    return NULL;
}

void ccx_element_state_destroy(CcxElementState *state)
{
    if (state == NULL) return;
    free(state->offset);
    free(state->size);
    free(state->schema);
    free(state->committed);
    free(state->baseline);
    free(state->trial);
    free(state);
}

int ccx_element_state_has_records(const CcxElementState *state)
{ return state != NULL && state->payload_size != 0; }

int ccx_element_state_increment_is_open(const CcxElementState *state)
{ return state != NULL && state->increment_open; }

size_t ccx_element_state_record_length(const CcxElementState *state, size_t e)
{ return state != NULL && state->size != NULL && e < state->element_count ?
    state->size[e] : 0; }

uint64_t ccx_element_state_schema(const CcxElementState *state, size_t e)
{ return state != NULL && state->schema != NULL && e < state->element_count ?
    state->schema[e] : 0; }

static void *record(double *base, const CcxElementState *state, size_t e)
{
    if (state == NULL || state->size == NULL || e >= state->element_count ||
        state->size[e] == 0 ||
        base == NULL) return NULL;
    return base + state->offset[e];
}

void *ccx_element_state_committed(CcxElementState *state, size_t e)
{ return state == NULL ? NULL : record(state->committed, state, e); }

void *ccx_element_state_trial(CcxElementState *state, size_t e)
{ return state == NULL ? NULL : record(state->trial, state, e); }

int ccx_element_state_trial_view(CcxElementState *state,
                                 CcxElementStateView *view)
{
    if (view == NULL) return -1;
    view->trial_values = state == NULL ? NULL : state->trial;
    view->offset = state == NULL ? NULL : state->offset;
    view->length = state == NULL ? NULL : state->size;
    view->schema = state == NULL ? NULL : state->schema;
    view->element_count = state == NULL ? 0 : state->element_count;
    return 0;
}

int ccx_element_state_begin(CcxElementState *state)
{
    if (state == NULL) return 0;
    if (state->increment_open) return -1;
    if (state->payload_size != 0) {
        memcpy(state->baseline, state->committed,
               state->payload_size * sizeof(double));
        memcpy(state->trial, state->baseline,
               state->payload_size * sizeof(double));
    }
    state->increment_open = 1;
    return 0;
}

int ccx_element_state_reset_trial(CcxElementState *state)
{
    if (state == NULL) return 0;
    if (!state->increment_open) return -1;
    if (state->payload_size != 0)
        memcpy(state->trial, state->baseline,
               state->payload_size * sizeof(double));
    return 0;
}

int ccx_element_state_accept(CcxElementState *state)
{
    if (state == NULL) return 0;
    if (!state->increment_open) return -1;
    if (state->payload_size != 0)
        memcpy(state->committed, state->trial,
               state->payload_size * sizeof(double));
    state->increment_open = 0;
    return 0;
}

int ccx_element_state_reject(CcxElementState *state)
{
    if (state == NULL) return 0;
    if (!state->increment_open) return -1;
    if (state->payload_size != 0) {
        memcpy(state->committed, state->baseline,
               state->payload_size * sizeof(double));
        memcpy(state->trial, state->baseline,
               state->payload_size * sizeof(double));
    }
    state->increment_open = 0;
    return 0;
}
