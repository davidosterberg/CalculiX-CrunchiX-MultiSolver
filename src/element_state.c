#include "CalculiX.h"

#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <errno.h>
#include <limits.h>

/* version 2: same layout, the records belong to a nonlinear solution */
#define CCX_ELEMENT_STATE_RESTART_VERSION UINT32_C(1)
#define CCX_ELEMENT_STATE_RESTART_NONLINEAR UINT32_C(2)
#define CCX_ELEMENT_STATE_RESTART_NAME_MAX 256
typedef struct {
    double key[59];
    double cm[21 * 21];
    double mref[21];
} CcxMitc3pMetricCacheEntry;

/* Derived data, recomputable from the model: never written to .elstate and
 * not part of begin/reset/accept/reject. Starts empty after a restart.
 */
typedef struct {
    int has_mitc3p;
    int mitc3p_metric_disabled;
    CcxMitc3pMetricCacheEntry **mitc3p_metric_by_element;
} CcxElementDerivedCache;

struct CcxElementState {
    /* Persistent records: only committed (with size/schema) is serialized. */
    size_t element_count;
    uint64_t *offset;
    uint64_t *size;
    uint64_t *schema;
    double *committed;
    double *baseline;
    double *trial;
    size_t payload_size;
    int increment_open;
    int nonlinear;
    CcxElementDerivedCache cache;
};

static CcxElementState *active_element_state=NULL;
static ITG active_element_nlgeom=0;

void FORTRAN(ccx_element_state_mitc3p_metric_get,(ITG *element,
        const double *key,double *cm,double *mref,ITG *found))
{
    CcxElementState *state = active_element_state;
    CcxMitc3pMetricCacheEntry *entry;
    size_t e;
    if (found == NULL) return;
    *found = 0;
    if (state == NULL || !state->cache.has_mitc3p || element == NULL ||
        *element <= 0 || key == NULL || cm == NULL || mref == NULL) return;
    e = (size_t)(*element - 1);
    if (e >= state->element_count) return;
#pragma omp critical(ccx_mitc3p_metric_cache)
    {
        if (!state->cache.mitc3p_metric_disabled &&
            state->cache.mitc3p_metric_by_element != NULL &&
            (entry = state->cache.mitc3p_metric_by_element[e]) != NULL &&
            memcmp(entry->key, key, sizeof(entry->key)) == 0) {
            memcpy(cm, entry->cm, sizeof(entry->cm));
            memcpy(mref, entry->mref, sizeof(entry->mref));
            *found = 1;
        }
    }
}

void FORTRAN(ccx_element_state_mitc3p_metric_put,(ITG *element,
        const double *key,const double *cm,const double *mref))
{
    CcxElementState *state = active_element_state;
    CcxMitc3pMetricCacheEntry *entry;
    size_t e;
    if (state == NULL || !state->cache.has_mitc3p || element == NULL ||
        *element <= 0 || key == NULL || cm == NULL || mref == NULL) return;
    e = (size_t)(*element - 1);
    if (e >= state->element_count) return;
#pragma omp critical(ccx_mitc3p_metric_cache)
    {
        if (!state->cache.mitc3p_metric_disabled) {
            if (state->cache.mitc3p_metric_by_element == NULL) {
                state->cache.mitc3p_metric_by_element =
                    (CcxMitc3pMetricCacheEntry **)calloc(
                        state->element_count,
                        sizeof(*state->cache.mitc3p_metric_by_element));
                if (state->cache.mitc3p_metric_by_element == NULL)
                    state->cache.mitc3p_metric_disabled = 1;
            }
            if (!state->cache.mitc3p_metric_disabled) {
                entry = state->cache.mitc3p_metric_by_element[e];
                if (entry == NULL) {
                    entry = (CcxMitc3pMetricCacheEntry *)malloc(
                        sizeof(*entry));
                    if (entry == NULL) {
                        state->cache.mitc3p_metric_disabled = 1;
                    } else {
                        state->cache.mitc3p_metric_by_element[e] = entry;
                    }
                }
                if (entry != NULL) {
                    memcpy(entry->key, key, sizeof(entry->key));
                    memcpy(entry->cm, cm, sizeof(entry->cm));
                    memcpy(entry->mref, mref, sizeof(entry->mref));
                } else {
                    state->cache.mitc3p_metric_disabled = 1;
                }
            }
        }
    }
}

void ccx_element_state_set_active(CcxElementState *state, int nonlinear_geometry)
{
    active_element_state=state;
    active_element_nlgeom=(state!=NULL && nonlinear_geometry!=0) ? 1 : 0;
}

static const double *buckling_preload=NULL,*buckling_increment=NULL;
static int buckling_mt=0;

void ccx_element_state_set_buckling(const double *preload,
                                    const double *increment, int mt)
{
    buckling_preload=preload;
    buckling_increment=increment;
    buckling_mt=mt;
}

void FORTRAN(ccx_element_state_get_buckling,(ITG *node,double *preload,
                                             double *increment))
{
    /* six displacement components of a node */
    size_t first=(size_t)buckling_mt*(size_t)(*node-1)+1;
    if(buckling_increment==NULL || buckling_mt<7){
        printf("*ERROR in element_state: no displacements for buckling\n");
        exit(201);
    }
    if(buckling_preload==NULL) memset(preload,0,6*sizeof(double));
    else memcpy(preload,buckling_preload+first,6*sizeof(double));
    memcpy(increment,buckling_increment+first,6*sizeof(double));
}

void FORTRAN(ccx_element_state_get_nlgeom,(ITG *value))
{
    *value=active_element_nlgeom;
}

void FORTRAN(ccx_element_state_get_trial,(ITG *element,double *values,
                                          ITG *capacity,ITG *length,
                                          uint64_t *schema))
{
    CcxElementStateView view;
    size_t e,n;
    *length=0;
    *schema=0;
    if(active_element_state==NULL || *element<=0 || *capacity<0) return;
    e=(size_t)(*element-1);
    if(ccx_element_state_trial_view(active_element_state,&view)!=0 ||
       e>=view.element_count || view.length==NULL || view.offset==NULL ||
       view.schema==NULL || view.trial_values==NULL ||
       view.length[e]>(uint64_t)*capacity) return;
    n=(size_t)view.length[e];
    if(n>0) memcpy(values,view.trial_values+view.offset[e],n*sizeof(double));
    *length=(ITG)n;
    *schema=view.schema[e];
}

void FORTRAN(ccx_element_state_set_trial,(ITG *element,const double *values,
                                          ITG *length,uint64_t *schema))
{
    CcxElementStateView view;
    size_t e,n;
    if(active_element_state==NULL || element==NULL || values==NULL ||
       length==NULL || schema==NULL || *element<=0 || *length<0) return;
    e=(size_t)(*element-1);
    if(ccx_element_state_trial_view(active_element_state,&view)!=0 ||
       e>=view.element_count || view.length==NULL || view.offset==NULL ||
       view.schema==NULL || view.trial_values==NULL ||
       view.length[e]!=(uint64_t)*length || view.schema[e]!=*schema) return;
    n=(size_t)view.length[e];
    if(n>0) memcpy(view.trial_values+view.offset[e],values,n*sizeof(double));
}

static int restart_path(char *path, size_t capacity, const char *jobname)
{
    size_t length = 0;
    if (path == NULL || capacity == 0 || jobname == NULL) return -1;
    while (length < 132 && jobname[length] != '\0') ++length;
    if (length + sizeof(".elstate") > capacity) return -1;
    memcpy(path, jobname, length);
    memcpy(path + length, ".elstate", sizeof(".elstate"));
    return 0;
}

static const char element_state_restart_magic[8] = {'C','C','X','E','L','S','T','1'};

int ccx_element_state_restart_layout(const char *jobname,
                                     size_t element_count,
                                     uint64_t *length, uint64_t *schema)
{
    char path[CCX_ELEMENT_STATE_RESTART_NAME_MAX];
    char magic[sizeof(element_state_restart_magic)];
    FILE *file;
    uint32_t version;
    uint64_t count, payload, sum = 0;
    size_t i;
    int result = -1;
    if (restart_path(path, sizeof(path), jobname) != 0 ||
        (element_count != 0 && (length == NULL || schema == NULL))) return -1;
    file = fopen(path, "rb");
    if (file == NULL) return errno == ENOENT ? 1 : -1;
    if (fread(magic, 1, sizeof(magic), file) != sizeof(magic) ||
        memcmp(magic, element_state_restart_magic, sizeof(magic)) != 0 ||
        fread(&version, sizeof(version), 1, file) != 1 ||
        fread(&count, sizeof(count), 1, file) != 1 ||
        fread(&payload, sizeof(payload), 1, file) != 1 ||
        (version != CCX_ELEMENT_STATE_RESTART_VERSION &&
         version != CCX_ELEMENT_STATE_RESTART_NONLINEAR) ||
        count != (uint64_t)element_count) goto done;
    for (i = 0; i < element_count; ++i) {
        uint64_t bytes;
        if (fread(&length[i], sizeof(length[i]), 1, file) != 1 ||
            fread(&schema[i], sizeof(schema[i]), 1, file) != 1 ||
            length[i] > (uint64_t)(SIZE_MAX / sizeof(double)) ||
            sum > UINT64_MAX - length[i]) goto done;
        bytes = length[i] * sizeof(double);
        if (bytes > LONG_MAX || fseek(file, (long)bytes, SEEK_CUR) != 0)
            goto done;
        sum += length[i];
    }
    if (sum != payload || fgetc(file) != EOF || ferror(file)) goto done;
    result = 0;
done:
    fclose(file);
    return result;
}

int ccx_element_state_write_restart(const CcxElementState *state,
                                    const char *jobname)
{
    char path[CCX_ELEMENT_STATE_RESTART_NAME_MAX];
    FILE *file;
    uint32_t version = CCX_ELEMENT_STATE_RESTART_VERSION;
    uint64_t count, payload;
    size_t i;
    int result = -1;
    if (state == NULL || state->payload_size == 0) return 0;
    if (state->nonlinear) version = CCX_ELEMENT_STATE_RESTART_NONLINEAR;
    if (restart_path(path, sizeof(path), jobname) != 0) return -1;
    file = fopen(path, "wb");
    if (file == NULL) return -1;
    count = (uint64_t)state->element_count;
    payload = (uint64_t)state->payload_size;
    if (fwrite(element_state_restart_magic, 1, sizeof(element_state_restart_magic), file) !=
            sizeof(element_state_restart_magic) ||
        fwrite(&version, sizeof(version), 1, file) != 1 ||
        fwrite(&count, sizeof(count), 1, file) != 1 ||
        fwrite(&payload, sizeof(payload), 1, file) != 1) goto done;
    for (i = 0; i < state->element_count; ++i) {
        uint64_t length = state->size[i];
        uint64_t schema = state->schema[i];
        if (fwrite(&length, sizeof(length), 1, file) != 1 ||
            fwrite(&schema, sizeof(schema), 1, file) != 1 ||
            (length != 0 && fwrite(state->committed + state->offset[i],
                sizeof(double), (size_t)length, file) != (size_t)length))
            goto done;
    }
    if (fflush(file) == 0 && ferror(file) == 0) result = 0;
done:
    if (fclose(file) != 0) result = -1;
    return result;
}

int ccx_element_state_read_restart(CcxElementState *state,
                                   const char *jobname)
{
    char path[CCX_ELEMENT_STATE_RESTART_NAME_MAX];
    char magic[sizeof(element_state_restart_magic)];
    FILE *file;
    uint32_t version;
    uint64_t count, payload;
    double *values = NULL;
    size_t i;
    int result = -1;
    if (state == NULL || state->payload_size == 0) return 0;
    if (restart_path(path, sizeof(path), jobname) != 0) return -1;
    file = fopen(path, "rb");
    if (file == NULL) return -1;
    if (fread(magic, 1, sizeof(magic), file) != sizeof(magic) ||
        memcmp(magic, element_state_restart_magic, sizeof(magic)) != 0 ||
        fread(&version, sizeof(version), 1, file) != 1 ||
        fread(&count, sizeof(count), 1, file) != 1 ||
        fread(&payload, sizeof(payload), 1, file) != 1 ||
        (version != CCX_ELEMENT_STATE_RESTART_VERSION &&
         version != CCX_ELEMENT_STATE_RESTART_NONLINEAR) ||
        count != (uint64_t)state->element_count ||
        payload != (uint64_t)state->payload_size) goto done;
    values = (double *)malloc(state->payload_size * sizeof(double));
    if (values == NULL) goto done;
    for (i = 0; i < state->element_count; ++i) {
        uint64_t length, schema;
        if (fread(&length, sizeof(length), 1, file) != 1 ||
            fread(&schema, sizeof(schema), 1, file) != 1 ||
            length != state->size[i] || schema != state->schema[i] ||
            (length != 0 && fread(values + state->offset[i], sizeof(double),
                (size_t)length, file) != (size_t)length)) goto done;
    }
    if (fgetc(file) != EOF || ferror(file)) goto done;
    memcpy(state->committed, values, state->payload_size * sizeof(double));
    memcpy(state->baseline, values, state->payload_size * sizeof(double));
    memcpy(state->trial, values, state->payload_size * sizeof(double));
    state->increment_open = 0;
    state->nonlinear = version == CCX_ELEMENT_STATE_RESTART_NONLINEAR;
    result = 0;
done:
    free(values);
    fclose(file);
    return result;
}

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
            if (entry->type != NULL && strcmp(entry->type, "MITC3P") == 0)
                state->cache.has_mitc3p = 1;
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
    if (state->cache.mitc3p_metric_by_element != NULL) {
        size_t i;
        for (i = 0; i < state->element_count; ++i)
            free(state->cache.mitc3p_metric_by_element[i]);
        free(state->cache.mitc3p_metric_by_element);
    }
    free(state);
}

int ccx_element_state_has_records(const CcxElementState *state)
{ return state != NULL && state->payload_size != 0; }

int ccx_element_state_increment_is_open(const CcxElementState *state)
{ return state != NULL && state->increment_open; }

int ccx_element_state_is_nonlinear(const CcxElementState *state)
{ return state != NULL && state->nonlinear; }

void ccx_element_state_set_linear(CcxElementState *state)
{ if (state != NULL) state->nonlinear = 0; }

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
    state->nonlinear = 1;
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
