#ifndef CCX_ELEMENT_STATE_H
#define CCX_ELEMENT_STATE_H

#include <stddef.h>
#include <stdint.h>

/* Optional per-element state, separate from material integration-point SDVs.
 *
 * Persistence rule: every value in an element record is state. It follows
 * begin/reset/accept/reject, and the committed copy is saved to .elstate.
 * Anything recomputable from the model must stay out of the records, in
 * CcxElementDerivedCache (element_state.c), which is never saved.
 *
 * A stateless service owns only its small handle, with no per-element arrays
 * or record payload allocations.
 */
typedef struct CcxElementState CcxElementState;

typedef int (*CcxElementStateInit)(size_t element, void *record,
                                   size_t record_length, void *context);

typedef struct {
    const char *type;
    unsigned int schema_version;
    size_t record_length; /* number of double values */
    CcxElementStateInit initialize;
    void *context;
} CcxElementStateType;

/* Stable flat view for explicit C/Fortran assembly interfaces. Offsets and
 * lengths are in double values; schema is an integer*8-compatible value.
 */
typedef struct {
    double *trial_values;
    const uint64_t *offset;
    const uint64_t *length;
    const uint64_t *schema;
    size_t element_count;
} CcxElementStateView;

/* type_by_element has element_count entries; NULL entries are stateless.
 * Registered type descriptors must outlive the returned service.
 */
CcxElementState *ccx_element_state_create(
    size_t element_count, const char *const *type_by_element,
    const CcxElementStateType *types, size_t type_count, int initialize);
void ccx_element_state_destroy(CcxElementState *state);

int ccx_element_state_has_records(const CcxElementState *state);
int ccx_element_state_increment_is_open(const CcxElementState *state);
/* 1 if the last static solution is that of an accepted nonlinear increment, so
 * that a perturbation step can linearize about it; kept in .elstate. A linear
 * step calls set_linear. */
int ccx_element_state_is_nonlinear(const CcxElementState *state);
void ccx_element_state_set_linear(CcxElementState *state);
/* Buckling: nodal displacements (mi[1]+1 values per node) of a nonlinear
 * preload (NULL: undeformed shell) and of the buckling load, read by the shell elements
 * during assembly of the buckling matrix; NULL afterwards. */
void ccx_element_state_set_buckling(const double *preload,
                                    const double *increment, int mt);
size_t ccx_element_state_record_length(const CcxElementState *state,
                                       size_t element);
uint64_t ccx_element_state_schema(const CcxElementState *state,
                                  size_t element);
int ccx_element_state_trial_view(CcxElementState *state,
                                 CcxElementStateView *view);
void *ccx_element_state_committed(CcxElementState *state, size_t element);
void *ccx_element_state_trial(CcxElementState *state, size_t element);
/* Scoped recovery context; the Fortran bridge copies trial records and
 * exposes whether nonlinear geometry is active for this recovery call. */
void ccx_element_state_set_active(CcxElementState *state,
                                  int nonlinear_geometry);

/* begin snapshots committed state; reset_trial is called before each
 * equilibrium evaluation; accept commits the converged trial; reject restores
 * the increment baseline. Calls on an empty service are harmless.
 */
int ccx_element_state_begin(CcxElementState *state);
int ccx_element_state_reset_trial(CcxElementState *state);
int ccx_element_state_accept(CcxElementState *state);
int ccx_element_state_reject(CcxElementState *state);

/* Persist only committed records in a versioned sidecar next to the native
 * CalculiX restart files. jobname is the unextended solver job name.
 */
int ccx_element_state_write_restart(const CcxElementState *state,
                                    const char *jobname);
int ccx_element_state_read_restart(CcxElementState *state,
                                   const char *jobname);
/* Return 0 for a valid sidecar, 1 when no sidecar exists, and -1 when it is
 * present but invalid. Arrays have element_count entries.
 */
int ccx_element_state_restart_layout(const char *jobname,
                                     size_t element_count,
                                     uint64_t *length, uint64_t *schema);

#endif
