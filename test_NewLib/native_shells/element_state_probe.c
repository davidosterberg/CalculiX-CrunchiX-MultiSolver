#include "element_state.h"
#include "element_state_registry.h"

#include <assert.h>
#include <stdio.h>
#include <string.h>

static int init_record(size_t element, void *record, size_t size, void *context)
{
    double *value = (double *)record;
    (void)context;
    if (size != (element == 1 ? 2 : 1)) return -1;
    value[0] = 10.0 + (double)element;
    if (size == 2) value[1] = 20.0 + (double)element;
    return 0;
}

int main(void)
{
    const char *mixed[] = {"SHELL_A", "SHELL_B", "SOLID"};
    const char *plain[] = {"SOLID", "BEAM"};
    const CcxElementStateType types[] = {
        {"SHELL_A", 3, 1, init_record, NULL},
        {"SHELL_B", 8, 2, init_record, NULL}
    };
    CcxElementState *state;
    CcxElementStateView view;
    double *trial, *committed;

    state = ccx_element_state_create(2, plain, types, 2, 1);
    assert(state != NULL && !ccx_element_state_has_records(state));
    assert(ccx_element_state_trial_view(state, &view) == 0);
    assert(view.trial_values == NULL && view.offset == NULL &&
           view.length == NULL && view.schema == NULL);
    assert(ccx_element_state_begin(state) == 0);
    assert(ccx_element_state_accept(state) == 0);
    ccx_element_state_destroy(state);

    state = ccx_element_state_create(3, mixed, types, 2, 1);
    assert(state != NULL && ccx_element_state_has_records(state));
    assert(ccx_element_state_record_length(state, 0) == 1);
    assert(ccx_element_state_schema(state, 0) == 3);
    assert(ccx_element_state_record_length(state, 1) == 2);
    assert(ccx_element_state_schema(state, 1) == 8);
    assert(ccx_element_state_record_length(state, 2) == 0);
    assert(ccx_element_state_trial_view(state, &view) == 0);
    assert(view.element_count == 3 && view.offset[0] == 0 &&
           view.length[0] == 1 && view.schema[0] == 3 &&
           view.offset[1] == 1 && view.length[1] == 2 &&
           view.offset[2] == 3 && view.length[2] == 0);
    trial = (double *)ccx_element_state_trial(state, 1);
    committed = (double *)ccx_element_state_committed(state, 1);
    assert(trial[0] == 11.0 && trial[1] == 21.0);

    assert(ccx_element_state_begin(state) == 0);
    assert(ccx_element_state_increment_is_open(state));
    trial[0] = 99.0;
    assert(ccx_element_state_reset_trial(state) == 0);
    assert(trial[0] == 11.0);
    trial[0] = 42.0;
    assert(ccx_element_state_reject(state) == 0);
    assert(committed[0] == 11.0 && trial[0] == 11.0);

    assert(ccx_element_state_begin(state) == 0);
    trial[0] = 44.0;
    assert(ccx_element_state_reset_trial(state) == 0);
    assert(ccx_element_state_increment_is_open(state));
    assert(trial[0] == 11.0);
    trial[0] = 43.0;
    assert(ccx_element_state_accept(state) == 0);
    assert(!ccx_element_state_increment_is_open(state));
    assert(committed[0] == 43.0);
    {
        char jobname[96], sidecar[112];
        CcxElementState *restored;
        snprintf(jobname, sizeof(jobname), "element_state_probe_%lu",
                 (unsigned long)(uintptr_t)state);
        snprintf(sidecar, sizeof(sidecar), "%s.elstate", jobname);
        assert(ccx_element_state_write_restart(state, jobname) == 0);
        restored = ccx_element_state_create(3, mixed, types, 2, 1);
        assert(restored != NULL);
        assert(((double *)ccx_element_state_committed(restored, 0))[0] ==
               10.0);
        assert(ccx_element_state_read_restart(restored, jobname) == 0);
        assert(((double *)ccx_element_state_committed(restored, 1))[0] ==
               43.0);
        assert(((double *)ccx_element_state_trial(restored, 1))[0] == 43.0);
        assert(ccx_element_state_read_restart(restored,
                   "element_state_probe_missing_restart") != 0);
        ccx_element_state_destroy(restored);
        assert(remove(sidecar) == 0);
    }
    ccx_element_state_destroy(state);

    {
        const ITG formulation[] = {2, 0, 2};
        const ITG connectivity[] = {1, 2, 3, 1, 3, 4, 1, 4, 3};
        const ITG element_offsets[] = {0, 3, 6};
        const double coordinates[] = {
            0.0, 0.0, 0.0,  1.0, 0.0, 0.0,
            1.0, 1.0, 0.0,  0.0, 1.0, 0.0
        };
        uint64_t lengths[3], schemas[3];
        ITG restart_formulation[] = {0, 0, 0};
        char jobname[96], sidecar[112];
        double *director;

        state = NULL;
        assert(ccx_element_state_create_for_model(
                   &state, 3, formulation, coordinates, connectivity,
                   element_offsets) == 0);
        assert(state != NULL && ccx_element_state_has_records(state));
        assert(ccx_element_state_record_length(state, 0) == 3);
        assert(ccx_element_state_schema(state, 0) == 1);
        assert(ccx_element_state_record_length(state, 1) == 0);
        director = (double *)ccx_element_state_committed(state, 0);
        assert(director[0] == 0.0 && director[1] == 0.0 && director[2] == 1.0);
        director = (double *)ccx_element_state_committed(state, 2);
        assert(director[0] == 0.0 && director[1] == 0.0 && director[2] == -1.0);
        director[0] = 0.125;
        director[1] = -0.25;
        director[2] = 0.960143218483576;
        snprintf(jobname, sizeof(jobname), "element_state_model_%lu",
                 (unsigned long)(uintptr_t)state);
        snprintf(sidecar, sizeof(sidecar), "%s.elstate", jobname);
        assert(ccx_element_state_write_restart(state, jobname) == 0);
        assert(ccx_element_state_restart_layout(jobname, 3, lengths,
                                                schemas) == 0);
        assert(lengths[0] == 3 && schemas[0] == 1 &&
               lengths[1] == 0 && lengths[2] == 3 && schemas[2] == 1);
        ccx_element_state_destroy(state);
        state = NULL;
        assert(ccx_element_state_restore_for_model(
                   &state, 3, restart_formulation, coordinates, connectivity,
                   element_offsets, jobname) == 0);
        assert(restart_formulation[0] == 2 && restart_formulation[2] == 2);
        director = (double *)ccx_element_state_committed(state, 2);
        assert(director[0] == 0.125 && director[1] == -0.25 &&
               director[2] == 0.960143218483576);
        ccx_element_state_destroy(state);
        assert(remove(sidecar) == 0);
    }
    return 0;
}
