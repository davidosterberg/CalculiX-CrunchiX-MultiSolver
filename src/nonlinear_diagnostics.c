#include "nonlinear_diagnostics.h"

#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

enum {
    CCX_NLDIAG_CONTACT_UNCLASSIFIED = -1,
    CCX_NLDIAG_CONTACT_OPEN = 0,
    CCX_NLDIAG_CONTACT_STICKING = 1,
    CCX_NLDIAG_CONTACT_SLIDING = 2,
    CCX_NLDIAG_SITE_UNKNOWN = 0,
    CCX_NLDIAG_SITE_OPEN = 1,
    CCX_NLDIAG_SITE_CLOSED = 2,
    CCX_NLDIAG_SITE_FRICTION_UNKNOWN = 0,
    CCX_NLDIAG_SITE_FRICTION_NA = 1,
    CCX_NLDIAG_SITE_FRICTION_STICKING = 2,
    CCX_NLDIAG_SITE_FRICTION_SLIDING = 3
};

typedef struct {
    ITG site_id, formulation, contact_status, friction_status;
    ITG slave_element, slave_face, slave_node_count, slave_nodes[8];
    ITG master_element, master_face, master_node_count, master_nodes[8];
    int present, has_master, has_gap, has_normal_pressure;
    int has_slip, has_trial_shear, has_friction_limit;
    double slave_position[3], master_position[3];
    double gap, normal_pressure, slip_magnitude, trial_shear, friction_limit;
} CcxNldiagContactSite;

static ITG *ccx_nldiag_contact_states = NULL;
static size_t ccx_nldiag_contact_capacity = 0;
static CcxNldiagContactSite *ccx_nldiag_contact_sites = NULL;
static size_t ccx_nldiag_contact_site_capacity = 0;
static int ccx_nldiag_contact_sites_option = 0;
static int ccx_nldiag_runtime_enabled = 0;
static int ccx_nldiag_vectors_enabled = 0;
static FILE *ccx_nldiag_file = NULL;
static FILE *ccx_nldiag_vectors_file = NULL;
static char ccx_nldiag_path[1024] = "";
static char ccx_nldiag_vectors_path[1024] = "";

int ccx_nldiag_enabled(void) {
    return ccx_nldiag_runtime_enabled;
}

void ccx_nldiag_configure(char *jobname, ITG enabled, ITG vectors_enabled) {
    size_t n;
    ccx_nldiag_runtime_enabled = enabled > 0;
    ccx_nldiag_vectors_enabled = ccx_nldiag_runtime_enabled &&
                                 vectors_enabled > 0;
    ccx_nldiag_contact_sites_option = ccx_nldiag_runtime_enabled;
    if (!ccx_nldiag_runtime_enabled) return;
    n = 0;
    while (n < 132 && jobname[n] != '\0' && jobname[n] != ' ') ++n;
    while (n > 0 && jobname[n - 1] == ' ') --n;
    if (n >= sizeof(ccx_nldiag_path) - 32) n = sizeof(ccx_nldiag_path) - 32;
    snprintf(ccx_nldiag_path, sizeof(ccx_nldiag_path), "%.*s.nldiag.jsonl",
             (int)n, jobname);
    snprintf(ccx_nldiag_vectors_path, sizeof(ccx_nldiag_vectors_path),
             "%.*s.nldiag_vectors.jsonl", (int)n, jobname);
}

static int ccx_nldiag_contact_sites_enabled(void) {
    return ccx_nldiag_contact_sites_option;
}

static int ccx_nldiag_ensure_site_capacity(size_t needed) {
    size_t capacity, i;
    CcxNldiagContactSite *sites;
    if (needed <= ccx_nldiag_contact_site_capacity) return 1;
    capacity = ccx_nldiag_contact_site_capacity ? ccx_nldiag_contact_site_capacity : 256;
    while (capacity < needed) capacity *= 2;
    sites = (CcxNldiagContactSite *)realloc(ccx_nldiag_contact_sites,
                                             capacity * sizeof(*sites));
    if (sites == NULL) return 0;
    for (i = ccx_nldiag_contact_site_capacity; i < capacity; ++i) {
        memset(&sites[i], 0, sizeof(sites[i]));
        sites[i].contact_status = CCX_NLDIAG_SITE_UNKNOWN;
        sites[i].friction_status = CCX_NLDIAG_SITE_FRICTION_UNKNOWN;
    }
    ccx_nldiag_contact_sites = sites;
    ccx_nldiag_contact_site_capacity = capacity;
    return 1;
}

void ccx_nldiag_contact_reset(void) {
    size_t i;
    if (!ccx_nldiag_runtime_enabled) return;
    for (i = 0; i < ccx_nldiag_contact_capacity; ++i)
        ccx_nldiag_contact_states[i] = CCX_NLDIAG_CONTACT_UNCLASSIFIED;
    if (ccx_nldiag_contact_sites_enabled()) {
        for (i = 0; i < ccx_nldiag_contact_site_capacity; ++i) {
            ccx_nldiag_contact_sites[i].present = 0;
            ccx_nldiag_contact_sites[i].contact_status = CCX_NLDIAG_SITE_UNKNOWN;
            ccx_nldiag_contact_sites[i].friction_status =
                CCX_NLDIAG_SITE_FRICTION_UNKNOWN;
            ccx_nldiag_contact_sites[i].has_master = 0;
            ccx_nldiag_contact_sites[i].has_gap = 0;
            ccx_nldiag_contact_sites[i].has_normal_pressure = 0;
            ccx_nldiag_contact_sites[i].has_slip = 0;
            ccx_nldiag_contact_sites[i].has_trial_shear = 0;
            ccx_nldiag_contact_sites[i].has_friction_limit = 0;
        }
    }
}

void FORTRAN(ccx_nldiag_contact_point,(ITG *point, ITG *state)) {
    size_t needed, capacity, i;
    ITG *states;
    if (!ccx_nldiag_runtime_enabled || point == NULL || state == NULL || *point < 1)
        return;
    needed = (size_t)*point;
    /* Calls from element force evaluation may be threaded. */
#ifdef _OPENMP
    #pragma omp critical(ccx_nldiag_contact_state_update)
#endif
    {
      if (needed > ccx_nldiag_contact_capacity) {
          capacity = ccx_nldiag_contact_capacity ? ccx_nldiag_contact_capacity : 256;
          while (capacity < needed) capacity *= 2;
          states = (ITG *)realloc(ccx_nldiag_contact_states,
                                  capacity * sizeof(ITG));
          if (states != NULL) {
              for (i = ccx_nldiag_contact_capacity; i < capacity; ++i)
                  states[i] = CCX_NLDIAG_CONTACT_UNCLASSIFIED;
              ccx_nldiag_contact_states = states;
              ccx_nldiag_contact_capacity = capacity;
          }
      }
      if (needed <= ccx_nldiag_contact_capacity)
          ccx_nldiag_contact_states[needed - 1] = *state;
    }
}

void FORTRAN(ccx_nldiag_contact_site_register,(ITG *site_id,
    ITG *formulation, ITG *slave_element, ITG *slave_face,
    ITG *slave_node_count, ITG *slave_nodes, ITG *master_element,
    ITG *master_face, ITG *master_node_count, ITG *master_nodes,
    ITG *has_master, double *slave_position, double *master_position,
    ITG *has_gap, double *gap)) {
    size_t needed, i;
    CcxNldiagContactSite *site;
    if (!ccx_nldiag_contact_sites_enabled() || site_id == NULL || *site_id < 1)
        return;
    needed = (size_t)*site_id;
#ifdef _OPENMP
    #pragma omp critical(ccx_nldiag_contact_state_update)
#endif
    {
        if (ccx_nldiag_ensure_site_capacity(needed)) {
            site = &ccx_nldiag_contact_sites[needed - 1];
            site->present = 1;
            site->site_id = *site_id;
            site->formulation = formulation ? *formulation : 0;
            site->slave_element = slave_element ? *slave_element : 0;
            site->slave_face = slave_face ? *slave_face : 0;
            site->slave_node_count = slave_node_count ? *slave_node_count : 0;
            if (site->slave_node_count > 8) site->slave_node_count = 8;
            for (i = 0; i < (size_t)site->slave_node_count; ++i)
                site->slave_nodes[i] = slave_nodes ? slave_nodes[i] : 0;
            site->master_element = master_element ? *master_element : 0;
            site->master_face = master_face ? *master_face : 0;
            site->master_node_count = master_node_count ? *master_node_count : 0;
            if (site->master_node_count > 8) site->master_node_count = 8;
            for (i = 0; i < (size_t)site->master_node_count; ++i)
                site->master_nodes[i] = master_nodes ? master_nodes[i] : 0;
            site->has_master = has_master && *has_master;
            site->has_gap = has_gap && *has_gap;
            site->gap = site->has_gap && gap ? *gap : NAN;
            site->contact_status = CCX_NLDIAG_SITE_UNKNOWN;
            site->friction_status = CCX_NLDIAG_SITE_FRICTION_UNKNOWN;
            site->has_normal_pressure = 0;
            site->has_slip = 0;
            site->has_trial_shear = 0;
            site->has_friction_limit = 0;
            for (i = 0; i < 3; ++i) {
                site->slave_position[i] = slave_position ? slave_position[i] : NAN;
                site->master_position[i] = master_position ? master_position[i] : NAN;
            }
        }
    }
}

void FORTRAN(ccx_nldiag_contact_site_update,(ITG *site_id,
    ITG *contact_status, ITG *friction_status, ITG *has_gap, double *gap,
    ITG *has_normal_pressure, double *normal_pressure,
    ITG *has_slip, double *slip_magnitude,
    ITG *has_trial_shear, double *trial_shear,
    ITG *has_friction_limit, double *friction_limit)) {
    size_t needed;
    CcxNldiagContactSite *site;
    if (!ccx_nldiag_contact_sites_enabled() || site_id == NULL || *site_id < 1)
        return;
    needed = (size_t)*site_id;
#ifdef _OPENMP
    #pragma omp critical(ccx_nldiag_contact_state_update)
#endif
    {
        if (needed <= ccx_nldiag_contact_site_capacity &&
            ccx_nldiag_contact_sites[needed - 1].present) {
            site = &ccx_nldiag_contact_sites[needed - 1];
            if (contact_status) site->contact_status = *contact_status;
            if (friction_status) site->friction_status = *friction_status;
            site->has_gap = has_gap && *has_gap;
            site->gap = site->has_gap && gap ? *gap : NAN;
            site->has_normal_pressure = has_normal_pressure && *has_normal_pressure;
            site->normal_pressure = site->has_normal_pressure && normal_pressure ?
                                    *normal_pressure : NAN;
            site->has_slip = has_slip && *has_slip;
            site->slip_magnitude = site->has_slip && slip_magnitude ?
                                   *slip_magnitude : NAN;
            site->has_trial_shear = has_trial_shear && *has_trial_shear;
            site->trial_shear = site->has_trial_shear && trial_shear ?
                                *trial_shear : NAN;
            site->has_friction_limit = has_friction_limit && *has_friction_limit;
            site->friction_limit = site->has_friction_limit && friction_limit ?
                                   *friction_limit : NAN;
        }
    }
}

void ccx_nldiag_contact_counts(ITG *open_count, ITG *sticking_count,
                               ITG *sliding_count) {
    size_t i;
    ITG open = 0, sticking = 0, sliding = 0, classified = 0;
    if (!ccx_nldiag_runtime_enabled) {
        *open_count = *sticking_count = *sliding_count = -1;
        return;
    }
    for (i = 0; i < ccx_nldiag_contact_capacity; ++i) {
        switch (ccx_nldiag_contact_states[i]) {
        case CCX_NLDIAG_CONTACT_OPEN: ++open; ++classified; break;
        case CCX_NLDIAG_CONTACT_STICKING: ++sticking; ++classified; break;
        case CCX_NLDIAG_CONTACT_SLIDING: ++sliding; ++classified; break;
        }
    }
    if (classified == 0) {
        *open_count = *sticking_count = *sliding_count = -1;
    } else {
        *open_count = open;
        *sticking_count = sticking;
        *sliding_count = sliding;
    }
}

static void ccx_nldiag_number(FILE *fp, double value);

static FILE *ccx_nldiag_open(char *jobname) {
    (void)jobname;
    if (!ccx_nldiag_runtime_enabled) return NULL;
    if (ccx_nldiag_file != NULL) return ccx_nldiag_file;
    ccx_nldiag_file = fopen(ccx_nldiag_path, "w");
    if (ccx_nldiag_file == NULL) {
        fprintf(stderr, "CCX nonlinear diagnostics: cannot open '%s'\n", ccx_nldiag_path);
        return NULL;
    }
    fprintf(ccx_nldiag_file,
            "{\"schema\":\"ccx-nonlinear-diagnostics\",\"schema_version\":1,"
            "\"event\":\"metadata\",\"time_unit\":\"solver time unit\","
            "\"global_residual_norm\":\"L2 norm of assembled equation residual\","
            "\"displacement_correction_norm\":\"L-infinity norm (largest absolute correction)\","
            "\"linear_solver_residual_norm_status\":\"not computed by this build\","
            "\"contact_state_counts_status\":\"unique frictional slave integration points for mortar=1 face-to-face penalty contact; null for other formulations\","
            "\"contact_state_count_method\":\"open from current projected gap; sticking/sliding from the Coulomb trial-force decision; repeated evaluations overwrite the point state\","
             "\"contact_site_records_enabled\":%s,"
            "\"newton_vector_sidecar_enabled\":%s,"
            "\"maximum_penetration_status\":\"null unless formulation-level gap counter is available\","
            "\"contact_state_changes_status\":\"exact count unavailable; state_changed is a solver flag\"}\n",
            ccx_nldiag_contact_sites_enabled() ? "true" : "false",
            ccx_nldiag_vectors_enabled ? "true" : "false");
    fflush(ccx_nldiag_file);
    return ccx_nldiag_file;
}

static const char *ccx_nldiag_contact_status_name(ITG status) {
    switch (status) {
    case CCX_NLDIAG_SITE_OPEN: return "open";
    case CCX_NLDIAG_SITE_CLOSED: return "closed";
    default: return "unknown";
    }
}

static const char *ccx_nldiag_friction_status_name(ITG status) {
    switch (status) {
    case CCX_NLDIAG_SITE_FRICTION_NA: return "not_applicable";
    case CCX_NLDIAG_SITE_FRICTION_STICKING: return "sticking";
    case CCX_NLDIAG_SITE_FRICTION_SLIDING: return "sliding";
    default: return "unknown";
    }
}

static void ccx_nldiag_write_node_array(FILE *fp, const ITG *nodes, ITG count) {
    ITG i;
    fputc('[', fp);
    for (i = 0; i < count; ++i) {
        if (i) fputc(',', fp);
        fprintf(fp, "%d", (int)nodes[i]);
    }
    fputc(']', fp);
}

static void ccx_nldiag_write_vec3(FILE *fp, const double *v) {
    fputc('[', fp);
    ccx_nldiag_number(fp, v[0]); fputc(',', fp);
    ccx_nldiag_number(fp, v[1]); fputc(',', fp);
    ccx_nldiag_number(fp, v[2]); fputc(']', fp);
}

void ccx_nldiag_contact_sites_write(char *jobname, ITG step,
    ITG increment, ITG attempt, ITG iteration, double time) {
    size_t i;
    FILE *fp;
    CcxNldiagContactSite *site;
    if (!ccx_nldiag_contact_sites_enabled()) return;
    fp = ccx_nldiag_open(jobname);
    if (fp == NULL) return;
    for (i = 0; i < ccx_nldiag_contact_site_capacity; ++i) {
        site = &ccx_nldiag_contact_sites[i];
        if (!site->present) continue;
        fprintf(fp, "{\"schema\":\"ccx-nonlinear-diagnostics\","
                "\"schema_version\":1,\"event\":\"contact_site\","
                "\"step\":%d,\"increment\":%d,\"attempt\":%d,"
                "\"newton_iteration\":%d,\"time\":",
                (int)step, (int)increment, (int)attempt, (int)iteration);
        ccx_nldiag_number(fp, time);
        fprintf(fp, ",\"site_id\":%d,\"formulation\":\"%s\","
                "\"contact_status\":\"%s\",\"friction_status\":\"%s\","
                "\"slave\":{\"element_id\":%d,\"face_id\":%d,\"node_ids\":",
                (int)site->site_id,
                site->formulation == 1 ? "face_to_face_penalty" : "unknown",
                ccx_nldiag_contact_status_name(site->contact_status),
                ccx_nldiag_friction_status_name(site->friction_status),
                (int)site->slave_element, (int)site->slave_face);
        ccx_nldiag_write_node_array(fp, site->slave_nodes, site->slave_node_count);
        fputs(",\"position\":", fp);
        ccx_nldiag_write_vec3(fp, site->slave_position);
        fputs("},\"master\":", fp);
        if (site->has_master) {
            fprintf(fp, "{\"element_id\":%d,\"face_id\":%d,\"node_ids\":",
                    (int)site->master_element, (int)site->master_face);
            ccx_nldiag_write_node_array(fp, site->master_nodes, site->master_node_count);
            fputs(",\"projection\":", fp);
            ccx_nldiag_write_vec3(fp, site->master_position);
            fputc('}', fp);
        } else {
            fputs("null", fp);
        }
        fputs(",\"gap\":", fp);
        if (site->has_gap) ccx_nldiag_number(fp, site->gap); else fputs("null", fp);
        fputs(",\"normal_pressure\":", fp);
        if (site->has_normal_pressure) ccx_nldiag_number(fp, site->normal_pressure);
        else fputs("null", fp);
        fputs(",\"tangential_slip_magnitude\":", fp);
        if (site->has_slip) ccx_nldiag_number(fp, site->slip_magnitude);
        else fputs("null", fp);
        fputs(",\"trial_shear\":", fp);
        if (site->has_trial_shear) ccx_nldiag_number(fp, site->trial_shear);
        else fputs("null", fp);
        fputs(",\"friction_limit\":", fp);
        if (site->has_friction_limit) ccx_nldiag_number(fp, site->friction_limit);
        else fputs("null", fp);
        fputs("}\n", fp);
    }
    fflush(fp);
}

static void ccx_nldiag_number(FILE *fp, double value) {
    if (isfinite(value)) fprintf(fp, "%.17g", value);
    else fputs("null", fp);
}

static void ccx_nldiag_write_double_array(FILE *fp, const double *values,
                                          size_t count) {
    size_t i;
    fputc('[', fp);
    for (i = 0; i < count; ++i) {
        if (i) fputc(',', fp);
        ccx_nldiag_number(fp, values[i]);
    }
    fputc(']', fp);
}

static void ccx_nldiag_write_itg_array(FILE *fp, const ITG *values,
                                       size_t count) {
    size_t i;
    fputc('[', fp);
    for (i = 0; i < count; ++i) {
        if (i) fputc(',', fp);
        fprintf(fp, "%lld", (long long)values[i]);
    }
    fputc(']', fp);
}

void ccx_nldiag_newton_vector(char *jobname, ITG phase, ITG step,
    ITG increment, ITG attempt, ITG iteration, double time,
    ITG field_stride, ITG node_count, ITG equation_count,
    ITG *equation_dofs, double *base_state, double *trial_state,
    double *equation_vector, double *external_vector,
    double *internal_vector) {
    FILE *fp;
    size_t field_count, eq_count;
    (void)jobname;
    if (!ccx_nldiag_vectors_enabled || (phase != 0 && phase != 1) ||
        equation_count < 0 ||
        field_stride < 0 || node_count < 0) return;
    if (ccx_nldiag_vectors_file == NULL) {
        ccx_nldiag_vectors_file = fopen(ccx_nldiag_vectors_path, "w");
        if (ccx_nldiag_vectors_file == NULL) {
            fprintf(stderr, "CCX nonlinear diagnostics: cannot open '%s'\n",
                    ccx_nldiag_vectors_path);
            ccx_nldiag_vectors_enabled = 0;
            return;
        }
    }
    fp = ccx_nldiag_vectors_file;
    field_count = (size_t)field_stride * (size_t)node_count;
    eq_count = (size_t)equation_count;
    fprintf(fp, "{\"schema\":\"ccx-newton-vector-diagnostics\","
            "\"schema_version\":1,\"phase\":\"%s\","
            "\"step\":%lld,\"increment\":%lld,\"attempt\":%lld,"
            "\"newton_iteration\":%lld,\"time\":",
            phase == 0 ? "correction" : "assembled_residual",
            (long long)step, (long long)increment, (long long)attempt,
            (long long)iteration);
    ccx_nldiag_number(fp, time);
    fprintf(fp, ",\"field_stride\":%lld,\"node_count\":%lld,"
            "\"equation_count\":%lld,\"equation_dofs\":",
            (long long)field_stride, (long long)node_count,
            (long long)equation_count);
    ccx_nldiag_write_itg_array(fp, equation_dofs, eq_count);
    if (phase == 0) {
        fputs(",\"base_state\":", fp);
        ccx_nldiag_write_double_array(fp, base_state, field_count);
        fputs(",\"correction\":", fp);
        ccx_nldiag_write_double_array(fp, equation_vector, eq_count);
    } else {
        fputs(",\"trial_state\":", fp);
        ccx_nldiag_write_double_array(fp, trial_state, field_count);
        fputs(",\"external_force\":", fp);
        ccx_nldiag_write_double_array(fp, external_vector, eq_count);
        fputs(",\"internal_force\":", fp);
        ccx_nldiag_write_double_array(fp, internal_vector, eq_count);
        fputs(",\"residual\":", fp);
        ccx_nldiag_write_double_array(fp, equation_vector, eq_count);
    }
    fputs("}\n", fp);
    fflush(fp);
}

void ccx_nldiag_newton_correction(char *jobname, ITG step, ITG increment,
    ITG attempt, ITG iteration, double time, double factor,
    double translation_norm, double rotation_norm) {
    FILE *fp = ccx_nldiag_open(jobname);
    if (fp == NULL) return;
    fprintf(fp, "{\"schema\":\"ccx-nonlinear-diagnostics\",\"schema_version\":1,"
            "\"event\":\"newton_correction\",\"step\":%d,\"increment\":%d,"
            "\"attempt\":%d,\"newton_iteration\":%d,\"time\":",
            (int)step, (int)increment, (int)attempt, (int)iteration);
    ccx_nldiag_number(fp, time);
    fputs(",\"relaxation_factor\":", fp); ccx_nldiag_number(fp, factor);
    fputs(",\"translation_correction_norm\":", fp); ccx_nldiag_number(fp, translation_norm);
    fputs(",\"rotation_correction_norm\":", fp); ccx_nldiag_number(fp, rotation_norm);
    fputs("}\n", fp);
    fflush(fp);
}

void ccx_nldiag_iteration(char *jobname, ITG step, ITG increment,
                          ITG attempt, ITG iteration, double time,
                          double increment_time, double global_residual_norm,
                          double linear_residual_norm,
                          double displacement_correction_norm,
                          ITG open_count, ITG sticking_count,
                          ITG sliding_count, double maximum_penetration,
                          ITG contact_state_changes, ITG contact_springs,
                          ITG contact_state_changed, double line_search_factor,
                          double pressure_ratio,
                          ITG pressure_ratio_contact_elements) {
    FILE *fp = ccx_nldiag_open(jobname);
    if (fp == NULL) return;
    fprintf(fp, "{\"schema\":\"ccx-nonlinear-diagnostics\",\"schema_version\":1,"
            "\"event\":\"iteration\",\"step\":%d,\"increment\":%d,"
            "\"attempt\":%d,\"newton_iteration\":%d,\"time\":",
            (int)step, (int)increment, (int)attempt, (int)iteration);
    ccx_nldiag_number(fp, time);
    fputs(",\"increment_time\":", fp); ccx_nldiag_number(fp, increment_time);
    fputs(",\"global_residual_norm\":", fp); ccx_nldiag_number(fp, global_residual_norm);
    fputs(",\"linear_solver_residual_norm\":", fp); ccx_nldiag_number(fp, linear_residual_norm);
    fputs(",\"displacement_correction_norm\":", fp); ccx_nldiag_number(fp, displacement_correction_norm);
    fputs(",\"displacement_correction_norm_type\":\"L-infinity\"", fp);
    fputs(",\"contact\":{\"open\":", fp);
    if (open_count < 0) fputs("null", fp); else fprintf(fp, "%d", (int)open_count);
    fputs(",\"sticking\":", fp);
    if (sticking_count < 0) fputs("null", fp); else fprintf(fp, "%d", (int)sticking_count);
    fputs(",\"sliding\":", fp);
    if (sliding_count < 0) fputs("null", fp); else fprintf(fp, "%d", (int)sliding_count);
    fputs(",\"state_changes\":", fp);
    if (contact_state_changes < 0) fputs("null", fp); else fprintf(fp, "%d", (int)contact_state_changes);
    fputs(",\"state_changed\":", fp);
    if (contact_state_changed < 0) fputs("null", fp);
    else fputs(contact_state_changed ? "true" : "false", fp);
    fputs(",\"generated_contact_springs\":", fp);
    if (contact_springs < 0) fputs("null", fp); else fprintf(fp, "%d", (int)contact_springs);
    fputs(",\"maximum_penetration\":", fp);
    ccx_nldiag_number(fp, maximum_penetration);
    fputs("},\"line_search_factor\":", fp); ccx_nldiag_number(fp, line_search_factor);
    fputs(",\"pressure_ratio\":", fp); ccx_nldiag_number(fp, pressure_ratio);
    fputs(",\"pressure_ratio_contact_elements\":", fp);
    if (pressure_ratio_contact_elements < 0) fputs("null", fp);
    else fprintf(fp, "%d", (int)pressure_ratio_contact_elements);
    fputs("}\n", fp);
    fflush(fp);
}

void ccx_nldiag_cutback(char *jobname, ITG step, ITG increment,
                        ITG attempt, const char *reason,
                        double old_increment, double new_increment) {
    FILE *fp = ccx_nldiag_open(jobname);
    if (fp == NULL) return;
    fprintf(fp, "{\"schema\":\"ccx-nonlinear-diagnostics\",\"schema_version\":1,"
            "\"event\":\"cutback\",\"step\":%d,\"increment\":%d,\"attempt\":%d,"
            "\"reason\":\"%s\",\"old_increment\":",
            (int)step, (int)increment, (int)attempt, reason ? reason : "unspecified");
    ccx_nldiag_number(fp, old_increment);
    fputs(",\"new_increment\":", fp); ccx_nldiag_number(fp, new_increment);
    fputs("}\n", fp);
    fflush(fp);
}

void ccx_nldiag_pressure_recovery(char *jobname, ITG step,
                                  ITG provisional_increment,
                                  ITG recovery_pass,
                                  double pressure_ratio, double threshold) {
    FILE *fp = ccx_nldiag_open(jobname);
    if (fp == NULL) return;
    fprintf(fp, "{\"schema\":\"ccx-nonlinear-diagnostics\",\"schema_version\":1,"
            "\"event\":\"pressure_recovery\",\"step\":%d,"
            "\"provisional_increment\":%d,\"recovery_pass\":%d,\"pressure_ratio\":",
            (int)step, (int)provisional_increment, (int)recovery_pass);
    ccx_nldiag_number(fp, pressure_ratio);
    fputs(",\"threshold\":", fp);
    ccx_nldiag_number(fp, threshold);
    fputs("}\n", fp);
    fflush(fp);
}
