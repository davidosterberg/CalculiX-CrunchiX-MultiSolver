#include "nonlinear_diagnostics.h"

#ifdef CCX_ENABLE_NONLINEAR_DIAGNOSTICS
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <math.h>

static FILE *ccx_nldiag_file = NULL;
static char ccx_nldiag_path[1024] = "";

static FILE *ccx_nldiag_open(char *jobname) {
    const char *configured = getenv("CCX_NONLINEAR_DIAGNOSTICS");
    char base[512];
    size_t n;
    if (configured == NULL || configured[0] == '\0' ||
        strcmp(configured, "0") == 0 || strcmp(configured, "off") == 0) {
        return NULL;
    }
    if (ccx_nldiag_file != NULL) return ccx_nldiag_file;
    if (strcmp(configured, "1") == 0 || strcmp(configured, "on") == 0) {
        n = 0;
        while (n < 132 && jobname[n] != '\0') ++n;
        while (n > 0 && jobname[n - 1] == ' ') --n;
        if (n >= sizeof(base)) n = sizeof(base) - 1;
        memcpy(base, jobname, n);
        base[n] = '\0';
        snprintf(ccx_nldiag_path, sizeof(ccx_nldiag_path), "%s.nldiag.jsonl", base);
    } else {
        snprintf(ccx_nldiag_path, sizeof(ccx_nldiag_path), "%s", configured);
    }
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
            "\"contact_state_counts_status\":\"null unless formulation-level counters are available\","
            "\"maximum_penetration_status\":\"null unless formulation-level gap counter is available\","
            "\"contact_state_changes_status\":\"exact count unavailable; state_changed is a solver flag\"}\n");
    fflush(ccx_nldiag_file);
    return ccx_nldiag_file;
}

static void ccx_nldiag_number(FILE *fp, double value) {
    if (isfinite(value)) fprintf(fp, "%.17g", value);
    else fputs("null", fp);
}

void ccx_nldiag_iteration(char *jobname, ITG step, ITG increment,
                          ITG attempt, ITG iteration, double time,
                          double increment_time, double global_residual_norm,
                          double linear_residual_norm,
                          double displacement_correction_norm,
                          ITG open_count, ITG sticking_count,
                          ITG sliding_count, double maximum_penetration,
                          ITG contact_state_changes, ITG contact_springs,
                          ITG contact_state_changed, double line_search_factor) {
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
#endif
