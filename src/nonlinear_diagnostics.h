#ifndef CCX_NONLINEAR_DIAGNOSTICS_H
#define CCX_NONLINEAR_DIAGNOSTICS_H

#include "CalculiX.h"

#ifdef CCX_ENABLE_NONLINEAR_DIAGNOSTICS
void ccx_nldiag_contact_reset(void);
void ccx_nldiag_contact_counts(ITG *open_count, ITG *sticking_count,
                               ITG *sliding_count);
void FORTRAN(ccx_nldiag_contact_point,(ITG *point, ITG *state));
void FORTRAN(ccx_nldiag_contact_site_register,(ITG *site_id,
    ITG *formulation, ITG *slave_element, ITG *slave_face,
    ITG *slave_node_count, ITG *slave_nodes, ITG *master_element,
    ITG *master_face, ITG *master_node_count, ITG *master_nodes,
    ITG *has_master, double *slave_position, double *master_position,
    ITG *has_gap, double *gap));
void FORTRAN(ccx_nldiag_contact_site_update,(ITG *site_id,
    ITG *contact_status, ITG *friction_status, ITG *has_gap, double *gap,
    ITG *has_normal_pressure, double *normal_pressure,
    ITG *has_slip, double *slip_magnitude,
    ITG *has_trial_shear, double *trial_shear,
    ITG *has_friction_limit, double *friction_limit));
void ccx_nldiag_contact_sites_write(char *jobname, ITG step,
    ITG increment, ITG attempt, ITG iteration, double time);
void ccx_nldiag_iteration(char *jobname, ITG step, ITG increment,
                          ITG attempt, ITG iteration, double time,
                          double increment_time, double global_residual_norm,
                          double linear_residual_norm,
                          double displacement_correction_norm,
                          ITG open_count, ITG sticking_count,
                          ITG sliding_count, double maximum_penetration,
                          ITG contact_state_changes, ITG contact_springs,
                          ITG contact_state_changed, double line_search_factor);
void ccx_nldiag_cutback(char *jobname, ITG step, ITG increment,
                        ITG attempt, const char *reason,
                        double old_increment, double new_increment);
void ccx_nldiag_pressure_recovery(char *jobname, ITG step, ITG provisional_increment,
                                  double pressure_ratio, double threshold);
#else
static inline void ccx_nldiag_contact_reset(void) {}
static inline void ccx_nldiag_contact_counts(ITG *open_count,
                                              ITG *sticking_count,
                                              ITG *sliding_count) {
    *open_count = -1;
    *sticking_count = -1;
    *sliding_count = -1;
}
#define ccx_nldiag_iteration(...) ((void)0)
#define ccx_nldiag_cutback(...) ((void)0)
#define ccx_nldiag_pressure_recovery(...) ((void)0)
void FORTRAN(ccx_nldiag_contact_site_register,(ITG *site_id,
    ITG *formulation, ITG *slave_element, ITG *slave_face,
    ITG *slave_node_count, ITG *slave_nodes, ITG *master_element,
    ITG *master_face, ITG *master_node_count, ITG *master_nodes,
    ITG *has_master, double *slave_position, double *master_position,
    ITG *has_gap, double *gap));
void FORTRAN(ccx_nldiag_contact_site_update,(ITG *site_id,
    ITG *contact_status, ITG *friction_status, ITG *has_gap, double *gap,
    ITG *has_normal_pressure, double *normal_pressure,
    ITG *has_slip, double *slip_magnitude,
    ITG *has_trial_shear, double *trial_shear,
    ITG *has_friction_limit, double *friction_limit));
static inline void ccx_nldiag_contact_sites_write(char *jobname, ITG step,
    ITG increment, ITG attempt, ITG iteration, double time) {
    (void)jobname; (void)step; (void)increment; (void)attempt;
    (void)iteration; (void)time;
}
#endif

#endif
