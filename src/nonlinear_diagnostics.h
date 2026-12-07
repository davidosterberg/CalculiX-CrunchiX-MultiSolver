#ifndef CCX_NONLINEAR_DIAGNOSTICS_H
#define CCX_NONLINEAR_DIAGNOSTICS_H

#include "CalculiX.h"

#ifdef CCX_ENABLE_NONLINEAR_DIAGNOSTICS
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
#else
#define ccx_nldiag_iteration(...) ((void)0)
#define ccx_nldiag_cutback(...) ((void)0)
#endif

#endif
