#pragma once
#include "tinyspline.h"
typedef struct {
    double x_min, x_max, y_min, y_max;
    double dx_span, dy_span;
    double *params;
    double *cand;
    int Kc;
    int m_max;
} RunCtx;

typedef struct {
    unsigned char *mask; // Kc length
    int Kc;
    double *ctrl;        // 3 * MAX_CONTROL_POINTS
    int m_active;
    int P_active;
    double fitness;
} Individual;

void enforce_mask_budget(Individual *ind, int m_max);
void decode_knot_vector(const RunCtx *ctx, const Individual *ind,
                        tsReal **out_knots, size_t *out_n_knots, int *out_m, int *out_P);
double knot_structure_penalty_1d(const tsReal *U, size_t nU);
