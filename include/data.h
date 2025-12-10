#pragma once
typedef struct {
    double *x;
    double *y;
    int n_points;
} DataPoints;

double* compute_parameters(const DataPoints *data);
int build_interior_candidates(const double *params, int n_points, double cand[], int max_cand);

DataPoints* generate_parametric_data(int n_points, double noise, void (*f)(double, double*, double*));
void free_data_points(DataPoints *data);
