#include <stdlib.h>
#include <math.h>
#include "config.h"
#include "data.h"
#include "curves.h"
#include "utils.h"

DataPoints* generate_parametric_data(int n_points, double noise_level, Param2D f) {
    DataPoints *data = (DataPoints*)malloc(sizeof(DataPoints));
    data->n_points = n_points;
    data->x = (double*)malloc(n_points * sizeof(double));
    data->y = (double*)malloc(n_points * sizeof(double));

    for (int i = 0; i < n_points; i++) {
        double t01 = (n_points <= 1) ? 0.0 : (double)i / (double)(n_points - 1);
        double x, y;
        f(t01, &x, &y);
        if (noise_level > 0.0) {
            x += rand_range(-noise_level, noise_level);
            y += rand_range(-noise_level, noise_level);
        }
        data->x[i] = x;
        data->y[i] = y;
    }
    return data;
}


void free_data_points(DataPoints *d) {
    if (!d) return;
    free(d->x);
    free(d->y);
    free(d);
}


double* compute_parameters(const DataPoints *data){
    double *params = (double*)malloc(data->n_points*sizeof(double));
    double total=0.0;
    for (int i=1;i<data->n_points;i++){
        double dx=data->x[i]-data->x[i-1];
        double dy=data->y[i]-data->y[i-1];
        total += sqrt(dx*dx+dy*dy);
    }
    params[0]=0.0; double acc=0.0;
    for (int i=1;i<data->n_points-1;i++){
        double dx=data->x[i]-data->x[i-1];
        double dy=data->y[i]-data->y[i-1];
        acc += sqrt(dx*dx+dy*dy);
        params[i] = (total>0.0)?(acc/total):0.0;
    }
    params[data->n_points-1]=1.0;
    return params;
}

int build_interior_candidates(const double *params, int n_points, double cand[], int max_cand){
    int count=0;
    for (int i=1;i<n_points-1;i++){
        if ((i % THIN_EVERY_K)==0 && count<max_cand){
            double t=params[i]; if (t>0.0 && t<1.0) cand[count++]=t;
        }
    }
    // prune to strictly increasing
    int w=0;
    for(int r=0;r<count;r++){
        if (w==0 || cand[r] > cand[w-1] + 1e-10) cand[w++]=cand[r];
    }
    return w;
}
