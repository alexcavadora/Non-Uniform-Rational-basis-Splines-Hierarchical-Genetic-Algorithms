#pragma once
#include "data.h"
#include "nurbs.h"

void save_results(const RunCtx *ctx, const Individual *best, const DataPoints *data, const char *filename);
void plot_results(const char *datafile, const char *pngfile);
void plot_results_equal(double xmin, double xmax, double ymin, double ymax, const char *datfile, const char *pngfile);
void compute_plot_bounds(const RunCtx *ctx,const Individual *best,const DataPoints *data, int n_eval, double pad_frac,
                         double *xmin, double *xmax, double *ymin, double *ymax);
