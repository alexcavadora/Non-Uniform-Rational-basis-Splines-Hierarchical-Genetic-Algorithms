#pragma once
#include "data.h"
#include "nurbs.h"

void save_results(const RunCtx *ctx, const Individual *best, const DataPoints *data, const char *filename);
void plot_results(const char *datafile, const char *pngfile);
