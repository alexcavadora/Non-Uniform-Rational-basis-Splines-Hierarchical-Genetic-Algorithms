#pragma once
#include "data.h"
#include "nurbs.h"

typedef struct {
    Individual *ind;
    int size;
    double best_fit;
    int best_idx;
} Population;

Individual run_hga_curve(const DataPoints *data);
#ifndef GA_H_CFG_SNAP
#define GA_H_CFG_SNAP
void ga_configure_snapshots(const char *base_dir, int interval, int gens_override, int pop_override);
#endif
