#pragma once
#include <stddef.h>
#ifndef CURVES_H
#define CURVES_H

#ifdef __cplusplus
extern "C" {
#endif

/* Function pointer type for parametric 2D curves */
typedef void (*Param2D)(double t01, double *x, double *y);

/* Curve generators (deterministic; t01 in [0,1]) */
void curve_sin_cos2(double t01, double *x, double *y);
void curve_folium_bourke(double t01, double *x, double *y);
void curve_circle(double t01, double *x, double *y);
void curve_ellipse(double t01, double *x, double *y);
void curve_lissajous(double t01, double *x, double *y);
void curve_archimedean_spiral(double t01, double *x, double *y);
void curve_log_spiral(double t01, double *x, double *y);
void curve_epitrochoid(double t01, double *x, double *y);
void curve_rose(double t01, double *x, double *y);
void curve_lemniscate_bernoulli(double t01, double *x, double *y);
void curve_superellipse(double t01, double *x, double *y);
void curve_cardioid(double t01, double *x, double *y);


/* Simple registry entry */
typedef struct {
    const char *name;
    const char *desc;
    Param2D     fn;
} CurveEntry;

/* Export registry */
extern const CurveEntry CURVES[];
extern const size_t     NUM_CURVES;

#ifdef __cplusplus
}
#endif
#endif /* CURVES_H */
