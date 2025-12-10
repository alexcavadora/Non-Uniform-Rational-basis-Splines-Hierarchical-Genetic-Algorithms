#include <math.h>
#include "curves.h"

#ifndef M_PI
#define M_PI 3.14159265358979323846
#endif

#ifndef M_SQRT2
#define M_SQRT2 1.41421356237309504880
#endif

/* -------------------------------------------------------------------------- */
/* Utility: map t in [0,1] to theta in [0, 2π]                                */
/* -------------------------------------------------------------------------- */
static inline double t_to_theta(double t01) {
    return 2.0 * M_PI * t01;
}

/* -------------------------------------------------------------------------- */
/* 1) Sin+Cos2 test curve on Cartesian x ∈ [0, 2π]                             */
/* -------------------------------------------------------------------------- */
void curve_sin_cos2(double t01, double *x, double *y) {
    double xv = t_to_theta(t01);       /* x in [0, 2π] */
    *x = xv;
    *y = sin(xv) + 0.3 * cos(2.0 * xv);
}

/* -------------------------------------------------------------------------- */
/* 2) Paul Bourke's Folium (polar):                                           */
/*    r = 3 cos(t) sin(t) / (cos^3(t) + sin^3(t)),  t ∈ (-π, π)               */
/*    We clamp extreme r to keep it bounded for sampling.                      */
/* -------------------------------------------------------------------------- */
void curve_folium_bourke(double t01, double *x, double *y) {
    const double eps_t = 1e-6; /* avoid hitting exact singularities */
    /* map t01 ∈ [0,1] to θ ∈ (-π, π), while staying eps away from boundaries */
    double th = -M_PI + (2.0 * M_PI) * (eps_t + (1.0 - 2.0 * eps_t) * t01);

    double c = cos(th), s = sin(th);
    double denom = c*c*c + s*s*s;

    if (fabs(denom) < 1e-9) {
        /* nudge θ a hair to avoid division by ~0 near the cusp */
        th += (denom >= 0.0 ? 1e-4 : -1e-4);
        c = cos(th); s = sin(th);
        denom = c*c*c + s*s*s;
    }

    double r = (3.0 * c * s) / denom;

    /* clamp extreme values so the sampler doesn’t explode */
    const double RMAX = 20.0;
    if (r >  RMAX) r =  RMAX;
    if (r < -RMAX) r = -RMAX;

    *x = r * c;
    *y = r * s;
}

/* -------------------------------------------------------------------------- */
/* 3) Circle: x = R cos θ, y = R sin θ                                        */
/* -------------------------------------------------------------------------- */
void curve_circle(double t01, double *x, double *y) {
    const double R = 1.0;
    double th = t_to_theta(t01);
    *x = R * cos(th);
    *y = R * sin(th);
}

/* -------------------------------------------------------------------------- */
/* 4) Ellipse: x = a cos θ, y = b sin θ                                       */
/* -------------------------------------------------------------------------- */
void curve_ellipse(double t01, double *x, double *y) {
    const double a = 3.0, b = 1.0;
    double th = t_to_theta(t01);
    *x = a * cos(th);
    *y = b * sin(th);
}

/* -------------------------------------------------------------------------- */
/* 5) Lissajous: x = A sin(a θ + δ), y = B sin(b θ)                           */
/* -------------------------------------------------------------------------- */
void curve_lissajous(double t01, double *x, double *y) {
    const double A = 1.5, B = 1.5;
    const int a = 3, b = 2;
    const double delta = M_PI / 3.0;
    double th = t_to_theta(t01);
    *x = A * sin(a * th + delta);
    *y = B * sin(b * th);
}

/* -------------------------------------------------------------------------- */
/* 6) Archimedean spiral: r = a + b θ, θ ∈ [0, 4π]                            */
/* -------------------------------------------------------------------------- */
void curve_archimedean_spiral(double t01, double *x, double *y) {
    const double a = 0.0, b = 0.15;
    double th = 4.0 * M_PI * t01;  /* more turns */
    double r = a + b * th;
    *x = r * cos(th);
    *y = r * sin(th);
}

/* -------------------------------------------------------------------------- */
/* 7) Logarithmic spiral: r = a e^{b θ}, θ ∈ [0, 4π]                          */
/* -------------------------------------------------------------------------- */
void curve_log_spiral(double t01, double *x, double *y) {
    const double a = 0.1, b = 0.12;
    double th = 4.0 * M_PI * t01;
    double r = a * exp(b * th);
    *x = r * cos(th);
    *y = r * sin(th);
}

/* -------------------------------------------------------------------------- */
/* 8) Epitrochoid:                                                             */
/*    x = (R+r)cosθ - d cos((R+r)/r θ)                                        */
/*    y = (R+r)sinθ - d sin((R+r)/r θ)                                        */
/* -------------------------------------------------------------------------- */
void curve_epitrochoid(double t01, double *x, double *y) {
    const double R = 3.0, r = 1.0, d = 5.0;
    double th = t_to_theta(t01);
    double k = (R + r) / r;
    *x = (R + r) * cos(th) - d * cos(k * th);
    *y = (R + r) * sin(th) - d * sin(k * th);
}

/* -------------------------------------------------------------------------- */
/* 9) Rose curve: r = cos(k θ), θ ∈ [0, 2π]                                   */
/*    k integer => k or 2k petals                                             */
/* -------------------------------------------------------------------------- */
void curve_rose(double t01, double *x, double *y) {
    const int k = 5;
    double th = t_to_theta(t01);
    double r = cos(k * th);
    *x = r * cos(th);
    *y = r * sin(th);
}

/* -------------------------------------------------------------------------- */
/* 10) Lemniscate of Bernoulli (rational param)                                */
/*     x = a√2 cos t / (sin^2 t + 1)                                          */
/*     y = a√2 cos t sin t / (sin^2 t + 1)                                    */
/* -------------------------------------------------------------------------- */
void curve_lemniscate_bernoulli(double t01, double *x, double *y) {
    const double a = 1.0;
    double t = t_to_theta(t01);
    double s = sin(t), c = cos(t);
    double denom = s*s + 1.0;
    double factor = a * M_SQRT2 / denom;
    *x = factor * c;
    *y = factor * c * s;
}

/* -------------------------------------------------------------------------- */
/* 11) Superellipse (Lamé): |x/a|^n + |y/b|^n = 1, here n=4                   */
/* -------------------------------------------------------------------------- */
void curve_superellipse(double t01, double *x, double *y) {
    const double a = 1.5, b = 1.0, n = 4.0;
    double th = t_to_theta(t01);
    double ct = cos(th), st = sin(th);
    double sign_c = (ct >= 0.0) ? 1.0 : -1.0;
    double sign_s = (st >= 0.0) ? 1.0 : -1.0;
    double p = 2.0 / n; /* exponent for param form */
    *x = a * sign_c * pow(fabs(ct), p);
    *y = b * sign_s * pow(fabs(st), p);
}

/* -------------------------------------------------------------------------- */
/* 12) Cardioid: r = 1 - cos θ                                                */
/* -------------------------------------------------------------------------- */
void curve_cardioid(double t01, double *x, double *y) {
    double th = t_to_theta(t01);
    double r = 1.0 - cos(th);
    *x = r * cos(th);
    *y = r * sin(th);
}

const CurveEntry CURVES[] = {
    { "sin_cos2", "y = sin(x) + 0.3 cos(2x), x in [0, 2π]",          curve_sin_cos2 },
    { "folium",   "Paul Bourke folium: r=3cos t sin t / (cos^3 t + sin^3 t)", curve_folium_bourke },
    { "circle",   "x=a cos t, y=a sin t",                             curve_circle },
    { "ellipse",  "x=a cos t, y=b sin t",                             curve_ellipse },
    { "lissajous","x=A sin(a t + δ), y=B sin(b t)",                   curve_lissajous },
    { "arch",     "Archimedean spiral",                               curve_archimedean_spiral },
    { "logspi",   "Logarithmic spiral",                                curve_log_spiral },
    { "epi",      "Epitrochoid / epicycloid-like",                     curve_epitrochoid },
    { "rose",     "Rose r=cos(k t)",                                   curve_rose },
    { "lemni",    "Lemniscate of Bernoulli (rational)",               curve_lemniscate_bernoulli },
    { "super",    "Superellipse (Lamé)",                               curve_superellipse },
    { "cardioid", "Cardioid r=1-cos t",                                curve_cardioid },
};
const size_t NUM_CURVES = sizeof(CURVES)/sizeof(CURVES[0]);
