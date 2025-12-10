#pragma once
// spline
#define DEGREE 3
#define DIMENSION 3

// data & candidates
#define N_POINTS        100
#define NOISE_LEVEL     0.10
#define THIN_EVERY_K    3
#define MAX_INTERIOR_CAND 128
#define MAX_CONTROL_POINTS (MAX_INTERIOR_CAND + DEGREE + 1)

// GA
#define POPULATION_SIZE 200
#define GENERATIONS     10000
#define ELITE_SIZE      4
#define PCROSS          0.7
#define PMUT_BITS       0.03
#define PMUT_REAL       0.15
#define SBX_ETA         10.0
#define MUT_DELTA_X     0.08
#define MUT_DELTA_Y     0.08
#define MUT_DELTA_W     0.15
#define W_MIN           0.1
#define W_MAX           10.0

// parsimony
#define FIT_W1_AIC      1.0
#define FIT_W2_PKS      0.35
#define AIC_EPS         1e-12
#define KNOTS_PER_SAMPLES 3
#define BETA_SSD        0.01


typedef struct {
    /* core data gen */
    int    n_points;         /* default: N_POINTS */
    double noise;            /* default: NOISE_LEVEL */
    const char *curve_name;  /* default: "sin_cos2" */

    /* GA core */
    int    pop_size;         /* default: POPULATION_SIZE */
    int    generations;      /* default: GENERATIONS */
    int    elite_size;       /* default: ELITE_SIZE */
    double pcross;           /* default: PCROSS */
    double pmut_bits;        /* default: PMUT_BITS */
    double pmut_real;        /* default: PMUT_REAL */
    double sbx_eta;          /* default: SBX_ETA */

    /* mutation deltas & NURBS weights */
    double mut_dx;
    double mut_dy;
    double mut_dw;
    double w_min;
    double w_max;

    /* candidates / parsimony */
    int    thin_every_k;       /* default: THIN_EVERY_K */
    int    knots_per_samples;  /* default: KNOTS_PER_SAMPLES */

    /* spline structure (from macros) */
    int degree;              /* default: DEGREE */
    int dimension;           /* default: DIMENSION */

    /* RNG */
    unsigned int seed;       /* 0 => seed from time(NULL) */
} HGAConfig;

/* Fill from your compile-time macros */
void config_defaults(HGAConfig *cfg);

/* Optional overrides from environment variables:
 * HGA_POINTS, HGA_NOISE, HGA_POP, HGA_GEN, HGA_ELITE, HGA_PCROSS,
 * HGA_PMUT_BITS, HGA_PMUT_REAL, HGA_SBX_ETA,
 * HGA_MUT_DX, HGA_MUT_DY, HGA_MUT_DW, HGA_W_MIN, HGA_W_MAX,
 * HGA_THIN_EVERY_K, HGA_KNOTS_PER_SAMPLES, HGA_SEED, HGA_CURVE
 */

void config_from_env(HGAConfig *cfg);

/* Tiny CLI parser (non-intrusive). Supports flags like:
 *   --curve folium --points 400 --noise 0.01 --gens 5000 --seed 123
 * Unknown args are ignored.
 */
void config_apply_cli(HGAConfig *cfg, int argc, char **argv);

/* Print effective config (for logs) */
void config_print(const HGAConfig *cfg);
