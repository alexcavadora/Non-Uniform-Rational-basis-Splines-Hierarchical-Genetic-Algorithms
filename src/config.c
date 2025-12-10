#include "config.h"
#include <stdio.h>
#include <stdlib.h>
#include <string.h>
#include <time.h>

/* helpers */
static int env_get_int(const char *name, int fallback) {
    const char *s = getenv(name);
    if (!s || !*s) return fallback;
    char *end = NULL;
    long v = strtol(s, &end, 10);
    return (end && *end == '\0') ? (int)v : fallback;
}
static double env_get_double(const char *name, double fallback) {
    const char *s = getenv(name);
    if (!s || !*s) return fallback;
    char *end = NULL;
    double v = strtod(s, &end);
    return (end && *end == '\0') ? v : fallback;
}
static const char* env_get_str(const char *name, const char *fallback) {
    const char *s = getenv(name);
    return (s && *s) ? s : fallback;
}

/* defaults from compile-time macros */
void config_defaults(HGAConfig *cfg) {
    if (!cfg) return;
    cfg->n_points = N_POINTS;
    cfg->noise    = NOISE_LEVEL;
    cfg->curve_name = "sin_cos2";

    cfg->pop_size   = POPULATION_SIZE;
    cfg->generations= GENERATIONS;
    cfg->elite_size = ELITE_SIZE;
    cfg->pcross     = PCROSS;
    cfg->pmut_bits  = PMUT_BITS;
    cfg->pmut_real  = PMUT_REAL;
    cfg->sbx_eta    = SBX_ETA;

    cfg->mut_dx = MUT_DELTA_X;
    cfg->mut_dy = MUT_DELTA_Y;
    cfg->mut_dw = MUT_DELTA_W;
    cfg->w_min  = W_MIN;
    cfg->w_max  = W_MAX;

    cfg->thin_every_k      = THIN_EVERY_K;
    cfg->knots_per_samples = KNOTS_PER_SAMPLES;

    cfg->degree   = DEGREE;
    cfg->dimension= DIMENSION;

    cfg->seed = 0; /* 0 => seed by time() later */
}

void config_from_env(HGAConfig *cfg) {
    if (!cfg) return;
    cfg->n_points = env_get_int("HGA_POINTS", cfg->n_points);
    cfg->noise    = env_get_double("HGA_NOISE", cfg->noise);
    cfg->curve_name = env_get_str("HGA_CURVE", cfg->curve_name);

    cfg->pop_size   = env_get_int("HGA_POP", cfg->pop_size);
    cfg->generations= env_get_int("HGA_GEN", cfg->generations);
    cfg->elite_size = env_get_int("HGA_ELITE", cfg->elite_size);
    cfg->pcross     = env_get_double("HGA_PCROSS", cfg->pcross);
    cfg->pmut_bits  = env_get_double("HGA_PMUT_BITS", cfg->pmut_bits);
    cfg->pmut_real  = env_get_double("HGA_PMUT_REAL", cfg->pmut_real);
    cfg->sbx_eta    = env_get_double("HGA_SBX_ETA", cfg->sbx_eta);

    cfg->mut_dx = env_get_double("HGA_MUT_DX", cfg->mut_dx);
    cfg->mut_dy = env_get_double("HGA_MUT_DY", cfg->mut_dy);
    cfg->mut_dw = env_get_double("HGA_MUT_DW", cfg->mut_dw);
    cfg->w_min  = env_get_double("HGA_W_MIN", cfg->w_min);
    cfg->w_max  = env_get_double("HGA_W_MAX", cfg->w_max);

    cfg->thin_every_k      = env_get_int("HGA_THIN_EVERY_K", cfg->thin_every_k);
    cfg->knots_per_samples = env_get_int("HGA_KNOTS_PER_SAMPLES", cfg->knots_per_samples);

    unsigned int maybe_seed = (unsigned int)env_get_int("HGA_SEED", (int)cfg->seed);
    cfg->seed = maybe_seed;
}

void config_apply_cli(HGAConfig *cfg, int argc, char **argv) {
    if (!cfg) return;
    for (int i = 1; i < argc; ++i) {
        const char *a = argv[i];
        if (!strcmp(a, "--curve") && i+1 < argc)       { cfg->curve_name = argv[++i]; }
        else if (!strcmp(a, "--points") && i+1 < argc) { cfg->n_points = atoi(argv[++i]); }
        else if (!strcmp(a, "--noise") && i+1 < argc)  { cfg->noise = atof(argv[++i]); }
        else if (!strcmp(a, "--pop") && i+1 < argc)    { cfg->pop_size = atoi(argv[++i]); }
        else if (!strcmp(a, "--gens") && i+1 < argc)   { cfg->generations = atoi(argv[++i]); }
        else if (!strcmp(a, "--elite") && i+1 < argc)  { cfg->elite_size = atoi(argv[++i]); }
        else if (!strcmp(a, "--pcross") && i+1 < argc) { cfg->pcross = atof(argv[++i]); }
        else if (!strcmp(a, "--pmutb") && i+1 < argc)  { cfg->pmut_bits = atof(argv[++i]); }
        else if (!strcmp(a, "--pmutr") && i+1 < argc)  { cfg->pmut_real = atof(argv[++i]); }
        else if (!strcmp(a, "--eta") && i+1 < argc)    { cfg->sbx_eta = atof(argv[++i]); }
        else if (!strcmp(a, "--thin") && i+1 < argc)   { cfg->thin_every_k = atoi(argv[++i]); }
        else if (!strcmp(a, "--kps") && i+1 < argc)    { cfg->knots_per_samples = atoi(argv[++i]); }
        else if (!strcmp(a, "--seed") && i+1 < argc)   { cfg->seed = (unsigned int)strtoul(argv[++i], NULL, 10); }
        /* silently ignore unknown flags to keep main.c simple */
    }
}

void config_print(const HGAConfig *cfg) {
    if (!cfg) return;
    printf("[config] curve=%s points=%d noise=%.4f | pop=%d gens=%d elite=%d\n",
           cfg->curve_name, cfg->n_points, cfg->noise,
           cfg->pop_size, cfg->generations, cfg->elite_size);
    printf("[config] pcross=%.3f pmut_bits=%.3f pmut_real=%.3f eta=%.1f | thin_k=%d kps=%d\n",
           cfg->pcross, cfg->pmut_bits, cfg->pmut_real, cfg->sbx_eta,
           cfg->thin_every_k, cfg->knots_per_samples);
    printf("[config] mut_dx=%.3f mut_dy=%.3f mut_dw=%.3f | w_min=%.2f w_max=%.2f | seed=%u\n",
           cfg->mut_dx, cfg->mut_dy, cfg->mut_dw, cfg->w_min, cfg->w_max, cfg->seed);
}
