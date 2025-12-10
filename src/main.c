// src/main.c
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

#include "config.h"
#include "curves.h"
#include "data.h"
#include "ga.h"
#include "io.h"
#include "utils.h"

static void usage(const char *p) {
    fprintf(stderr,
        "Usage: %s [--curve NAME] [--points N] [--noise R] [--gens N] [--pop N]\n"
        "       %s --list-curves | --help\n", p, p);
}
static void list_curves(void) {
    puts("Available curves:");
    for (size_t i = 0; i < NUM_CURVES; ++i)
        printf("  %-12s %s\n", CURVES[i].name, CURVES[i].desc);
}
static Param2D pick_curve(const char *name) {
    if (!name) return curve_sin_cos2;
    for (size_t i = 0; i < NUM_CURVES; ++i)
        if (strcmp(CURVES[i].name, name)==0) return CURVES[i].fn;
    fprintf(stderr, "Unknown curve '%s', using sin_cos2\n", name);
    return curve_sin_cos2;
}

int main(int argc, char **argv)
{
    const char *curve_name = "sin_cos2";
    int npoints = N_POINTS;
    double noise = NOISE_LEVEL;
    int gens = GENERATIONS;
    int pop  = POPULATION_SIZE;

    for (int i = 1; i < argc; ++i) {
        if (!strcmp(argv[i],"--help") || !strcmp(argv[i],"-h")) { usage(argv[0]); return 0; }
        else if (!strcmp(argv[i],"--list-curves")) { list_curves(); return 0; }
        else if (!strcmp(argv[i],"--curve") && i+1<argc)   curve_name = argv[++i];
        else if (!strcmp(argv[i],"--points")&& i+1<argc)   npoints = atoi(argv[++i]);
        else if (!strcmp(argv[i],"--noise") && i+1<argc)   noise   = atof(argv[++i]);
        else if (!strcmp(argv[i],"--gens")  && i+1<argc)   gens    = atoi(argv[++i]);
        else if (!strcmp(argv[i],"--pop")   && i+1<argc)   pop     = atoi(argv[++i]);
        else { fprintf(stderr, "Bad option: %s\n", argv[i]); usage(argv[0]); return 1; }
    }

    printf("HGA NURBS | curve=%s points=%d noise=%.4f gens=%d pop=%d\n",
           curve_name, npoints, noise, gens, pop);

    Param2D f = pick_curve(curve_name);
    DataPoints *data = generate_parametric_data(npoints, noise, f);

    ensure_dir("results");
    char cname[128]; sanitize_filename(curve_name, cname, sizeof(cname));
    char basedir[256]; snprintf(basedir, sizeof(basedir), "results/%s", cname);
    ensure_dir(basedir);
    char gendir[256]; snprintf(gendir, sizeof(gendir), "%s/generations", basedir);
    ensure_dir(gendir);

    /* optional: let GA know snapshot base and interval (requires tiny hook in ga.c/ga.h) */
    /* ga_configure_snapshots(const char* base_dir, int interval, int gens_override, int pop_override); */
    ga_configure_snapshots(basedir, 100, gens, pop);

    Individual best = run_hga_curve(data);

    /* final save using io.c */
    RunCtx ctx;
    ctx.params = compute_parameters(data);
    ctx.cand   = (double*)malloc(MAX_INTERIOR_CAND*sizeof(double));
    ctx.Kc     = build_interior_candidates(ctx.params, data->n_points, ctx.cand, MAX_INTERIOR_CAND);

    ctx.x_min = ctx.x_max = data->x[0];
    ctx.y_min = ctx.y_max = data->y[0];
    for (int i = 1; i < data->n_points; ++i) {
        if (data->x[i] < ctx.x_min) ctx.x_min = data->x[i];
        if (data->x[i] > ctx.x_max) ctx.x_max = data->x[i];
        if (data->y[i] < ctx.y_min) ctx.y_min = data->y[i];
        if (data->y[i] > ctx.y_max) ctx.y_max = data->y[i];
    }
    ctx.dx_span = (ctx.x_max - ctx.x_min);
    ctx.dy_span = (ctx.y_max - ctx.y_min);

    char out_dat[512], out_png[512];
    snprintf(out_dat, sizeof(out_dat), "%s/%s_results.dat", basedir, cname);
    snprintf(out_png, sizeof(out_png), "%s/%s_results.png", basedir, cname);
    save_results(&ctx, &best, data, out_dat);
    plot_results(out_dat, out_png);
    printf("Final: %s\nFinal: %s\n", out_dat, out_png);

    free(best.mask); free(best.ctrl);
    free(ctx.params); free(ctx.cand);
    free_data_points(data);
    return 0;
}
