#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include "config.h"
#include "utils.h"
#include "nurbs.h"
#include "io.h"
#include "tinyspline.h"

void save_results(const RunCtx *ctx, const Individual *best, const DataPoints *data, const char *filename)
{
    FILE *fp=fopen(filename,"w"); if(!fp){ puts("error: cannot open output file"); return; }

    fprintf(fp,"# control points (x y w)\n");
    for (int i=0;i<best->P_active;i++){
        double x=best->ctrl[3*i+0], y=best->ctrl[3*i+1], w=clampd(best->ctrl[3*i+2], W_MIN, W_MAX);
        fprintf(fp,"%.6f %.6f %.6f\n", x,y,w);
    }
    fprintf(fp,"\n\n# data points\n");
    for (int i=0;i<data->n_points;i++) fprintf(fp,"%.6f %.6f\n", data->x[i], data->y[i]);

    fprintf(fp,"\n\n# fitted curve\n");
    tsReal *knots=NULL; size_t n_knots=0; int m=0,P=0;
    decode_knot_vector(ctx, best, &knots, &n_knots, &m, &P);
    tsBSpline spline; tsStatus status;
    if (ts_bspline_new((size_t)P, DIMENSION, DEGREE, TS_CLAMPED, &spline, &status)==TS_SUCCESS){
        ts_bspline_set_knots(&spline, knots, &status); free(knots);
        size_t n_ctrlp=(size_t)P*DIMENSION; tsReal *ctrlp=(tsReal*)malloc(n_ctrlp*sizeof(tsReal));
        for (int i=0;i<P;i++){ double x=best->ctrl[3*i+0], y=best->ctrl[3*i+1], w=clampd(best->ctrl[3*i+2], W_MIN, W_MAX);
            ctrlp[DIMENSION*i+0]=(tsReal)(x*w); ctrlp[DIMENSION*i+1]=(tsReal)(y*w); ctrlp[DIMENSION*i+2]=(tsReal)w;
        }
        ts_bspline_set_control_points(&spline, ctrlp, &status); free(ctrlp);
        int n_eval=400;
        for (int i=0;i<n_eval;i++){
            double t=(double)i/(n_eval-1); tsDeBoorNet net=ts_deboornet_init();
            if (ts_bspline_eval(&spline,(tsReal)t,&net,&status)==TS_SUCCESS){
                tsReal *res=NULL; if (ts_deboornet_result(&net,&res,&status)==TS_SUCCESS && res){
                    double W=(double)res[2];
                    if (fabs(W)<1e-12)
                        W=1e-12;
                    double xr=(double)res[0]/W, yr=(double)res[1]/W; fprintf(fp,"%.6f %.6f\n", xr,yr);
                }
                if (res) free(res);
            }
            ts_deboornet_free(&net);
        }
        ts_bspline_free(&spline);
    } else free(knots);

    fprintf(fp,"\n\n# active interior knots\n");
    for (int i=0;i<best->Kc;i++) if (best->mask[i]) fprintf(fp,"%.6f\n", ctx->cand[i]);
    fclose(fp);
}


static inline void acc(double x, double y,double *xmin, double *xmax, double *ymin, double *ymax, int *any)
{
    if (!*any) {
        *xmin = *xmax = x;
        *ymin = *ymax = y;
        *any = 1;
        return;
    }
    if (x < *xmin)
        *xmin = x;
    if (x > *xmax)
        *xmax = x;
    if (y < *ymin)
        *ymin = y;
    if (y > *ymax)
        *ymax = y;
}

void compute_plot_bounds(const RunCtx *ctx, const Individual *best, const DataPoints *data,
                         int n_eval, double pad_frac, double *xmin, double *xmax, double *ymin, double *ymax)
{
    int any = 0;

    // 1) control points (plotting uses Euclidean x,y; ignore w)
    for (int i = 0; i < best->P_active; ++i) {
        double x = best->ctrl[3*i+0];
        double y = best->ctrl[3*i+1];
        acc(x, y, xmin, xmax, ymin, ymax, &any);
    }

    // 2) raw data
    for (int i = 0; i < data->n_points; ++i)
        acc(data->x[i], data->y[i], xmin, xmax, ymin, ymax, &any);

    // 3) fitted curve samples (rebuild spline from best)
    tsReal *U = NULL; size_t nU = 0; int m = 0, P = 0;
    decode_knot_vector(ctx, best, &U, &nU, &m, &P);

    tsBSpline sp; tsStatus st;
    if (ts_bspline_new((size_t)P, /*dim=*/3, /*deg=*/3, TS_CLAMPED, &sp, &st) == TS_SUCCESS) {
        ts_bspline_set_knots(&sp, U, &st);
        free(U);

        size_t n_ctrlp = (size_t)P * 3;
        tsReal *cp = (tsReal*)malloc(n_ctrlp * sizeof(tsReal));
        if (cp) {
            for (int i = 0; i < P; ++i) {
                double x = best->ctrl[3*i+0];
                double y = best->ctrl[3*i+1];
                double w = clampd(best->ctrl[3*i+2], W_MIN, W_MAX);
                cp[3*i+0] = (tsReal)(x*w);
                cp[3*i+1] = (tsReal)(y*w);
                cp[3*i+2] = (tsReal)(w);
            }
            ts_bspline_set_control_points(&sp, cp, &st);
            free(cp);

            if (n_eval < 2) n_eval = 2;
            for (int i = 0; i < n_eval; ++i) {
                double t = (double)i / (double)(n_eval - 1);
                tsDeBoorNet net = ts_deboornet_init();
                if (ts_bspline_eval(&sp, (tsReal)t, &net, &st) == TS_SUCCESS) {
                    tsReal *res = NULL;
                    if (ts_deboornet_result(&net, &res, &st) == TS_SUCCESS && res) {
                        double W = (double)res[2]; if (fabs(W) < 1e-12) W = 1e-12;
                        double xr = (double)res[0] / W;
                        double yr = (double)res[1] / W;
                        acc(xr, yr, xmin, xmax, ymin, ymax, &any);
                    }
                    if (res) free(res);
                }
                ts_deboornet_free(&net);
            }
        }
        ts_bspline_free(&sp);
    } else {
        free(U);
    }

    // Pad and square
    double dx = fmax(1e-12, *xmax - *xmin);
    double dy = fmax(1e-12, *ymax - *ymin);
    *xmin -= pad_frac * dx; *xmax += pad_frac * dx;
    *ymin -= pad_frac * dy; *ymax += pad_frac * dy;

    double cx = 0.5*(*xmin + *xmax), cy = 0.5*(*ymin + *ymax);
    double half = 0.5 * fmax(*xmax - *xmin, *ymax - *ymin);
    *xmin = cx - half; *xmax = cx + half;
    *ymin = cy - half; *ymax = cy + half;
}

void plot_results(const char *datafile, const char *pngfile){
    char cmd[1024];
    snprintf(cmd,sizeof(cmd),
      "gnuplot -persist -e \""
      "set terminal pngcairo size 1200,800 enhanced font 'Arial,12'; "
      "set output '%s'; set grid; set xlabel 'X'; set ylabel 'Y'; "
      "set title 'NURBS Curve Fitting - HGA (parsimony)'; "
      "plot '%s' index 0 title 'Control Points' with points pt 7 ps 2 lc rgb 'red', "
      "'' index 1 title 'Data Points' with points pt 6 ps 1.2 lc rgb 'blue', "
      "'' index 2 title 'Fitted Curve' with lines lw 2 lc rgb 'green'\"",
      pngfile, datafile);
    int ret=system(cmd);
    if (ret==0) printf("Plot saved to %s\n", pngfile);
    else printf("Warning: gnuplot failed (is it installed?)\n");
}


void plot_results_equal(double xmin, double xmax,
                        double ymin, double ymax,
                        const char *datfile, const char *pngfile)
{
    FILE *gp = popen("gnuplot -persist", "w");
    if (!gp) { fprintf(stderr, "gnuplot not found\n"); return; }

    fprintf(gp,
        "set terminal pngcairo size 1200,1200 enhanced font 'Arial,12'\n"
        "set output '%s'\n"
        "set grid\n"
        "set xlabel 'X'\n"
        "set ylabel 'Y'\n"
        "set title 'NURBS Curve Fitting - HGA'\n"
        "set size ratio -1\n"
        "set xrange [%.*g:%.*g]\n"
        "set yrange [%.*g:%.*g]\n"
        "plot '%s' index 0 using 1:2 title 'Control Points' with points pt 7 ps 2 lc rgb 'red',\\\n"
        "     ''   index 1 using 1:2 title 'Data Points'    with points pt 6 ps 1.2 lc rgb 'blue',\\\n"
        "     ''   index 2 using 1:2 title 'Fitted Curve'   with lines  lw 2 lc rgb 'green'\n",
        pngfile,
        16, xmin, 16, xmax,
        16, ymin, 16, ymax,
        datfile
    );

    fflush(gp);
    pclose(gp);
}
