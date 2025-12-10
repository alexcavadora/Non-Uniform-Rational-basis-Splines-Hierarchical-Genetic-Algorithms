#include <math.h>
#include "config.h"   // for W_MIN, W_MAX (and maybe constants)
#include "utils.h"    // for clampd(...)
#include "fitness.h"  // your eval_fitness prototype
#include "nurbs.h"    // for RunCtx/Individual (if those structs are declared here)
#include "tinyspline.h"


double eval_fitness(const RunCtx *ctx, const DataPoints *data, Individual *ind){
    enforce_mask_budget(ind, ctx->m_max);

    tsReal *knots=NULL; size_t n_knots=0; int m=0,P=0;
    decode_knot_vector(ctx, ind, &knots, &n_knots, &m, &P);

    tsBSpline spline; tsStatus status;
    if (ts_bspline_new((size_t)P, DIMENSION, DEGREE, TS_CLAMPED, &spline, &status) != TS_SUCCESS) {
        free(knots);
        return -1e300;
    }
    if (ts_bspline_set_knots(&spline, knots, &status) != TS_SUCCESS){
        free(knots);
        ts_bspline_free(&spline);
        return -1e300;
    }
    free(knots);

    size_t n_ctrlp=(size_t)P*DIMENSION;
    tsReal *ctrlp=(tsReal*)malloc(n_ctrlp*sizeof(tsReal));
    if(!ctrlp){ ts_bspline_free(&spline); return -1e300; }
    for (int i=0;i<P;i++){
        double x=ind->ctrl[3*i+0], y=ind->ctrl[3*i+1], wv=clampd(ind->ctrl[3*i+2], W_MIN, W_MAX);
        ctrlp[DIMENSION*i+0]=(tsReal)(x*wv);
        ctrlp[DIMENSION*i+1]=(tsReal)(y*wv);
        ctrlp[DIMENSION*i+2]=(tsReal)(wv);
    }
    if (ts_bspline_set_control_points(&spline, ctrlp, &status) != TS_SUCCESS){
        free(ctrlp); ts_bspline_free(&spline); return -1e300;
    }
    free(ctrlp);

    double RSS=0.0;
    for (int i=0;i<data->n_points;i++){
        tsDeBoorNet net=ts_deboornet_init();
        if (ts_bspline_eval(&spline, (tsReal)ctx->params[i], &net, &status) != TS_SUCCESS){
            ts_deboornet_free(&net); ts_bspline_free(&spline); return -1e300;
        }
        tsReal *res=NULL; if (ts_deboornet_result(&net, &res, &status)==TS_SUCCESS && res){
            double W=(double)res[2];
            if (fabs(W)<1e-12) W=1e-12;
            double xr=(double)res[0]/W, yr=(double)res[1]/W;
            double dx=xr-data->x[i], dy=yr-data->y[i];
            RSS += dx*dx + dy*dy;
        }
        if (res) free(res);
        ts_deboornet_free(&net);
    }

    double SSD=0.0;
    for (int i=1;i<data->n_points-1;i++){
        tsDeBoorNet n0=ts_deboornet_init(), n1=ts_deboornet_init(), n2=ts_deboornet_init();
        tsReal *r0=NULL,*r1=NULL,*r2=NULL; tsStatus st;
        ts_bspline_eval(&spline,(tsReal)ctx->params[i-1],&n0,&st);
        ts_bspline_eval(&spline,(tsReal)ctx->params[i],  &n1,&st);
        ts_bspline_eval(&spline,(tsReal)ctx->params[i+1],&n2,&st);
        ts_deboornet_result(&n0,&r0,&st); ts_deboornet_result(&n1,&r1,&st); ts_deboornet_result(&n2,&r2,&st);
        if (r0 && r1 && r2){
            double W0=r0[2], W1=r1[2], W2=r2[2];
            if (fabs(W0)<1e-12) W0=1e-12;
            if (fabs(W1)<1e-12) W1=1e-12;
            if (fabs(W2)<1e-12) W2=1e-12;
            double x0=r0[0]/W0, y0=r0[1]/W0, x1=r1[0]/W1, y1=r1[1]/W1, x2=r2[0]/W2, y2=r2[1]/W2;
            double sx=x2-2*x1+x0, sy=y2-2*y1+y0; SSD += sx*sx + sy*sy;
        }
        if (r0) free(r0);
        if (r1) free(r1);
        if (r2) free(r2);
        ts_deboornet_free(&n0); ts_deboornet_free(&n1); ts_deboornet_free(&n2);
    }

    tsReal *Utmp=NULL; size_t nU=0; int m2=0,P2=0;
    decode_knot_vector(ctx, ind, &Utmp, &nU, &m2, &P2);
    double PKS = knot_structure_penalty_1d(Utmp, nU);
    free(Utmp);

    ts_bspline_free(&spline);

    int n_obs = 2*data->n_points;
    int p = 3*P + m;
    double sigma2 = RSS / (double)(n_obs>0?n_obs:1);
    double AIC = (double)n_obs*log(sigma2 + AIC_EPS) + 2.0*(double)p;

    ind->m_active=m; ind->P_active=P;
    double score = FIT_W1_AIC*AIC + FIT_W2_PKS*PKS + BETA_SSD*SSD;
    return -score;
}
