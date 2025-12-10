#include <stdlib.h>
#include <math.h>
#include "config.h"
#include "utils.h"
#include "nurbs.h"

int count_ones(const unsigned char *mask, int Kc){ int c=0; for(int i=0;i<Kc;i++) if(mask[i]) c++; return c; }

void enforce_mask_budget(Individual *ind, int m_max){
    int m = count_ones(ind->mask, ind->Kc);
    if (m==0 && ind->Kc>0){ ind->mask[rand()%ind->Kc]=1; m=1; }
    if (m<=m_max) return;
    int over = m - m_max;
    while (over>0){
        int j = rand()%ind->Kc;
        if (ind->mask[j]){ ind->mask[j]=0; --over; }
    }
}

void decode_knot_vector(const RunCtx *ctx, const Individual *ind,
                        tsReal **out_knots, size_t *out_n_knots, int *out_m, int *out_P)
{
    int m=0; for (int i=0;i<ind->Kc;i++) if(ind->mask[i]) m++;
    int P = m + DEGREE + 1;
    size_t n_knots = (size_t)(P + DEGREE + 1);
    tsReal *U = (tsReal*)malloc(n_knots*sizeof(tsReal));
    for (int i=0;i<=DEGREE;i++) U[i]=0.0f;
    int w=0; for (int i=0;i<ind->Kc;i++) if(ind->mask[i]) U[DEGREE+1+w++] = (tsReal)ctx->cand[i];
    for (int i=0;i<=DEGREE;i++) U[n_knots-1-i]=1.0f;
    *out_knots=U; *out_n_knots=n_knots; if(out_m)*out_m=m; if(out_P)*out_P=P;
}

double knot_structure_penalty_1d(const tsReal *U, size_t nU){
    int start=DEGREE, end=(int)nU-DEGREE-1;
    if (end-start<=1) return 0.0;
    int m = end-start-1; if (m<=0) return 0.0;

    double mean=0.0, pks=0.0;
    for (int i=start+1;i<end;i++){
        double du=(double)U[i]-(double)U[i-1]; if (du<1e-12) du=1e-12; mean+=du;
    }
    int cnt = (end-(start+1)); mean = (cnt>0)?(mean/cnt):0.0;

    for (int i=start+1;i<end;i++){
        double du=(double)U[i]-(double)U[i-1]; if (du<1e-12) du=1e-12;
        double dv=du-mean; pks += (1.0/(du*du)) + dv*dv;
    }
    pks += log((double)m + 1.0);
    return pks;
}
