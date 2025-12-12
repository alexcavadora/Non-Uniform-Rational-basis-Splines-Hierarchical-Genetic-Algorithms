#include <stdlib.h>
#include <string.h>
#include <stdio.h>
#include <math.h>
#include "config.h"
#include "utils.h"
#include "data.h"
#include "nurbs.h"
#include "fitness.h"
#include "ga.h"

#include "io.h"
static char  g_snap_base[512] = {0};
static int   g_snap_every = 0;
static int   g_gens_override = 0;
static int   g_pop_override  = 0;

void ga_configure_snapshots(const char *base_dir, int interval, int gens_override, int pop_override) {
    if (base_dir) { strncpy(g_snap_base, base_dir, sizeof(g_snap_base)-1); g_snap_base[sizeof(g_snap_base)-1]=0; }
    g_snap_every   = interval;
    g_gens_override = gens_override;
    g_pop_override  = pop_override;
}

static void sigma_scale(const Population *pop, double *scaled){
    double mean=0.0, std=0.0;
    for (int i=0;i<pop->size;i++) mean += pop->ind[i].fitness;
    mean /= (pop->size>0?pop->size:1);
    for (int i=0;i<pop->size;i++){ double d=pop->ind[i].fitness-mean; std += d*d; }
    std = sqrt(std / (pop->size>1?(pop->size-1):1));
    double c=2.0;
    for (int i=0;i<pop->size;i++){
        double val = pop->ind[i].fitness - (mean - c*std);
        scaled[i] = val>0.0?val:0.0;
    }
}

static int roulette_select(const Population *pop, const double *scaled){
    double sum=0.0; for (int i=0;i<pop->size;i++) sum += scaled[i];
    if (sum<=0.0) return rand()%pop->size;
    double r=rand_range(0.0,sum), acc=0.0;
    for (int i=0;i<pop->size;i++){ acc+=scaled[i]; if (r<=acc) return i; }
    return pop->size-1;
}

static void xover_bits(const unsigned char *a, const unsigned char *b, unsigned char *c, int Kc){
    for (int i=0;i<Kc;i++) c[i] = (frand()<0.5)?a[i]:b[i];
}

static void sbx_pair(double p1, double p2, double eta, double *c1, double *c2){
    double u=frand(), beta = (u<=0.5)? pow(2.0*u,1.0/(eta+1.0)) : pow(1.0/(2.0*(1.0-u)),1.0/(eta+1.0));
    *c1 = 0.5*((1+beta)*p1 + (1-beta)*p2);
    *c2 = 0.5*((1-beta)*p1 + (1+beta)*p2);
}

static Individual make_ind(int Kc){
    Individual ind; ind.Kc=Kc;
    ind.mask=(unsigned char*)malloc(Kc*sizeof(unsigned char));
    ind.ctrl=(double*)malloc(3*MAX_CONTROL_POINTS*sizeof(double));
    ind.m_active=0; ind.P_active=0; ind.fitness=-1e300;
    return ind;
}

static void free_ind(Individual *ind){ if(!ind) return; free(ind->mask); free(ind->ctrl); ind->mask=NULL; ind->ctrl=NULL; }

static void copy_ind(const Individual *src, Individual *dst){
    if (dst->Kc != src->Kc){ free(dst->mask); dst->mask=(unsigned char*)malloc(src->Kc); dst->Kc=src->Kc; }
    memcpy(dst->mask, src->mask, src->Kc);
    memcpy(dst->ctrl, src->ctrl, 3*MAX_CONTROL_POINTS*sizeof(double));
    dst->m_active=src->m_active; dst->P_active=src->P_active; dst->fitness=src->fitness;
}

static void init_ind(const RunCtx *ctx, Individual *ind){
    for (int i=0;i<ind->Kc;i++) ind->mask[i] = (frand()<0.10)?1:0;
    enforce_mask_budget(ind, ctx->m_max);
    for (int i=0;i<MAX_CONTROL_POINTS;i++){
        ind->ctrl[3*i+0]=rand_range(ctx->x_min, ctx->x_max);
        ind->ctrl[3*i+1]=rand_range(ctx->y_min, ctx->y_max);
        ind->ctrl[3*i+2]=1.0;
    }
}

static int cmp_fit_desc(const void *a, const void *b){
    const Individual *ia=(const Individual*)a, *ib=(const Individual*)b;
    if (ia->fitness>ib->fitness) return -1;
    if (ia->fitness<ib->fitness) return 1;
    return 0;
}

static void evaluate_population(const RunCtx *ctx, const DataPoints *data, Population *pop){
    pop->best_fit=-1e300; pop->best_idx=0;
    for (int i=0;i<pop->size;i++){
        pop->ind[i].fitness = eval_fitness(ctx, data, &pop->ind[i]);
        if (pop->ind[i].fitness > pop->best_fit){ pop->best_fit=pop->ind[i].fitness; pop->best_idx=i; }
    }
}

Individual run_hga_curve(const DataPoints *data){
    RunCtx ctx; ctx.params=compute_parameters(data);

    ctx.x_min=ctx.x_max=data->x[0]; ctx.y_min=ctx.y_max=data->y[0];
    for (int i=1;i<data->n_points;i++){
        if (data->x[i]<ctx.x_min) ctx.x_min=data->x[i];
        if (data->x[i]>ctx.x_max) ctx.x_max=data->x[i];
        if (data->y[i]<ctx.y_min) ctx.y_min=data->y[i];
        if (data->y[i]>ctx.y_max) ctx.y_max=data->y[i];
    }
    ctx.dx_span = (ctx.x_max-ctx.x_min); if (ctx.dx_span<=0) ctx.dx_span=1.0;
    ctx.dy_span = (ctx.y_max-ctx.y_min); if (ctx.dy_span<=0) ctx.dy_span=1.0;

    ctx.cand=(double*)malloc(MAX_INTERIOR_CAND*sizeof(double));
    ctx.Kc = build_interior_candidates(ctx.params, data->n_points, ctx.cand, MAX_INTERIOR_CAND);

    int m_cap = data->n_points / KNOTS_PER_SAMPLES; if (m_cap<1) m_cap=1; if (m_cap>ctx.Kc) m_cap=ctx.Kc;
    ctx.m_max = m_cap;

    Population pop; pop.size=POPULATION_SIZE;
    pop.ind=(Individual*)malloc(pop.size*sizeof(Individual));
    for (int i=0;i<pop.size;i++){ pop.ind[i]=make_ind(ctx.Kc); init_ind(&ctx,&pop.ind[i]); }

    evaluate_population(&ctx, data, &pop);

    Individual *next=(Individual*)malloc(pop.size*sizeof(Individual));
    for (int i=0;i<pop.size;i++) next[i]=make_ind(ctx.Kc);
    double *scaled=(double*)malloc(pop.size*sizeof(double));

    for (int gen=0; gen<GENERATIONS; gen++){
        qsort(pop.ind, pop.size, sizeof(Individual), cmp_fit_desc);
        if (gen%100==0){
            printf("gen %4d | best %.6f | m=%d P=%d (m<=%d)\n",
                   gen, pop.ind[0].fitness, pop.ind[0].m_active, pop.ind[0].P_active, ctx.m_max);
        }
        if (g_snap_every > 0 && (gen % g_snap_every) == 0) {
            char gen_dir[640]; snprintf(gen_dir, sizeof(gen_dir), "%s/generations", g_snap_base);
            ensure_dir(gen_dir);
            char dat[768], png[768];
            snprintf(dat, sizeof(dat), "%s/%05d_results.dat", gen_dir, gen);
            snprintf(png, sizeof(png), "%s/%05d_results.png", gen_dir, gen);
            save_results(&ctx, &pop.ind[0], data, dat);
            plot_results_equal(ctx.x_min, ctx.x_max, ctx.y_min, ctx.y_max, dat, png);
        }

        for (int i=0;i<ELITE_SIZE;i++) copy_ind(&pop.ind[i], &next[i]);
        sigma_scale(&pop, scaled);

        for (int i=ELITE_SIZE;i<pop.size;){
            int i1=roulette_select(&pop, scaled), i2=roulette_select(&pop, scaled);
            Individual *p1=&pop.ind[i1], *p2=&pop.ind[i2];
            Individual c1=make_ind(ctx.Kc), c2=make_ind(ctx.Kc);

            if (frand()<PCROSS) xover_bits(p1->mask, p2->mask, c1.mask, ctx.Kc);
            else memcpy(c1.mask, p1->mask, ctx.Kc);
            if (frand()<PCROSS) xover_bits(p2->mask, p1->mask, c2.mask, ctx.Kc);
            else memcpy(c2.mask, p2->mask, ctx.Kc);

            enforce_mask_budget(&c1, ctx.m_max); enforce_mask_budget(&c2, ctx.m_max);

            if (frand()<PCROSS){
                for (int g=0; g<3*MAX_CONTROL_POINTS; g++){
                    double o1,o2; sbx_pair(p1->ctrl[g], p2->ctrl[g], SBX_ETA, &o1, &o2);
                    c1.ctrl[g]=o1; c2.ctrl[g]=o2;
                }
            } else {
                memcpy(c1.ctrl, p1->ctrl, 3*MAX_CONTROL_POINTS*sizeof(double));
                memcpy(c2.ctrl, p2->ctrl, 3*MAX_CONTROL_POINTS*sizeof(double));
            }

            // mutation
            for (int j=0;j<c1.Kc;j++) if (frand()<PMUT_BITS) c1.mask[j]^=1;
            for (int j=0;j<c2.Kc;j++) if (frand()<PMUT_BITS) c2.mask[j]^=1;
            enforce_mask_budget(&c1, ctx.m_max); enforce_mask_budget(&c2, ctx.m_max);

            double dx=ctx.dx_span*MUT_DELTA_X, dy=ctx.dy_span*MUT_DELTA_Y;
            for (int j=0;j<MAX_CONTROL_POINTS;j++){
                if (frand()<PMUT_REAL) c1.ctrl[3*j+0]+=rand_range(-dx,dx);
                if (frand()<PMUT_REAL) c1.ctrl[3*j+1]+=rand_range(-dy,dy);
                if (frand()<0.5*PMUT_REAL){ c1.ctrl[3*j+2]+=rand_range(-MUT_DELTA_W,MUT_DELTA_W); c1.ctrl[3*j+2]=clampd(c1.ctrl[3*j+2], W_MIN,W_MAX); }

                if (frand()<PMUT_REAL) c2.ctrl[3*j+0]+=rand_range(-dx,dx);
                if (frand()<PMUT_REAL) c2.ctrl[3*j+1]+=rand_range(-dy,dy);
                if (frand()<0.5*PMUT_REAL){ c2.ctrl[3*j+2]+=rand_range(-MUT_DELTA_W,MUT_DELTA_W); c2.ctrl[3*j+2]=clampd(c2.ctrl[3*j+2], W_MIN,W_MAX); }
            }

            copy_ind(&c1, &next[i]); free_ind(&c1); i++;
            if (i<pop.size){
                copy_ind(&c2, &next[i]);
                free_ind(&c2); i++;
            }
        }

        for (int i=0;i<pop.size;i++)
            free_ind(&pop.ind[i]);
        free(pop.ind);
        pop.ind=next;
        next=(Individual*)malloc(pop.size*sizeof(Individual));
        for (int i=0;i<pop.size;i++) next[i]=make_ind(ctx.Kc);

        evaluate_population(&ctx, data, &pop);
    }

    qsort(pop.ind, pop.size, sizeof(Individual), cmp_fit_desc);
    Individual best = make_ind(ctx.Kc); copy_ind(&pop.ind[0], &best);

    for (int i=0;i<pop.size;i++)
        free_ind(&pop.ind[i]);
    free(pop.ind);
    for (int i=0;i<pop.size;i++)
        free_ind(&next[i]);
    free(next);
    free(scaled);
    free(ctx.params);
    free(ctx.cand);
    return best;
}
