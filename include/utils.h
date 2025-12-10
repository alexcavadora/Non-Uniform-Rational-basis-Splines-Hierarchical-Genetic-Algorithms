#ifndef UTILS_H
#define UTILS_H

#include <stdlib.h>

/* 0..1 uniform and ranged randoms (implementations in utils.c) */
double frand(void);
double rand_range(double a, double b);

/* Safe clamp for doubles */
static inline double clampd(double v, double lo, double hi) {
    return (v < lo) ? lo : ((v > hi) ? hi : v);
}

void ensure_dir(const char *path);
void sanitize_filename(const char *src, char *dst, size_t dstsz);
#endif /* UTILS_H */
