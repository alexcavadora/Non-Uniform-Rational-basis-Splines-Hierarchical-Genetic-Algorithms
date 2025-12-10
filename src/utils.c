#include <stdlib.h>
#include "utils.h"
#include <sys/stat.h>
#include <sys/types.h>
#include <string.h>
#include <ctype.h>

double frand(void) {
    return (double)rand() / (double)RAND_MAX;
}
double rand_range(double a, double b) {
    return a + (b - a) * frand();
}

void ensure_dir(const char *path) {
    struct stat st;
    if (stat(path, &st) != 0) {
        /* 0755 is fine for project results */
        (void)mkdir(path, 0755);
    }
    /* if it exists and isn't a dir, we just leave it; caller can handle */
}

void sanitize_filename(const char *src, char *dst, size_t dstsz) {
    size_t w = 0;
    for (size_t i = 0; src[i] && w + 1 < dstsz; ++i) {
        char c = src[i];
        if (isalnum((unsigned char)c) || c=='_' || c=='-') dst[w++] = c;
        else dst[w++] = '_';
    }
    dst[w] = '\0';
}
