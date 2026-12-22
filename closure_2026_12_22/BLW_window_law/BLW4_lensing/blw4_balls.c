/* BLW4: mass of galaxies inside balls. For each point: total mass within each radius R[k], and per (c index) the mean number of galaxies per mass bin within R[k].
   Periodic box, cell list. cc -O3 -march=native -shared -fPIC blw4_balls.c -o cache/balls.so */
#include <math.h>
#include <stdlib.h>
#include <string.h>
#define NC 50
int balls(long ng, const double *x, const double *m, const int *mb, double box, long np, const double *p, const long *own, const int *ci, int nc, int nR, double lr0, double dlr, int nm, float *M, double *cnt) {
    long *start = calloc(NC * NC * NC + 1, sizeof(long)), *cell = malloc(ng * sizeof(long)), *ord = malloc(ng * sizeof(long)); double w = box / NC;
    for (long i = 0; i < ng; i++) { int a[3]; for (int k = 0; k < 3; k++) { a[k] = (int)(x[3 * i + k] / w); if (a[k] >= NC) a[k] = NC - 1; if (a[k] < 0) a[k] = 0; } cell[i] = ((long)a[0] * NC + a[1]) * NC + a[2]; start[cell[i] + 1]++; }
    for (long c = 0; c < NC * NC * NC; c++) start[c + 1] += start[c];
    long *pos = malloc(NC * NC * NC * sizeof(long)); memcpy(pos, start, NC * NC * NC * sizeof(long)); for (long i = 0; i < ng; i++) ord[pos[cell[i]]++] = i;
    double *y = malloc(4 * ng * sizeof(double)); for (long j = 0; j < ng; j++) { long i = ord[j]; y[4 * j] = x[3 * i]; y[4 * j + 1] = x[3 * i + 1]; y[4 * j + 2] = x[3 * i + 2]; y[4 * j + 3] = m[i]; }
    double Rm = exp(lr0 + dlr * (nR - 1)), R2 = Rm * Rm; int n = (int)ceil(Rm / w); if (2 * n + 1 > NC) return 1; double *acc = malloc(nR * sizeof(double));
    for (long q = 0; q < np; q++) {
        const double *P = p + 3 * q; int a[3]; for (int k = 0; k < 3; k++) a[k] = (int)floor(P[k] / w); memset(acc, 0, nR * sizeof(double)); double *C = cnt + (long)ci[q] * nR * nm;
        for (int i = -n; i <= n; i++) for (int j = -n; j <= n; j++) for (int l = -n; l <= n; l++) {
            int A = a[0] + i, B = a[1] + j, D = a[2] + l; double sx = 0, sy = 0, sz = 0;
            if (A < 0) { A += NC; sx = -box; } else if (A >= NC) { A -= NC; sx = box; } if (B < 0) { B += NC; sy = -box; } else if (B >= NC) { B -= NC; sy = box; } if (D < 0) { D += NC; sz = -box; } else if (D >= NC) { D -= NC; sz = box; }
            long c = ((long)A * NC + B) * NC + D;
            for (long t = start[c]; t < start[c + 1]; t++) { double dx = y[4 * t] + sx - P[0], dy = y[4 * t + 1] + sy - P[1], dz = y[4 * t + 2] + sz - P[2], d2 = dx * dx + dy * dy + dz * dz; if (d2 > R2 || ord[t] == own[q]) continue;
                int k = d2 > 0 ? (int)ceil((0.5 * log(d2) - lr0) / dlr) : 0; if (k < 0) k = 0; if (k >= nR) continue; acc[k] += y[4 * t + 3]; C[(long)k * nm + mb[ord[t]]] += 1; } }
        double s = 0; for (int k = 0; k < nR; k++) { s += acc[k]; M[q * nR + k] = (float)s; }
    }
    free(start); free(cell); free(ord); free(pos); free(y); free(acc); return 0;
}
