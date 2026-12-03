/* SPDX-FileCopyrightText: 2026 GFZ Helmholtz Centre for Geosciences
 * SPDX-License-Identifier: LGPL-3.0-only
 *
 * Brute-force drift shells for lstar_benchmark.py: small fixed steps, plain
 * bisection, no cache. Shares only the field routine (CHAMP) with the library.
 */
#include <math.h>

typedef void (*champ_t)(double *, double *, double *, int *);
enum { OK = 0, OPEN = 1, LOST = 2, BIFURCATED = 3, NO_MATCH = 4 };
#define NMAX 40000
#define RMAX 20.0
static champ_t champ;
static double b[NMAX], up[NMAX];
static double b_start, b_end; /* field where the line crosses r=1 */

static double radius(const double *x) { return sqrt(x[0] * x[0] + x[1] * x[1] + x[2] * x[2]); }

static int dir(const double *x, double *d, double *bl) {
    double p[3] = {x[0], x[1], x[2]}, v[3];
    int fail = 0;
    champ(p, v, bl, &fail);
    if (fail < 0 || !(*bl > 0)) return -1;
    for (int i = 0; i < 3; i++) d[i] = v[i] / *bl;
    return 0;
}

static int rk4(double *x, double h, double *bl) {
    double k1[3], k2[3], k3[3], k4[3], y[3], t;
    int i;
    if (dir(x, k1, &t)) return -1;
    for (i = 0; i < 3; i++) y[i] = x[i] + h / 2 * k1[i];
    if (dir(y, k2, &t)) return -1;
    for (i = 0; i < 3; i++) y[i] = x[i] + h / 2 * k2[i];
    if (dir(y, k3, &t)) return -1;
    for (i = 0; i < 3; i++) y[i] = x[i] + h * k3[i];
    if (dir(y, k4, &t)) return -1;
    for (i = 0; i < 3; i++) x[i] += h / 6 * (k1[i] + 2 * k2[i] + 2 * k3[i] + k4[i]);
    return dir(x, k1, bl);
}

/* Trace from x until r<1. Samples in o[0..n]; returns n or -1 (open). */
static int trace(const double *x0, double h, double *o, double *bsurf) {
    double x[3] = {x0[0], x0[1], x0[2]}, d[3], bl, r0 = radius(x), r1;
    int n = 0;
    if (dir(x, d, &bl)) return -1;
    o[0] = bl;
    while (n < NMAX / 2 - 1) {
        if (rk4(x, h, &bl)) return -1;
        o[++n] = bl;
        r1 = radius(x);
        if (r1 < 1.0) {
            *bsurf = o[n - 1] + (bl - o[n - 1]) * (r0 - 1.0) / (r0 - r1);
            return n;
        }
        if (r1 > RMAX) return -1;
        r0 = r1;
    }
    return -1;
}

/* K = integral of sqrt(Bm-B) ds: B refined 16x by cubics, then linear */
static double kint(int n, double h, double bm) {
    double k = 0, pb = b[0];
    for (int i = 0; i < n; i++) {
        int m = i - 1;
        if (m > n - 3) m = n - 3;
        if (m < 0) m = 0;
        for (int q = 1; q <= 16; q++) {
            double t = (i - m) + q / 16.0;
            double v = -b[m] * (t - 1) * (t - 2) * (t - 3) / 6 + b[m + 1] * t * (t - 2) * (t - 3) / 2
                       - b[m + 2] * t * (t - 1) * (t - 3) / 2 + b[m + 3] * t * (t - 1) * (t - 2) / 6;
            double a = bm - pb, c = bm - v;
            if (a > 0 || c > 0) {
                double fa = a > 0 ? a * sqrt(a) : 0, fc = c > 0 ? c * sqrt(c) : 0;
                k += fabs(c - a) > 1e-9 * bm ? 2. / 3 * (fc - fa) / (c - a) : sqrt(fmax((a + c) / 2, 0));
            }
            pb = v;
        }
    }
    return k * fabs(h) / 16;
}

/* Number of separate regions with B<Bm (1e-4 tolerance against ripples) */
static int wells(int n, double bm) {
    int count = 0, inside = 0;
    for (int i = 0; i <= n; i++) {
        if (!inside && b[i] < bm * (1 - 1e-4)) { inside = 1; count++; }
        if (inside && b[i] > bm * (1 + 1e-4)) inside = 0;
    }
    return count;
}

/* K of the particle at x0 (GEO) with mirror field bm; status in *st */
double ref_own(void *f, double *x0, double h, double bm, int *st) {
    champ = (champ_t)f;
    int n1 = trace(x0, h, up, &b_start), n2, k;
    *st = OPEN;
    if (n1 < 0) return -1;
    for (k = 0; k <= n1; k++) b[k] = up[n1 - k];
    n2 = trace(x0, -h, up, &b_end);
    if (n2 < 0) return -1;
    for (k = 1; k <= n2; k++) b[n1 + k] = up[k];
    *st = OK;
    if (bm > b_start || bm > b_end) *st = LOST;
    else if (wells(n1 + n2, bm) > 1) *st = BIFURCATED;
    return kint(n1 + n2, h, bm);
}

/* One longitude (MAG, radians). rot: MAG to GEO. Returns the flux per unit longitude. */
double ref_longitude(void *f, double *rot, double ph, double k0, double bm, double h, int *st) {
    champ = (champ_t)f;
    double lo = 0.1, hi = 1.35, t = 0, k = -1, x[3], m[3], s = 0;
    int n = -1;
    for (int it = 0; it < 26; it++) {
        t = (lo + hi) / 2;
        m[0] = sin(t) * cos(ph); m[1] = sin(t) * sin(ph); m[2] = cos(t);
        for (int i = 0; i < 3; i++) x[i] = rot[3 * i] * m[0] + rot[3 * i + 1] * m[1] + rot[3 * i + 2] * m[2];
        n = trace(x, -h, b, &b_end);
        k = n < 0 ? -1 : (n > 3 ? kint(n, h, bm) : 0);
        if (n < 0 || k >= k0) lo = t; else hi = t;
    }
    /* the last trial may be just outside: evaluate on the inner side */
    t = hi;
    m[0] = sin(t) * cos(ph); m[1] = sin(t) * sin(ph); m[2] = cos(t);
    for (int i = 0; i < 3; i++) x[i] = rot[3 * i] * m[0] + rot[3 * i + 1] * m[1] + rot[3 * i + 2] * m[2];
    n = trace(x, -h, b, &b_end);
    if (n < 4) { *st = OPEN; return 0; }
    k = kint(n, h, bm);
    *st = OK;
    if (bm > b[0] || bm > b_end) *st = LOST;
    else if (wells(n, bm) > 1) *st = BIFURCATED;
    else if (fabs(k - k0) > 2e-3 * sqrt(bm)) *st = NO_MATCH;
    /* Simpson in colatitude */
    for (int j = 0; j <= 200; j++) {
        double u = t * j / 200, v[3], bl;
        int fail = 0;
        m[0] = sin(u) * cos(ph); m[1] = sin(u) * sin(ph); m[2] = cos(u);
        for (int i = 0; i < 3; i++) x[i] = rot[3 * i] * m[0] + rot[3 * i + 1] * m[1] + rot[3 * i + 2] * m[2];
        champ(x, v, &bl, &fail);
        s += (j == 0 || j == 200 ? 1 : (j % 2 ? 4 : 2)) * (x[0] * v[0] + x[1] * v[1] + x[2] * v[2]) * sin(u);
    }
    return s * t / 600;
}
