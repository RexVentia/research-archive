/* Periodic FPUT-beta chain in bond stretches and particle momenta. */
#include <stdlib.h>
#include <string.h>
#include <math.h>

static void compute_force(int n, const double *restrict r, double *restrict f) {
    for (int i = 0; i < n; ++i) f[i+1] = r[i] * (1.0 + r[i]*r[i]);
    f[0] = f[n];
}

static double energy(int n, const double *r, const double *p) {
    double e = 0;
    for (int i = 0; i < n; ++i) {
        double r2 = r[i]*r[i];
        e += 0.5*p[i]*p[i] + r2 * (0.5 + 0.25*r2);
    }
    return e;
}

int sample_momenta(int n, double *restrict r, double *restrict p, double dt,
                   int stride, int frames, double *restrict snapshots, double *max_drift) {
    double *f = malloc((n+1)*sizeof(*f));
    if (!f) return 1;
    double e0 = energy(n, r, p);
    *max_drift = 0;
    memcpy(snapshots, p, n*sizeof(*p));
    compute_force(n, r, f);
    for (int frame = 1; frame < frames; ++frame) {
        for (int step = 0; step < stride; ++step) {
            /* Combine adjacent half kicks. Stored snapshots use full-step momenta. */
            double kick = step == 0 ? 0.5*dt : dt;
            for (int i = 0; i < n; ++i) p[i] += kick*(f[i+1]-f[i]);
            for (int i = 0; i < n-1; ++i) r[i] += dt*(p[i+1]-p[i]);
            r[n-1] += dt*(p[0]-p[n-1]);
            compute_force(n, r, f);
        }
        for (int i = 0; i < n; ++i) p[i] += 0.5*dt*(f[i+1]-f[i]);
        memcpy(snapshots+(size_t)frame*n, p, n*sizeof(*p));
        double drift = fabs(energy(n,r,p)-e0)/e0;
        if (drift > *max_drift) *max_drift = drift;
    }
    free(f);
    return 0;
}
