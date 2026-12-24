/* pbfit.c -- port of mle_telegraph_batch.jl (same likelihood, bounds, penalty, starts and Nelder-Mead
   settings as Optim.jl NelderMead() with AdaptiveParameters and AffineSimplexer).
   Input (binary, little endian): int32 J, int32 G; double s[J]; then G blocks of int32 counts[J].
   Output (text): one line per gene: kon koff keff nll converged
   usage: pbfit in.bin out.txt [nthreads] */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>
#ifdef _OPENMP
#include <omp.h>
#endif

static double logM_kummer(double a, double b, double x) {
    if (x <= 0.0) return 0.0;
    const double tol = 1e-17; const long maxiter = 10000000;
    double c = x - b + 1.0;
    double disc = c * c + 4.0 * (a - 1.0) * x;
    long ks = 0;
    if (disc >= 0.0) { double r = floor((c + sqrt(disc)) / 2.0); ks = r > 0 ? (long)r : 0; }
    double lp = lgamma(a + ks) - lgamma(a) + ks * log(x) - lgamma(b + ks) + lgamma(b) - lgamma(ks + 1.0);
    double s = 1.0, t = 1.0; long k = ks, n = 0;
    while (n < maxiter) { t *= (a + k) * x / ((b + k) * (k + 1)); k++; n++; s += t; if (t < tol * s) break; }
    t = 1.0; k = ks;
    while (k > 0 && n < maxiter) { t *= (b + k - 1) * k / ((a + k - 1) * x); k--; n++; s += t; if (t < tol * s) break; }
    return lp + log(s);
}

static double log_pmf_pb(int n, double al, double be, double lam) {
    if (n == 0) return -lam + logM_kummer(be, al + be, lam);
    return n * log(lam) - lam - lgamma(n + 1.0) + lgamma(al + be) - lgamma(al) + lgamma(n + al)
           - lgamma(n + al + be) + logM_kummer(be, n + al + be, lam);
}

typedef struct { const int *y; const double *s; int J; } Data;

static double nll(const double *lp, const Data *d) {
    const double lo[3] = {-7, -7, -7}, hi[3] = {7, 7, 10};
    double pen = 0, q[3];
    for (int i = 0; i < 3; i++) {
        if (lp[i] < lo[i]) pen += 1e4 * (lo[i] - lp[i]) * (lo[i] - lp[i]);
        if (lp[i] > hi[i]) pen += 1e4 * (lp[i] - hi[i]) * (lp[i] - hi[i]);
        double c = lp[i] < lo[i] ? lo[i] : (lp[i] > hi[i] ? hi[i] : lp[i]);
        q[i] = exp(c);
    }
    double tot = 0;
    for (int j = 0; j < d->J; j++) tot -= log_pmf_pb(d->y[j], q[0], q[1], q[2] * d->s[j]);
    return tot + pen;
}

/* Nelder-Mead as in Optim.jl: AdaptiveParameters (n=3), AffineSimplexer(a=0.025,b=0.5),
   stop when sqrt(var(f)*(m/n)) < g_tol or after maxit iterations */
static double nelder_mead(double *x0, const Data *d, int maxit, double gtol, int *conv, double *xbest) {
    const int n = 3, m = 4;
    const double A = 1.0, B = 1.0 + 2.0 / n, C = 0.75 - 1.0 / (2.0 * n), D = 1.0 - 1.0 / n;
    double X[4][3], F[4];
    for (int i = 0; i < m; i++) { for (int k = 0; k < n; k++) X[i][k] = x0[k]; }
    for (int k = 0; k < n; k++) X[k + 1][k] = 1.5 * X[k + 1][k] + 0.025;
    for (int i = 0; i < m; i++) F[i] = nll(X[i], d);
    *conv = 0;
    for (int it = 0; it < maxit; it++) {
        /* sort */
        for (int i = 1; i < m; i++) for (int j = i; j > 0 && F[j] < F[j - 1]; j--) {
            double tf = F[j]; F[j] = F[j - 1]; F[j - 1] = tf;
            for (int k = 0; k < n; k++) { double tx = X[j][k]; X[j][k] = X[j - 1][k]; X[j - 1][k] = tx; }
        }
        double mean = 0; for (int i = 0; i < m; i++) mean += F[i]; mean /= m;
        double var = 0; for (int i = 0; i < m; i++) var += (F[i] - mean) * (F[i] - mean); var /= (m - 1);
        if (sqrt(var * ((double)m / n)) < gtol) { *conv = 1; break; }
        double c[3] = {0, 0, 0};
        for (int i = 0; i < n; i++) for (int k = 0; k < n; k++) c[k] += X[i][k] / n;
        double xr[3], xe[3], xc[3];
        for (int k = 0; k < n; k++) xr[k] = c[k] + A * (c[k] - X[n][k]);
        double fr = nll(xr, d);
        if (fr < F[0]) {
            for (int k = 0; k < n; k++) xe[k] = c[k] + B * (xr[k] - c[k]);
            double fe = nll(xe, d);
            if (fe < fr) { memcpy(X[n], xe, sizeof xe); F[n] = fe; } else { memcpy(X[n], xr, sizeof xr); F[n] = fr; }
            continue;
        }
        if (fr < F[n - 1]) { memcpy(X[n], xr, sizeof xr); F[n] = fr; continue; }
        int shrink = 0;
        if (fr < F[n]) {          /* outside contraction */
            for (int k = 0; k < n; k++) xc[k] = c[k] + C * (xr[k] - c[k]);
            double fc = nll(xc, d);
            if (fc <= fr) { memcpy(X[n], xc, sizeof xc); F[n] = fc; } else shrink = 1;
        } else {                  /* inside contraction */
            for (int k = 0; k < n; k++) xc[k] = c[k] - C * (xr[k] - c[k]);
            double fc = nll(xc, d);
            if (fc < F[n]) { memcpy(X[n], xc, sizeof xc); F[n] = fc; } else shrink = 1;
        }
        if (shrink) {
            for (int i = 1; i < m; i++) { for (int k = 0; k < n; k++) X[i][k] = X[0][k] + D * (X[i][k] - X[0][k]); F[i] = nll(X[i], d); }
        }
    }
    int b = 0; for (int i = 1; i < m; i++) if (F[i] < F[b]) b = i;
    memcpy(xbest, X[b], sizeof(double) * 3);
    return F[b];
}

int main(int argc, char **argv) {
    if (argc < 3) { fprintf(stderr, "usage: pbfit in.bin out.txt [threads]\n"); return 1; }
    FILE *fi = fopen(argv[1], "rb"); int J, G;
    if (fread(&J, 4, 1, fi) != 1 || fread(&G, 4, 1, fi) != 1) return 2;
    double *s = malloc(sizeof(double) * J); int *Y = malloc(sizeof(int) * (size_t)J * G);
    if (fread(s, 8, J, fi) != (size_t)J || fread(Y, 4, (size_t)J * G, fi) != (size_t)J * G) return 3;
    fclose(fi);
    double *res = malloc(sizeof(double) * 5 * G);
#ifdef _OPENMP
    if (argc > 3) omp_set_num_threads(atoi(argv[3]));
#endif
    #pragma omp parallel for schedule(dynamic, 1)
    for (int g = 0; g < G; g++) {
        Data d = {Y + (size_t)g * J, s, J};
        double mu = 0; int allsame = 1;
        for (int j = 0; j < J; j++) { mu += d.y[j]; if (d.y[j] != d.y[0]) allsame = 0; }
        mu /= J;
        if (mu <= 0 || allsame) { for (int k = 0; k < 5; k++) res[5 * g + k] = NAN; continue; }
        double starts[4][3] = {{log(1.0), log(1.0), log(2 * mu + 0.1)}, {log(0.3), log(1.0), log(5 * mu + 0.1)},
                               {log(0.1), log(0.5), log(10 * mu + 0.1)}, {log(2.0), log(2.0), log(1.5 * mu + 0.1)}};
        double best = INFINITY, bx[3] = {NAN, NAN, NAN}; int anyc = 0;
        for (int st = 0; st < 4; st++) {
            double xb[3]; int cv;
            double f = nelder_mead(starts[st], &d, 3000, 1e-7, &cv, xb);
            if (f < best) { best = f; memcpy(bx, xb, sizeof bx); anyc = anyc || cv; }
        }
        res[5 * g] = exp(bx[0]); res[5 * g + 1] = exp(bx[1]); res[5 * g + 2] = exp(bx[2]);
        res[5 * g + 3] = best; res[5 * g + 4] = anyc;
    }
    FILE *fo = fopen(argv[2], "w");
    for (int g = 0; g < G; g++) fprintf(fo, "%.10g %.10g %.10g %.10g %d\n", res[5*g], res[5*g+1], res[5*g+2], res[5*g+3], (int)res[5*g+4]);
    fclose(fo);
    return 0;
}
