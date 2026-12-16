/*
 * Fast CUTHI core for R, called through .Call.
 * Same algorithm as fast_cuthi/fast_cuthi.c in the repository:
 * station-to-station geometry is computed once per call, the inner loop
 * has no sqrt or division, hiding factors are multiplied first and raised
 * to the power s once, and a fully hidden station is dropped early.
 */
#include <R.h>
#include <Rinternals.h>
#include <R_ext/Rdynload.h>
#include <math.h>
#include <stdint.h>
#include <limits.h>

#define CUTHI_TINY 1e-250 /* below this, fold the product into logs */

typedef struct {
    int n;
    double s, alpha;
    const double *xs, *ys, *zs;
    double *d2, *h, *skip_scale, *r2, *isr;
} Model;

static void build(Model *m, const double *xs, const double *ys, const double *zs,
                  int n, double s, double alpha) {
    if ((double)n * (double)n > (double)(SIZE_MAX / sizeof(double)) / 2.0)
        error("too many stations");
    size_t nn = (size_t)n * (size_t)n;
    m->n = n; m->s = s; m->alpha = alpha;
    m->xs = xs; m->ys = ys; m->zs = zs;
    m->d2 = (double *) R_alloc(nn, sizeof(double));
    m->h = (double *) R_alloc(nn, sizeof(double));
    m->skip_scale = (double *) R_alloc(n, sizeof(double));
    m->r2 = (double *) R_alloc(n, sizeof(double));
    m->isr = (double *) R_alloc(n, sizeof(double));
    for (int k = 0; k < n; k++) {
        double scale = 1.0;
        for (int j = 0; j < n; j++) {
            double dx = xs[k] - xs[j], dy = ys[k] - ys[j];
            double d2 = dx * dx + dy * dy;
            size_t idx = (size_t)k * n + j;
            m->d2[idx] = d2;
            if (d2 > 0) {
                m->h[idx] = 0.25 / sqrt(d2);
            } else {
                m->h[idx] = 0.0;  /* factor becomes exactly 0.5; undone by skip_scale */
                scale *= 2.0;
            }
        }
        m->skip_scale[k] = scale;
    }
}

/* Interpolate at (x, y); exclude >= 0 leaves that station out. */
static double cuthi_eval(Model *m, double x, double y, int exclude) {
    const int n = m->n;
    double *r2 = m->r2, *isr = m->isr;
    for (int i = 0; i < n; i++) {
        double dx = m->xs[i] - x, dy = m->ys[i] - y;
        r2[i] = dx * dx + dy * dy;
    }
    if (exclude >= 0) r2[exclude] = 1.0;  /* placeholder; this station is skipped */
    for (int i = 0; i < n; i++) {
        if (r2[i] == 0 && i != exclude) return m->zs[i];
    }
    for (int i = 0; i < n; i++) isr[i] = 1.0 / sqrt(r2[i]);
    double extra = 1.0;
    if (exclude >= 0) {
        isr[exclude] = 0.0;  /* its factor becomes exactly 0.5 ... */
        extra = 2.0;         /* ... and is undone here */
    }

    double num = 0.0, den = 0.0;
    for (int k = 0; k < n; k++) {
        if (k == exclude) continue;
        double w;
        if (m->alpha == 2.0) w = 1.0 / r2[k];
        else if (m->alpha == 0.0) w = 1.0;
        else w = pow(r2[k], -m->alpha / 2.0);
        if (m->s != 0) {
            const double *d2k = m->d2 + (size_t)k * n;
            const double *hk = m->h + (size_t)k * n;
            const double rk = r2[k];
            double p = 1.0, logp = 0.0;
            for (int j = 0; j < n; j++) {
                /* (1 + cos(angle at station j between station k and the point)) / 2 */
                double f = (d2k[j] + r2[j] - rk) * hk[j] * isr[j] + 0.5;
                if (f < 0.0) f = 0.0;
                else if (f > 1.0) f = 1.0;
                p *= f;
                if (p < CUTHI_TINY) {
                    if (p == 0.0) break;  /* fully hidden */
                    logp += log(p);
                    p = 1.0;
                }
            }
            if (p == 0.0) w = 0.0;
            else if (logp == 0.0) w *= pow(p * m->skip_scale[k] * extra, m->s);
            else w *= exp(m->s * (logp + log(p * m->skip_scale[k] * extra)));
        }
        num += w * m->zs[k];
        den += w;
    }
    return num / den;
}

static void check_args(SEXP x, SEXP y, SEXP z, SEXP s, SEXP alpha) {
    if (!isReal(x) || !isReal(y) || !isReal(z)) error("x, y and z must be double vectors");
    if (XLENGTH(x) != XLENGTH(y) || XLENGTH(x) != XLENGTH(z))
        error("x, y and z must have the same length");
    if (XLENGTH(x) > INT_MAX) error("too many stations");
    if (!isReal(s) || XLENGTH(s) != 1 || !isReal(alpha) || XLENGTH(alpha) != 1)
        error("s and alpha must be single numbers");
}

SEXP C_cuthi_predict(SEXP x, SEXP y, SEXP z, SEXP qx, SEXP qy, SEXP s, SEXP alpha) {
    check_args(x, y, z, s, alpha);
    if (!isReal(qx) || !isReal(qy) || XLENGTH(qx) != XLENGTH(qy))
        error("xout and yout must be double vectors of the same length");
    Model m;
    build(&m, REAL(x), REAL(y), REAL(z), (int) XLENGTH(x), REAL(s)[0], REAL(alpha)[0]);
    R_xlen_t nq = XLENGTH(qx);
    SEXP out = PROTECT(allocVector(REALSXP, nq));
    const double *px = REAL(qx), *py = REAL(qy);
    double *po = REAL(out);
    for (R_xlen_t i = 0; i < nq; i++) {
        if ((i & 1023) == 0) R_CheckUserInterrupt();
        po[i] = (ISNAN(px[i]) || ISNAN(py[i])) ? NA_REAL : cuthi_eval(&m, px[i], py[i], -1);
    }
    UNPROTECT(1);
    return out;
}

SEXP C_cuthi_loo(SEXP x, SEXP y, SEXP z, SEXP s, SEXP alpha) {
    check_args(x, y, z, s, alpha);
    int n = (int) XLENGTH(x);
    Model m;
    build(&m, REAL(x), REAL(y), REAL(z), n, REAL(s)[0], REAL(alpha)[0]);
    SEXP out = PROTECT(allocVector(REALSXP, n));
    double *po = REAL(out);
    for (int i = 0; i < n; i++) {
        if ((i & 255) == 0) R_CheckUserInterrupt();
        po[i] = cuthi_eval(&m, m.xs[i], m.ys[i], i);
    }
    UNPROTECT(1);
    return out;
}

static const R_CallMethodDef call_methods[] = {
    {"C_cuthi_predict", (DL_FUNC) &C_cuthi_predict, 7},
    {"C_cuthi_loo", (DL_FUNC) &C_cuthi_loo, 5},
    {NULL, NULL, 0}
};

void R_init_cuthi(DllInfo *dll) {
    R_registerRoutines(dll, NULL, call_methods, NULL, NULL);
    R_useDynamicSymbols(dll, FALSE);
    R_forceSymbols(dll, TRUE);
}
