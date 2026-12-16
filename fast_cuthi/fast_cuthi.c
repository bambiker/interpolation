/*
 * Fast CUTHI - "Clusters Unifying Through Hiding" Interpolation, optimized.
 *
 * Gives the same results as the original cuthi() (to floating-point rounding),
 * but much faster:
 *   - station-to-station geometry is computed once, not on every query;
 *   - no sqrt or division in the inner loop;
 *   - the hiding factors are multiplied first and raised to the power s once;
 *   - a station is dropped as soon as it is fully hidden;
 *   - leave-one-out cross-validation reuses the same geometry.
 *
 * Cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting
 * Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
 * https://doi.org/10.3390/sci7010030
 *
 * Usage:
 *   FastCuthi *model = fast_cuthi_create(stations, n, 0.5, 2);
 *   double v  = fast_cuthi_interpolate(model, x, y);
 *   double r2 = fast_cuthi_cross_validation(model);
 *   fast_cuthi_cross_validation_predictions(model, out);   // out: n values
 *   fast_cuthi_set_values(model, new_z);   // same stations, new measurements
 *   fast_cuthi_free(model);
 *
 *   double v = fast_cuthi(x, y, stations, n, 0.5, 2);   // one-shot, same call as cuthi()
 *
 * A model keeps scratch buffers: use one model per thread.
 * Compile: gcc -O2 fast_cuthi.c -o fast_cuthi -lm
 * Run the built-in check: ./fast_cuthi
 * Run the sample-data example: ./fast_cuthi stations.csv
 */
#include <stdio.h>
#include <stdlib.h>
#include <math.h>
#include <string.h>

typedef struct {
    double x;
    double y;
    double z;
} Station;

typedef struct {
    int n;
    double s, alpha;
    double *xs, *ys, *zs;
    double *d2;          /* n*n station-to-station distance^2 */
    double *h;           /* n*n 1/(4*distance), 0 for the station itself and duplicates */
    double *skip_scale;  /* 2^(number of skipped pairs in the row) */
    double *r2, *isr;    /* scratch: distance^2 and 1/distance to the query point */
} FastCuthi;

#define FC_TINY 1e-250   /* below this, a product is folded into logs to avoid underflow */

void fast_cuthi_free(FastCuthi *m) {
    if (!m) return;
    free(m->xs); free(m->ys); free(m->zs);
    free(m->d2); free(m->h); free(m->skip_scale);
    free(m->r2); free(m->isr);
    free(m);
}

FastCuthi *fast_cuthi_create(const Station *stations, int n, double s, double alpha) {
    FastCuthi *m = calloc(1, sizeof(FastCuthi));
    if (!m) return NULL;
    size_t nn = (size_t)n * (size_t)n;
    m->n = n; m->s = s; m->alpha = alpha;
    m->xs = malloc(n * sizeof(double));
    m->ys = malloc(n * sizeof(double));
    m->zs = malloc(n * sizeof(double));
    m->d2 = malloc(nn * sizeof(double));
    m->h = malloc(nn * sizeof(double));
    m->skip_scale = malloc(n * sizeof(double));
    m->r2 = malloc(n * sizeof(double));
    m->isr = malloc(n * sizeof(double));
    if (!m->xs || !m->ys || !m->zs || !m->d2 || !m->h || !m->skip_scale || !m->r2 || !m->isr) {
        fast_cuthi_free(m);
        return NULL;
    }
    for (int i = 0; i < n; i++) {
        m->xs[i] = stations[i].x;
        m->ys[i] = stations[i].y;
        m->zs[i] = stations[i].z;
    }
    for (int k = 0; k < n; k++) {
        double scale = 1.0;
        for (int j = 0; j < n; j++) {
            double dx = m->xs[k] - m->xs[j];
            double dy = m->ys[k] - m->ys[j];
            double d2 = dx * dx + dy * dy;
            size_t idx = (size_t)k * n + j;
            m->d2[idx] = d2;
            if (d2 > 0) {
                m->h[idx] = 0.25 / sqrt(d2);
            } else {
                m->h[idx] = 0.0;   /* factor becomes exactly 0.5; undone by skip_scale */
                scale *= 2.0;
            }
        }
        m->skip_scale[k] = scale;
    }
    return m;
}

void fast_cuthi_set_values(FastCuthi *m, const double *zs) {
    for (int i = 0; i < m->n; i++) m->zs[i] = zs[i];
}

/* Interpolate at (x, y). If exclude >= 0, that station is left out (cross-validation). */
static double fc_eval(FastCuthi *m, double x, double y, int exclude) {
    const int n = m->n;
    double *r2 = m->r2, *isr = m->isr;

    for (int i = 0; i < n; i++) {
        double dx = m->xs[i] - x;
        double dy = m->ys[i] - y;
        r2[i] = dx * dx + dy * dy;
    }
    if (exclude >= 0) r2[exclude] = 1.0;  /* placeholder; this station is skipped */
    for (int i = 0; i < n; i++) {
        if (r2[i] == 0 && i != exclude) return m->zs[i];
    }
    for (int i = 0; i < n; i++) isr[i] = 1.0 / sqrt(r2[i]);
    double extra = 1.0;
    if (exclude >= 0) {
        isr[exclude] = 0.0;               /* its factor becomes exactly 0.5 ... */
        extra = 2.0;                      /* ... and is undone here */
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
                if (p < FC_TINY) {
                    if (p == 0.0) break;      /* fully hidden */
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

double fast_cuthi_interpolate(FastCuthi *m, double x, double y) {
    return fc_eval(m, x, y, -1);
}

/* Leave-one-out predictions: out[i] is the value at station i estimated
   from all the other stations. out must hold n values. */
void fast_cuthi_cross_validation_predictions(FastCuthi *m, double *out) {
    for (int i = 0; i < m->n; i++) out[i] = fc_eval(m, m->xs[i], m->ys[i], i);
}

/* Leave-one-out coefficient of determination (R^2). */
double fast_cuthi_cross_validation(FastCuthi *m) {
    double mean = 0.0, ss_res = 0.0, ss_tot = 0.0;
    for (int i = 0; i < m->n; i++) mean += m->zs[i];
    mean /= m->n;
    for (int i = 0; i < m->n; i++) {
        double pred = fc_eval(m, m->xs[i], m->ys[i], i);
        ss_res += (m->zs[i] - pred) * (m->zs[i] - pred);
        ss_tot += (m->zs[i] - mean) * (m->zs[i] - mean);
    }
    return 1.0 - ss_res / ss_tot;
}

/* One-shot call with the same arguments as the original cuthi().
   For many points, create the model once and reuse it. */
double fast_cuthi(double x, double y, Station *stations, int n, double s, double alpha) {
    FastCuthi *m = fast_cuthi_create(stations, n, s, alpha);
    if (!m) return NAN;
    double v = fast_cuthi_interpolate(m, x, y);
    fast_cuthi_free(m);
    return v;
}

/* Reads a CSV with a header line and columns name,x,y,value (like sample_data/stations.csv). */
static int read_csv(const char *path, Station **out) {
    FILE *f = fopen(path, "r");
    if (!f) return -1;
    char line[1024];
    int n = 0, cap = 64;
    Station *st = malloc(cap * sizeof(Station));
    if (!fgets(line, sizeof line, f)) { fclose(f); free(st); return -1; }   /* header */
    while (fgets(line, sizeof line, f)) {
        char *c = strchr(line, ',');
        Station s;
        if (!c || sscanf(c + 1, "%lf,%lf,%lf", &s.x, &s.y, &s.z) != 3) continue;
        if (n == cap) { cap *= 2; st = realloc(st, cap * sizeof(Station)); }
        st[n++] = s;
    }
    fclose(f);
    *out = st;
    return n;
}

/* Prints R2, RMSE and MAE of the leave-one-out predictions. */
static void print_scores(const char *name, FastCuthi *m) {
    int n = m->n;
    double *pred = malloc(n * sizeof(double));
    fast_cuthi_cross_validation_predictions(m, pred);
    double mean = 0, ss_res = 0, ss_tot = 0, abs_sum = 0;
    for (int i = 0; i < n; i++) mean += m->zs[i];
    mean /= n;
    for (int i = 0; i < n; i++) {
        double e = m->zs[i] - pred[i];
        ss_res += e * e;
        abs_sum += fabs(e);
        ss_tot += (m->zs[i] - mean) * (m->zs[i] - mean);
    }
    printf("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f\n", name,
           1 - ss_res / ss_tot, sqrt(ss_res / n), abs_sum / n);
    free(pred);
}

/* Example with sample_data/stations.csv: CUTHI against IDW (s = 0). */
static int sample_example(const char *path) {
    Station *stations;
    int n = read_csv(path, &stations);
    if (n < 3) { fprintf(stderr, "Could not read stations from %s\n", path); return 1; }
    FastCuthi *cuthi = fast_cuthi_create(stations, n, 0.5, 2);
    FastCuthi *idw = fast_cuthi_create(stations, n, 0, 2);   /* s = 0 is plain IDW */
    printf("Temperature at x=700000, y=3500000:\n");
    printf("  CUTHI %.2f  IDW %.2f\n", fast_cuthi_interpolate(cuthi, 700000, 3500000),
           fast_cuthi_interpolate(idw, 700000, 3500000));
    printf("Leave-one-out cross-validation:\n");
    print_scores("CUTHI", cuthi);
    print_scores("IDW", idw);
    fast_cuthi_free(cuthi);
    fast_cuthi_free(idw);
    free(stations);
    return 0;
}

int main(int argc, char **argv) {
    if (argc > 1) return sample_example(argv[1]);   /* ./fast_cuthi stations.csv */

    /* Same test stations in every language version, so the outputs can be compared. */
    const int n = 60;
    Station stations[60];
    for (int i = 0; i < n; i++) {
        double x = 200 * fmod(0.7548776662 * (i + 1), 1.0) - 50;
        double y = 200 * fmod(0.5698402910 * (i + 1), 1.0) - 50;
        stations[i].x = x;
        stations[i].y = y;
        stations[i].z = y * y - x * x;
    }

    const double params[2][2] = {{0.5, 2}, {1, 0}};
    const double queries[3][2] = {{0, 0}, {37.5, -12.25}, {120, 80}};
    for (int p = 0; p < 2; p++) {
        FastCuthi *model = fast_cuthi_create(stations, n, params[p][0], params[p][1]);
        if (!model) return 1;
        printf("s=%g alpha=%g\n", params[p][0], params[p][1]);
        for (int q = 0; q < 3; q++) {
            printf("  cuthi(%g, %g) = %.10f\n", queries[q][0], queries[q][1],
                   fast_cuthi_interpolate(model, queries[q][0], queries[q][1]));
        }
        printf("  cv R2 = %.10f\n", fast_cuthi_cross_validation(model));
        fast_cuthi_free(model);
    }
    return 0;
}
