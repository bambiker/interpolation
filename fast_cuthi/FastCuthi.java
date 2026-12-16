// Fast CUTHI - "Clusters Unifying Through Hiding" Interpolation, optimized.
//
// Gives the same results as the original cuthi() (to floating-point rounding),
// but much faster:
//   - station-to-station geometry is computed once, not on every query;
//   - no sqrt or division in the inner loop;
//   - the hiding factors are multiplied first and raised to the power s once;
//   - a station is dropped as soon as it is fully hidden;
//   - leave-one-out cross-validation reuses the same geometry.
//
// Cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting
// Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
// https://doi.org/10.3390/sci7010030
//
// Usage (stations[i] = {x, y, z}):
//   FastCuthi model = new FastCuthi(stations, 0.5, 2);
//   double v  = model.interpolate(x, y);
//   double r2 = model.crossValidation();
//   double[] pred = model.crossValidationPredictions();
//   model.setValues(newZ);   // same stations, new measurements
//
//   double v = FastCuthi.fastCuthi(x, y, stations, 0.5, 2);   // one-shot
//
// A model keeps scratch buffers: use one model per thread.
// Compile and run: javac FastCuthi.java && java FastCuthi
// Run the sample-data example: java FastCuthi stations.csv
public class FastCuthi {

    private static final double TINY = 1e-250; // below this, fold the product into logs

    private final int n;
    private final double s, alpha;
    private final double[] xs, ys, zs;
    private final double[] d2;        // n*n station-to-station distance^2
    private final double[] h;         // n*n 1/(4*distance), 0 for itself and duplicates
    private final double[] skipScale; // 2^(number of skipped pairs in the row)
    private final double[] r2, isr;   // scratch

    public FastCuthi(double[][] stations, double s, double alpha) {
        this.n = stations.length;
        this.s = s;
        this.alpha = alpha;
        xs = new double[n];
        ys = new double[n];
        zs = new double[n];
        d2 = new double[n * n];
        h = new double[n * n];
        skipScale = new double[n];
        r2 = new double[n];
        isr = new double[n];
        for (int i = 0; i < n; i++) {
            xs[i] = stations[i][0];
            ys[i] = stations[i][1];
            zs[i] = stations[i][2];
        }
        for (int k = 0; k < n; k++) {
            double scale = 1.0;
            for (int j = 0; j < n; j++) {
                double dx = xs[k] - xs[j], dy = ys[k] - ys[j];
                double dd = dx * dx + dy * dy;
                d2[k * n + j] = dd;
                if (dd > 0) {
                    h[k * n + j] = 0.25 / Math.sqrt(dd);
                } else {
                    h[k * n + j] = 0.0; // factor becomes exactly 0.5; undone by skipScale
                    scale *= 2.0;
                }
            }
            skipScale[k] = scale;
        }
    }

    public void setValues(double[] values) {
        if (values.length != n) throw new IllegalArgumentException("wrong number of values");
        System.arraycopy(values, 0, zs, 0, n);
    }

    public double interpolate(double x, double y) {
        return eval(x, y, -1);
    }

    // Leave-one-out predictions: element i is the value at station i
    // estimated from all the other stations.
    public double[] crossValidationPredictions() {
        double[] out = new double[n];
        for (int i = 0; i < n; i++) out[i] = eval(xs[i], ys[i], i);
        return out;
    }

    // Leave-one-out coefficient of determination (R^2).
    public double crossValidation() {
        double mean = 0.0, ssRes = 0.0, ssTot = 0.0;
        for (double z : zs) mean += z;
        mean /= n;
        for (int i = 0; i < n; i++) {
            double pred = eval(xs[i], ys[i], i);
            ssRes += (zs[i] - pred) * (zs[i] - pred);
            ssTot += (zs[i] - mean) * (zs[i] - mean);
        }
        return 1.0 - ssRes / ssTot;
    }

    // If exclude >= 0, that station is left out (cross-validation).
    private double eval(double x, double y, int exclude) {
        for (int i = 0; i < n; i++) {
            double dx = xs[i] - x, dy = ys[i] - y;
            r2[i] = dx * dx + dy * dy;
        }
        if (exclude >= 0) r2[exclude] = 1.0; // placeholder; this station is skipped
        for (int i = 0; i < n; i++) {
            if (r2[i] == 0 && i != exclude) return zs[i];
        }
        for (int i = 0; i < n; i++) isr[i] = 1.0 / Math.sqrt(r2[i]);
        double extra = 1.0;
        if (exclude >= 0) {
            isr[exclude] = 0.0; // its factor becomes exactly 0.5 ...
            extra = 2.0;        // ... and is undone here
        }

        double num = 0.0, den = 0.0;
        for (int k = 0; k < n; k++) {
            if (k == exclude) continue;
            double w = alpha == 2.0 ? 1.0 / r2[k]
                     : alpha == 0.0 ? 1.0
                     : Math.pow(r2[k], -alpha / 2.0);
            if (s != 0) {
                final int row = k * n;
                final double rk = r2[k];
                double p = 1.0, logp = 0.0;
                for (int j = 0; j < n; j++) {
                    // (1 + cos(angle at station j between station k and the point)) / 2
                    double f = (d2[row + j] + r2[j] - rk) * h[row + j] * isr[j] + 0.5;
                    if (f < 0.0) f = 0.0;
                    else if (f > 1.0) f = 1.0;
                    p *= f;
                    if (p < TINY) {
                        if (p == 0.0) break; // fully hidden
                        logp += Math.log(p);
                        p = 1.0;
                    }
                }
                if (p == 0.0) w = 0.0;
                else if (logp == 0.0) w *= Math.pow(p * skipScale[k] * extra, s);
                else w *= Math.exp(s * (logp + Math.log(p * skipScale[k] * extra)));
            }
            num += w * zs[k];
            den += w;
        }
        return num / den;
    }

    // One-shot call with the same arguments as the original cuthi().
    // For many points, build FastCuthi once and reuse it.
    public static double fastCuthi(double x, double y, double[][] stations, double s, double alpha) {
        return new FastCuthi(stations, s, alpha).interpolate(x, y);
    }

    // Reads a CSV with a header line and columns name,x,y,value (like sample_data/stations.csv).
    static double[][] readCsv(String path) throws java.io.IOException {
        java.util.List<String> lines = java.nio.file.Files.readAllLines(java.nio.file.Paths.get(path));
        java.util.List<double[]> rows = new java.util.ArrayList<>();
        for (String line : lines.subList(1, lines.size())) {
            String[] c = line.trim().split(",");
            if (c.length < 4) continue;
            rows.add(new double[] {Double.parseDouble(c[1]), Double.parseDouble(c[2]),
                    Double.parseDouble(c[3])});
        }
        return rows.toArray(new double[0][]);
    }

    // Prints R2, RMSE and MAE of the leave-one-out predictions.
    static void printScores(String name, FastCuthi model, double[][] stations) {
        double[] pred = model.crossValidationPredictions();
        int n = stations.length;
        double mean = 0, ssRes = 0, ssTot = 0, absSum = 0;
        for (double[] st : stations) mean += st[2];
        mean /= n;
        for (int i = 0; i < n; i++) {
            double e = stations[i][2] - pred[i];
            ssRes += e * e;
            absSum += Math.abs(e);
            ssTot += (stations[i][2] - mean) * (stations[i][2] - mean);
        }
        System.out.printf(java.util.Locale.ROOT, "  %-5s R2 %.3f  RMSE %.3f  MAE %.3f%n", name,
                1 - ssRes / ssTot, Math.sqrt(ssRes / n), absSum / n);
    }

    // Example with sample_data/stations.csv: CUTHI against IDW (s = 0).
    static void sampleExample(String path) throws java.io.IOException {
        double[][] stations = readCsv(path);
        FastCuthi cuthi = new FastCuthi(stations, 0.5, 2);
        FastCuthi idw = new FastCuthi(stations, 0, 2); // s = 0 is plain IDW
        System.out.println("Temperature at x=700000, y=3500000:");
        System.out.printf(java.util.Locale.ROOT, "  CUTHI %.2f  IDW %.2f%n",
                cuthi.interpolate(700000, 3500000), idw.interpolate(700000, 3500000));
        System.out.println("Leave-one-out cross-validation:");
        printScores("CUTHI", cuthi, stations);
        printScores("IDW", idw, stations);
    }

    public static void main(String[] args) throws java.io.IOException {
        if (args.length > 0) { // java FastCuthi stations.csv
            sampleExample(args[0]);
            return;
        }
        // Same test stations in every language version, so the outputs can be compared.
        int n = 60;
        double[][] stations = new double[n][];
        for (int i = 0; i < n; i++) {
            double x = 200 * ((0.7548776662 * (i + 1)) % 1.0) - 50;
            double y = 200 * ((0.5698402910 * (i + 1)) % 1.0) - 50;
            stations[i] = new double[] {x, y, y * y - x * x};
        }

        double[][] params = {{0.5, 2}, {1, 0}};
        double[][] queries = {{0, 0}, {37.5, -12.25}, {120, 80}};
        for (double[] p : params) {
            FastCuthi model = new FastCuthi(stations, p[0], p[1]);
            System.out.println("s=" + fmt(p[0]) + " alpha=" + fmt(p[1]));
            for (double[] q : queries) {
                System.out.printf("  cuthi(%s, %s) = %.10f%n", fmt(q[0]), fmt(q[1]),
                        model.interpolate(q[0], q[1]));
            }
            System.out.printf("  cv R2 = %.10f%n", model.crossValidation());
        }
    }

    private static String fmt(double v) {
        return v == Math.rint(v) ? String.valueOf((long) v) : String.valueOf(v);
    }
}
