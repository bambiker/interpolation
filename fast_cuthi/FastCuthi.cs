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
//   var model = new FastCuthi(stations, 0.5, 2);
//   double v  = model.Interpolate(x, y);
//   double r2 = model.CrossValidation();
//   double[] pred = model.CrossValidationPredictions();
//   model.SetValues(newZ);   // same stations, new measurements
//
//   double v = FastCuthi.Once(x, y, stations, 0.5, 2);   // one-shot, same call as cuthi()
//
// A model keeps scratch buffers: use one model per thread.
using System;
using System.Globalization;

public class FastCuthi
{
    private const double Tiny = 1e-250; // below this, fold the product into logs

    private readonly int n;
    private readonly double s, alpha;
    private readonly double[] xs, ys, zs;
    private readonly double[] d2;        // n*n station-to-station distance^2
    private readonly double[] h;         // n*n 1/(4*distance), 0 for itself and duplicates
    private readonly double[] skipScale; // 2^(number of skipped pairs in the row)
    private readonly double[] r2, isr;   // scratch

    public FastCuthi(double[][] stations, double s = 0.5, double alpha = 2)
    {
        n = stations.Length;
        this.s = s;
        this.alpha = alpha;
        xs = new double[n]; ys = new double[n]; zs = new double[n];
        d2 = new double[n * n]; h = new double[n * n];
        skipScale = new double[n]; r2 = new double[n]; isr = new double[n];
        for (int i = 0; i < n; i++)
        {
            xs[i] = stations[i][0];
            ys[i] = stations[i][1];
            zs[i] = stations[i][2];
        }
        for (int k = 0; k < n; k++)
        {
            double scale = 1.0;
            for (int j = 0; j < n; j++)
            {
                double dx = xs[k] - xs[j], dy = ys[k] - ys[j];
                double dd = dx * dx + dy * dy;
                d2[k * n + j] = dd;
                if (dd > 0)
                {
                    h[k * n + j] = 0.25 / Math.Sqrt(dd);
                }
                else
                {
                    h[k * n + j] = 0.0; // factor becomes exactly 0.5; undone by skipScale
                    scale *= 2.0;
                }
            }
            skipScale[k] = scale;
        }
    }

    public void SetValues(double[] values)
    {
        if (values.Length != n) throw new ArgumentException("wrong number of values");
        Array.Copy(values, zs, n);
    }

    public double Interpolate(double x, double y) => Eval(x, y, -1);

    // Leave-one-out predictions: element i is the value at station i
    // estimated from all the other stations.
    public double[] CrossValidationPredictions()
    {
        var output = new double[n];
        for (int i = 0; i < n; i++) output[i] = Eval(xs[i], ys[i], i);
        return output;
    }

    // Leave-one-out coefficient of determination (R^2).
    public double CrossValidation()
    {
        double mean = 0.0, ssRes = 0.0, ssTot = 0.0;
        foreach (double z in zs) mean += z;
        mean /= n;
        for (int i = 0; i < n; i++)
        {
            double pred = Eval(xs[i], ys[i], i);
            ssRes += (zs[i] - pred) * (zs[i] - pred);
            ssTot += (zs[i] - mean) * (zs[i] - mean);
        }
        return 1.0 - ssRes / ssTot;
    }

    // If exclude >= 0, that station is left out (cross-validation).
    private double Eval(double x, double y, int exclude)
    {
        for (int i = 0; i < n; i++)
        {
            double dx = xs[i] - x, dy = ys[i] - y;
            r2[i] = dx * dx + dy * dy;
        }
        if (exclude >= 0) r2[exclude] = 1.0; // placeholder; this station is skipped
        for (int i = 0; i < n; i++)
        {
            if (r2[i] == 0 && i != exclude) return zs[i];
        }
        for (int i = 0; i < n; i++) isr[i] = 1.0 / Math.Sqrt(r2[i]);
        double extra = 1.0;
        if (exclude >= 0)
        {
            isr[exclude] = 0.0; // its factor becomes exactly 0.5 ...
            extra = 2.0;        // ... and is undone here
        }

        double num = 0.0, den = 0.0;
        for (int k = 0; k < n; k++)
        {
            if (k == exclude) continue;
            double w = alpha == 2.0 ? 1.0 / r2[k]
                     : alpha == 0.0 ? 1.0
                     : Math.Pow(r2[k], -alpha / 2.0);
            if (s != 0)
            {
                int row = k * n;
                double rk = r2[k];
                double p = 1.0, logp = 0.0;
                for (int j = 0; j < n; j++)
                {
                    // (1 + cos(angle at station j between station k and the point)) / 2
                    double f = (d2[row + j] + r2[j] - rk) * h[row + j] * isr[j] + 0.5;
                    if (f < 0.0) f = 0.0;
                    else if (f > 1.0) f = 1.0;
                    p *= f;
                    if (p < Tiny)
                    {
                        if (p == 0.0) break; // fully hidden
                        logp += Math.Log(p);
                        p = 1.0;
                    }
                }
                if (p == 0.0) w = 0.0;
                else if (logp == 0.0) w *= Math.Pow(p * skipScale[k] * extra, s);
                else w *= Math.Exp(s * (logp + Math.Log(p * skipScale[k] * extra)));
            }
            num += w * zs[k];
            den += w;
        }
        return num / den;
    }

    // One-shot call with the same arguments as the original cuthi().
    // For many points, build FastCuthi once and reuse it.
    public static double Once(double x, double y, double[][] stations, double s = 0.5, double alpha = 2)
        => new FastCuthi(stations, s, alpha).Interpolate(x, y);

    // Reads a CSV with a header line and columns name,x,y,value (like sample_data/stations.csv).
    static double[][] ReadCsv(string path)
    {
        var rows = new System.Collections.Generic.List<double[]>();
        foreach (string line in System.Linq.Enumerable.Skip(System.IO.File.ReadLines(path), 1))
        {
            string[] c = line.Trim().Split(',');
            if (c.Length < 4) continue;
            rows.Add(new[] { double.Parse(c[1]), double.Parse(c[2]), double.Parse(c[3]) });
        }
        return rows.ToArray();
    }

    // Prints R2, RMSE and MAE of the leave-one-out predictions.
    static void PrintScores(string name, FastCuthi model, double[][] stations)
    {
        double[] pred = model.CrossValidationPredictions();
        int n = stations.Length;
        double mean = 0, ssRes = 0, ssTot = 0, absSum = 0;
        foreach (var st in stations) mean += st[2];
        mean /= n;
        for (int i = 0; i < n; i++)
        {
            double e = stations[i][2] - pred[i];
            ssRes += e * e;
            absSum += Math.Abs(e);
            ssTot += (stations[i][2] - mean) * (stations[i][2] - mean);
        }
        Console.WriteLine($"  {name,-5} R2 {1 - ssRes / ssTot:F3}  RMSE {Math.Sqrt(ssRes / n):F3}  MAE {absSum / n:F3}");
    }

    // Example with sample_data/stations.csv: CUTHI against IDW (s = 0).
    static void SampleExample(string path)
    {
        double[][] stations = ReadCsv(path);
        var cuthi = new FastCuthi(stations, 0.5, 2);
        var idw = new FastCuthi(stations, 0, 2); // s = 0 is plain IDW
        Console.WriteLine("Temperature at x=700000, y=3500000:");
        Console.WriteLine($"  CUTHI {cuthi.Interpolate(700000, 3500000):F2}  IDW {idw.Interpolate(700000, 3500000):F2}");
        Console.WriteLine("Leave-one-out cross-validation:");
        PrintScores("CUTHI", cuthi, stations);
        PrintScores("IDW", idw, stations);
    }

    public static void Main(string[] args)
    {
        CultureInfo.CurrentCulture = CultureInfo.InvariantCulture;
        if (args.Length > 0) // dotnet run -- stations.csv
        {
            SampleExample(args[0]);
            return;
        }
        // Same test stations in every language version, so the outputs can be compared.
        int n = 60;
        var stations = new double[n][];
        for (int i = 0; i < n; i++)
        {
            double x = 200 * ((0.7548776662 * (i + 1)) % 1.0) - 50;
            double y = 200 * ((0.5698402910 * (i + 1)) % 1.0) - 50;
            stations[i] = new[] { x, y, y * y - x * x };
        }
        double[][] parameters = { new[] { 0.5, 2.0 }, new[] { 1.0, 0.0 } };
        double[][] queries = { new[] { 0.0, 0.0 }, new[] { 37.5, -12.25 }, new[] { 120.0, 80.0 } };
        foreach (var p in parameters)
        {
            var model = new FastCuthi(stations, p[0], p[1]);
            Console.WriteLine($"s={p[0]} alpha={p[1]}");
            foreach (var q in queries)
            {
                Console.WriteLine($"  cuthi({q[0]}, {q[1]}) = {model.Interpolate(q[0], q[1]):F10}");
            }
            Console.WriteLine($"  cv R2 = {model.CrossValidation():F10}");
        }
    }
}
