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
// Usage:
//   let mut model = FastCuthi::new(&stations, 0.5, 2.0);
//   let v  = model.interpolate(x, y);
//   let r2 = model.cross_validation();
//   let pred = model.cross_validation_predictions();
//   model.set_values(&new_z);   // same stations, new measurements
//
//   let v = fast_cuthi(x, y, &stations, 0.5, 2.0);   // one-shot, same call as cuthi()
//
// Run the built-in check: rustc -O fast_cuthi.rs && ./fast_cuthi
// Run the sample-data example: ./fast_cuthi stations.csv

#[derive(Clone, Copy, Debug)]
pub struct Station {
    pub x: f64,
    pub y: f64,
    pub z: f64,
}

const TINY: f64 = 1e-250; // below this, fold the product into logs to avoid underflow

pub struct FastCuthi {
    n: usize,
    s: f64,
    alpha: f64,
    xs: Vec<f64>,
    ys: Vec<f64>,
    zs: Vec<f64>,
    d2: Vec<f64>,         // n*n station-to-station distance^2
    h: Vec<f64>,          // n*n 1/(4*distance), 0 for itself and duplicates
    skip_scale: Vec<f64>, // 2^(number of skipped pairs in the row)
    r2: Vec<f64>,         // scratch
    isr: Vec<f64>,        // scratch
}

impl FastCuthi {
    pub fn new(stations: &[Station], s: f64, alpha: f64) -> Self {
        let n = stations.len();
        let xs: Vec<f64> = stations.iter().map(|st| st.x).collect();
        let ys: Vec<f64> = stations.iter().map(|st| st.y).collect();
        let zs: Vec<f64> = stations.iter().map(|st| st.z).collect();
        let mut d2 = vec![0.0; n * n];
        let mut h = vec![0.0; n * n];
        let mut skip_scale = vec![1.0; n];
        for k in 0..n {
            for j in 0..n {
                let dx = xs[k] - xs[j];
                let dy = ys[k] - ys[j];
                let dd = dx * dx + dy * dy;
                d2[k * n + j] = dd;
                if dd > 0.0 {
                    h[k * n + j] = 0.25 / dd.sqrt();
                } else {
                    // h stays 0: the factor becomes exactly 0.5; undone by skip_scale
                    skip_scale[k] *= 2.0;
                }
            }
        }
        FastCuthi { n, s, alpha, xs, ys, zs, d2, h, skip_scale, r2: vec![0.0; n], isr: vec![0.0; n] }
    }

    pub fn set_values(&mut self, values: &[f64]) {
        assert_eq!(values.len(), self.n, "wrong number of values");
        self.zs.copy_from_slice(values);
    }

    pub fn interpolate(&mut self, x: f64, y: f64) -> f64 {
        self.eval(x, y, None)
    }

    /// Leave-one-out predictions: element i is the value at station i
    /// estimated from all the other stations.
    pub fn cross_validation_predictions(&mut self) -> Vec<f64> {
        (0..self.n)
            .map(|i| self.eval(self.xs[i], self.ys[i], Some(i)))
            .collect()
    }

    /// Leave-one-out coefficient of determination (R^2).
    pub fn cross_validation(&mut self) -> f64 {
        let n = self.n;
        let mean = self.zs.iter().sum::<f64>() / n as f64;
        let (mut ss_res, mut ss_tot) = (0.0, 0.0);
        for i in 0..n {
            let pred = self.eval(self.xs[i], self.ys[i], Some(i));
            ss_res += (self.zs[i] - pred).powi(2);
            ss_tot += (self.zs[i] - mean).powi(2);
        }
        1.0 - ss_res / ss_tot
    }

    // If exclude is set, that station is left out (cross-validation).
    fn eval(&mut self, x: f64, y: f64, exclude: Option<usize>) -> f64 {
        let n = self.n;
        for i in 0..n {
            let dx = self.xs[i] - x;
            let dy = self.ys[i] - y;
            self.r2[i] = dx * dx + dy * dy;
        }
        if let Some(e) = exclude {
            self.r2[e] = 1.0; // placeholder; this station is skipped
        }
        for i in 0..n {
            if self.r2[i] == 0.0 && Some(i) != exclude {
                return self.zs[i];
            }
        }
        for i in 0..n {
            self.isr[i] = 1.0 / self.r2[i].sqrt();
        }
        let mut extra = 1.0;
        if let Some(e) = exclude {
            self.isr[e] = 0.0; // its factor becomes exactly 0.5 ...
            extra = 2.0; // ... and is undone here
        }

        let (r2, isr) = (&self.r2, &self.isr);
        let (mut num, mut den) = (0.0, 0.0);
        for k in 0..n {
            if Some(k) == exclude {
                continue;
            }
            let mut w = if self.alpha == 2.0 {
                1.0 / r2[k]
            } else if self.alpha == 0.0 {
                1.0
            } else {
                r2[k].powf(-self.alpha / 2.0)
            };
            if self.s != 0.0 {
                let d2k = &self.d2[k * n..(k + 1) * n];
                let hk = &self.h[k * n..(k + 1) * n];
                let rk = r2[k];
                let (mut p, mut logp) = (1.0f64, 0.0f64);
                for j in 0..n {
                    // (1 + cos(angle at station j between station k and the point)) / 2
                    let f = ((d2k[j] + r2[j] - rk) * hk[j] * isr[j] + 0.5).clamp(0.0, 1.0);
                    p *= f;
                    if p < TINY {
                        if p == 0.0 {
                            break; // fully hidden
                        }
                        logp += p.ln();
                        p = 1.0;
                    }
                }
                let scale = self.skip_scale[k] * extra;
                if p == 0.0 {
                    w = 0.0;
                } else if logp == 0.0 {
                    w *= (p * scale).powf(self.s);
                } else {
                    w *= (self.s * (logp + (p * scale).ln())).exp();
                }
            }
            num += w * self.zs[k];
            den += w;
        }
        num / den
    }
}

/// One-shot call with the same arguments as the original cuthi().
/// For many points, build FastCuthi once and reuse it.
pub fn fast_cuthi(x: f64, y: f64, stations: &[Station], s: f64, alpha: f64) -> f64 {
    FastCuthi::new(stations, s, alpha).interpolate(x, y)
}

/// Reads a CSV with a header line and columns name,x,y,value
/// (like sample_data/stations.csv).
fn read_csv(path: &str) -> Vec<Station> {
    let text = std::fs::read_to_string(path).expect("cannot read the CSV file");
    text.lines()
        .skip(1)
        .filter_map(|line| {
            let c: Vec<f64> = line.trim().split(',').skip(1).filter_map(|v| v.parse().ok()).collect();
            if c.len() >= 3 {
                Some(Station { x: c[0], y: c[1], z: c[2] })
            } else {
                None
            }
        })
        .collect()
}

/// Prints R2, RMSE and MAE of the leave-one-out predictions.
fn print_scores(name: &str, model: &mut FastCuthi, stations: &[Station]) {
    let pred = model.cross_validation_predictions();
    let n = stations.len() as f64;
    let mean = stations.iter().map(|st| st.z).sum::<f64>() / n;
    let (mut ss_res, mut ss_tot, mut abs_sum) = (0.0, 0.0, 0.0);
    for (st, p) in stations.iter().zip(&pred) {
        let e = st.z - p;
        ss_res += e * e;
        abs_sum += e.abs();
        ss_tot += (st.z - mean).powi(2);
    }
    println!(
        "  {:<5} R2 {:.3}  RMSE {:.3}  MAE {:.3}",
        name,
        1.0 - ss_res / ss_tot,
        (ss_res / n).sqrt(),
        abs_sum / n
    );
}

/// Example with sample_data/stations.csv: CUTHI against IDW (s = 0).
fn sample_example(path: &str) {
    let stations = read_csv(path);
    let mut cuthi = FastCuthi::new(&stations, 0.5, 2.0);
    let mut idw = FastCuthi::new(&stations, 0.0, 2.0); // s = 0 is plain IDW
    println!("Temperature at x=700000, y=3500000:");
    println!(
        "  CUTHI {:.2}  IDW {:.2}",
        cuthi.interpolate(700000.0, 3500000.0),
        idw.interpolate(700000.0, 3500000.0)
    );
    println!("Leave-one-out cross-validation:");
    print_scores("CUTHI", &mut cuthi, &stations);
    print_scores("IDW", &mut idw, &stations);
}

fn main() {
    if let Some(path) = std::env::args().nth(1) {
        // ./fast_cuthi stations.csv
        sample_example(&path);
        return;
    }
    // Same test stations in every language version, so the outputs can be compared.
    let n = 60;
    let stations: Vec<Station> = (0..n)
        .map(|i| {
            let x = 200.0 * ((0.7548776662 * (i + 1) as f64) % 1.0) - 50.0;
            let y = 200.0 * ((0.5698402910 * (i + 1) as f64) % 1.0) - 50.0;
            Station { x, y, z: y * y - x * x }
        })
        .collect();
    for (s, alpha) in [(0.5, 2.0), (1.0, 0.0)] {
        let mut model = FastCuthi::new(&stations, s, alpha);
        println!("s={} alpha={}", s, alpha);
        for (qx, qy) in [(0.0, 0.0), (37.5, -12.25), (120.0, 80.0)] {
            println!("  cuthi({}, {}) = {:.10}", qx, qy, model.interpolate(qx, qy));
        }
        println!("  cv R2 = {:.10}", model.cross_validation());
    }
}
