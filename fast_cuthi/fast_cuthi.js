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
// Usage (works in Node.js and in the browser; stations[i] = [x, y, z]):
//   const model = new FastCuthi(stations, 0.5, 2);
//   const v  = model.interpolate(x, y);
//   const r2 = model.crossValidation();
//   const pred = model.crossValidationPredictions();
//   model.setValues(newZ);   // same stations, new measurements
//
//   const v = fastCuthi(x, y, stations, 0.5, 2);   // one-shot, same call as cuthi()
//
// Run the built-in check: node fast_cuthi.js
// Run the sample-data example: node fast_cuthi.js stations.csv

const TINY = 1e-250; // below this, fold the product into logs to avoid underflow

class FastCuthi {
  constructor(stations, s = 0.5, alpha = 2) {
    const n = stations.length;
    this.n = n;
    this.s = s;
    this.alpha = alpha;
    this.xs = new Float64Array(n);
    this.ys = new Float64Array(n);
    this.zs = new Float64Array(n);
    this.d2 = new Float64Array(n * n);   // station-to-station distance^2
    this.h = new Float64Array(n * n);    // 1/(4*distance), 0 for itself and duplicates
    this.skipScale = new Float64Array(n); // 2^(number of skipped pairs in the row)
    this.r2 = new Float64Array(n);        // scratch
    this.isr = new Float64Array(n);       // scratch
    for (let i = 0; i < n; i++) {
      this.xs[i] = stations[i][0];
      this.ys[i] = stations[i][1];
      this.zs[i] = stations[i][2];
    }
    for (let k = 0; k < n; k++) {
      let scale = 1.0;
      for (let j = 0; j < n; j++) {
        const dx = this.xs[k] - this.xs[j];
        const dy = this.ys[k] - this.ys[j];
        const dd = dx * dx + dy * dy;
        this.d2[k * n + j] = dd;
        if (dd > 0) {
          this.h[k * n + j] = 0.25 / Math.sqrt(dd);
        } else {
          this.h[k * n + j] = 0.0; // factor becomes exactly 0.5; undone by skipScale
          scale *= 2.0;
        }
      }
      this.skipScale[k] = scale;
    }
  }

  setValues(values) {
    if (values.length !== this.n) throw new Error("wrong number of values");
    this.zs.set(values);
  }

  interpolate(x, y) {
    return this._eval(x, y, -1);
  }

  // Leave-one-out predictions: element i is the value at station i
  // estimated from all the other stations.
  crossValidationPredictions() {
    const out = new Array(this.n);
    for (let i = 0; i < this.n; i++) out[i] = this._eval(this.xs[i], this.ys[i], i);
    return out;
  }

  // Leave-one-out coefficient of determination (R^2).
  crossValidation() {
    const { n, zs } = this;
    let mean = 0;
    for (let i = 0; i < n; i++) mean += zs[i];
    mean /= n;
    let ssRes = 0, ssTot = 0;
    for (let i = 0; i < n; i++) {
      const pred = this._eval(this.xs[i], this.ys[i], i);
      ssRes += (zs[i] - pred) ** 2;
      ssTot += (zs[i] - mean) ** 2;
    }
    return 1 - ssRes / ssTot;
  }

  // If exclude >= 0, that station is left out (cross-validation).
  _eval(x, y, exclude) {
    const { n, s, alpha, xs, ys, zs, d2, h, skipScale, r2, isr } = this;
    for (let i = 0; i < n; i++) {
      const dx = xs[i] - x, dy = ys[i] - y;
      r2[i] = dx * dx + dy * dy;
    }
    if (exclude >= 0) r2[exclude] = 1.0; // placeholder; this station is skipped
    for (let i = 0; i < n; i++) {
      if (r2[i] === 0 && i !== exclude) return zs[i];
    }
    for (let i = 0; i < n; i++) isr[i] = 1 / Math.sqrt(r2[i]);
    let extra = 1.0;
    if (exclude >= 0) {
      isr[exclude] = 0.0; // its factor becomes exactly 0.5 ...
      extra = 2.0;        // ... and is undone here
    }

    let num = 0, den = 0;
    for (let k = 0; k < n; k++) {
      if (k === exclude) continue;
      let w = alpha === 2 ? 1 / r2[k] : alpha === 0 ? 1 : Math.pow(r2[k], -alpha / 2);
      if (s !== 0) {
        const row = k * n;
        const rk = r2[k];
        let p = 1.0, logp = 0.0;
        for (let j = 0; j < n; j++) {
          // (1 + cos(angle at station j between station k and the point)) / 2
          let f = (d2[row + j] + r2[j] - rk) * h[row + j] * isr[j] + 0.5;
          if (f < 0) f = 0;
          else if (f > 1) f = 1;
          p *= f;
          if (p < TINY) {
            if (p === 0) break; // fully hidden
            logp += Math.log(p);
            p = 1.0;
          }
        }
        if (p === 0) w = 0;
        else if (logp === 0) w *= Math.pow(p * skipScale[k] * extra, s);
        else w *= Math.exp(s * (logp + Math.log(p * skipScale[k] * extra)));
      }
      num += w * zs[k];
      den += w;
    }
    return num / den;
  }
}

// One-shot call with the same arguments as the original cuthi().
// For many points, build FastCuthi once and reuse it.
function fastCuthi(x, y, stations, s = 0.5, alpha = 2) {
  return new FastCuthi(stations, s, alpha).interpolate(x, y);
}

if (typeof module !== "undefined" && module.exports) {
  module.exports = { FastCuthi, fastCuthi };
}

// Example - runs when called directly with Node.js.
// Example with sample_data/stations.csv (columns name,x,y,value): CUTHI against IDW (s = 0).
function sampleExample(path) {
  const lines = require("fs").readFileSync(path, "utf8").trim().split(/\r?\n/).slice(1);
  const stations = lines.map((line) => line.split(",").slice(1, 4).map(Number));
  const cuthi = new FastCuthi(stations, 0.5, 2);
  const idw = new FastCuthi(stations, 0, 2); // s = 0 is plain IDW
  console.log("Temperature at x=700000, y=3500000:");
  console.log(`  CUTHI ${cuthi.interpolate(700000, 3500000).toFixed(2)}  IDW ${idw.interpolate(700000, 3500000).toFixed(2)}`);
  console.log("Leave-one-out cross-validation:");
  for (const [name, model] of [["CUTHI", cuthi], ["IDW", idw]]) {
    const pred = model.crossValidationPredictions();
    const z = stations.map((st) => st[2]);
    const n = z.length;
    const mean = z.reduce((a, b) => a + b, 0) / n;
    let ssRes = 0, ssTot = 0, absSum = 0;
    for (let i = 0; i < n; i++) {
      const e = z[i] - pred[i];
      ssRes += e * e;
      absSum += Math.abs(e);
      ssTot += (z[i] - mean) * (z[i] - mean);
    }
    console.log(`  ${name.padEnd(5)} R2 ${(1 - ssRes / ssTot).toFixed(3)}  RMSE ${Math.sqrt(ssRes / n).toFixed(3)}  MAE ${(absSum / n).toFixed(3)}`);
  }
}

if (typeof require !== "undefined" && typeof module !== "undefined" && require.main === module && process.argv.length > 2) {
  sampleExample(process.argv[2]); // node fast_cuthi.js stations.csv
} else if (typeof require !== "undefined" && typeof module !== "undefined" && require.main === module) {
  // Same test stations in every language version, so the outputs can be compared.
  const n = 60;
  const stations = [];
  for (let i = 0; i < n; i++) {
    const x = 200 * ((0.7548776662 * (i + 1)) % 1) - 50;
    const y = 200 * ((0.569840291 * (i + 1)) % 1) - 50;
    stations.push([x, y, y * y - x * x]);
  }
  for (const [s, alpha] of [[0.5, 2], [1, 0]]) {
    const model = new FastCuthi(stations, s, alpha);
    console.log(`s=${s} alpha=${alpha}`);
    for (const [qx, qy] of [[0, 0], [37.5, -12.25], [120, 80]]) {
      console.log(`  cuthi(${qx}, ${qy}) = ${model.interpolate(qx, qy).toFixed(10)}`);
    }
    console.log(`  cv R2 = ${model.crossValidation().toFixed(10)}`);
  }
}
