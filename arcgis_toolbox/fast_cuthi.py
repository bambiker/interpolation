"""
Fast CUTHI - "Clusters Unifying Through Hiding" Interpolation, optimized.

Gives the same results as the original cuthi() (to floating-point rounding),
but much faster:
  * station-to-station geometry is computed once, not on every query;
  * the double loop over stations is a single NumPy matrix operation;
  * the hiding factors are multiplied first and raised to the power s once;
  * leave-one-out cross-validation reuses the same geometry.

Cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting
Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
https://doi.org/10.3390/sci7010030

Usage:
    model = FastCuthi(stations, s=0.5, alpha=2)   # stations: N x 3 array of x, y, z
    value = model(x, y)                           # one point
    grid  = model.interpolate_many(points)        # M x 2 array of x, y
    r2    = model.cross_validation()              # leave-one-out R^2
    stats = model.cross_validation_scores()       # leave-one-out R^2, RMSE, MAE
    model.set_values(new_z)                       # same stations, new measurements

    value = fast_cuthi(x, y, stations, s=0.5, alpha=2)   # one-shot, same call as cuthi()

Run the built-in check: python fast_cuthi.py
Run the sample-data example: python fast_cuthi.py stations.csv
"""
import sys

import numpy as np

_TINY = 1e-250  # below this, a product is folded into logs to avoid underflow


class FastCuthi:
    def __init__(self, stations, s=0.5, alpha=2):
        stations = np.asarray(stations, dtype=np.float64)
        self.xs = stations[:, 0].copy()
        self.ys = stations[:, 1].copy()
        self.zs = stations[:, 2].copy()
        self.n = len(stations)
        self.s = float(s)
        self.alpha = float(alpha)

        dx = self.xs[:, None] - self.xs[None, :]
        dy = self.ys[:, None] - self.ys[None, :]
        self.d2 = dx * dx + dy * dy                 # station-to-station distance^2
        same = self.d2 == 0                         # the station itself and duplicates
        self.h = np.zeros_like(self.d2)             # 1 / (4 * distance)
        self.h[~same] = 0.25 / np.sqrt(self.d2[~same])
        # For skipped pairs h = 0, so their factor is exactly 0.5; undo it with 2^count.
        self.skip_scale = 2.0 ** same.sum(axis=1)

    def set_values(self, zs):
        zs = np.asarray(zs, dtype=np.float64)
        if zs.shape != (self.n,):
            raise ValueError("expected %d values" % self.n)
        self.zs = zs.copy()

    def _weights(self, x, y, exclude=-1):
        """CUTHI weights for point (x, y), or the matching station index if it is a station."""
        dx = self.xs - x
        dy = self.ys - y
        r2 = dx * dx + dy * dy
        if exclude >= 0:
            r2[exclude] = 1.0                       # placeholder; this station gets weight 0
        exact = np.flatnonzero(r2 == 0)
        if exact.size and exact[0] != exclude:
            return None, exact[0]

        w = r2 ** (-self.alpha / 2.0)
        if self.s != 0:
            # factor(k, m) = (1 + cos(angle at m between station k and the point)) / 2
            f = self.d2 + r2[None, :]
            f -= r2[:, None]
            f *= self.h
            f *= 1.0 / np.sqrt(r2)[None, :]
            f += 0.5
            np.clip(f, 0.0, 1.0, out=f)
            if exclude >= 0:
                f[:, exclude] = 1.0
            p = f.prod(axis=1) * self.skip_scale
            hidden = p ** self.s
            low = np.flatnonzero((p < _TINY) & (f.min(axis=1) > 0))
            if low.size:                            # underflowed: redo these rows with logs
                logp = np.log(f[low]).sum(axis=1) + np.log(self.skip_scale[low])
                hidden[low] = np.exp(self.s * logp)
            w *= hidden
        if exclude >= 0:
            w[exclude] = 0.0
        return w, -1

    def interpolate(self, x, y):
        w, idx = self._weights(x, y)
        if idx >= 0:
            return self.zs[idx]
        return float(np.dot(self.zs, w) / w.sum())

    __call__ = interpolate

    def interpolate_many(self, points, max_elements=100_000):
        """Interpolate an M x 2 array of points (for example raster cell centres).
        Points are processed in batches of about max_elements matrix entries
        (8 bytes each), which is much faster than one point at a time."""
        points = np.asarray(points, dtype=np.float64).reshape(-1, 2)
        out = np.empty(len(points))
        batch = max(1, int(max_elements // max(1, self.n * self.n)))
        for start in range(0, len(points), batch):
            out[start:start + batch] = self._batch(points[start:start + batch])
        return out

    def _batch(self, pts):
        dx = self.xs[None, :] - pts[:, 0:1]
        dy = self.ys[None, :] - pts[:, 1:2]
        r2 = dx * dx + dy * dy                      # (B, N)
        exact = r2 == 0
        rows_exact = exact.any(axis=1)
        if rows_exact.any():
            r2[rows_exact] = 1.0                    # placeholder; replaced below
        w = r2 ** (-self.alpha / 2.0)
        if self.s != 0:
            # f[b, k, m] = (1 + cos(angle at m between station k and point b)) / 2
            f = self.d2[None, :, :] + r2[:, None, :]
            f -= r2[:, :, None]
            f *= self.h[None, :, :]
            f *= (1.0 / np.sqrt(r2))[:, None, :]
            f += 0.5
            np.clip(f, 0.0, 1.0, out=f)
            p = f.prod(axis=2) * self.skip_scale[None, :]
            hidden = p ** self.s
            bi, ki = np.nonzero(p < _TINY)
            if bi.size:                             # underflowed: redo with logs
                rows = f[bi, ki]
                ok = rows.min(axis=1) > 0
                if ok.any():
                    logp = np.log(rows[ok]).sum(axis=1) + np.log(self.skip_scale[ki[ok]])
                    hidden[bi[ok], ki[ok]] = np.exp(self.s * logp)
            w *= hidden
        res = (w @ self.zs) / w.sum(axis=1)
        if rows_exact.any():
            res[rows_exact] = self.zs[exact[rows_exact].argmax(axis=1)]
        return res

    def cross_validation_predictions(self):
        """Leave-one-out predictions: the value at each station, interpolated
        from all the other stations."""
        pred = np.empty(self.n)
        for i in range(self.n):
            w, idx = self._weights(self.xs[i], self.ys[i], exclude=i)
            pred[i] = self.zs[idx] if idx >= 0 else np.dot(self.zs, w) / w.sum()
        return pred

    def cross_validation_scores(self):
        """Leave-one-out R^2, RMSE and MAE (RMSE and MAE are in the data's units)."""
        pred = self.cross_validation_predictions()
        err = pred - self.zs
        ss_tot = np.sum((self.zs - self.zs.mean()) ** 2)
        return {
            "r2": 1.0 - np.sum(err ** 2) / ss_tot if ss_tot > 0 else float("nan"),
            "rmse": float(np.sqrt(np.mean(err ** 2))),
            "mae": float(np.mean(np.abs(err))),
        }

    def cross_validation(self):
        """Leave-one-out coefficient of determination (R^2)."""
        return self.cross_validation_scores()["r2"]


def fast_cuthi(x, y, stations, s=0.5, alpha=2):
    """One-shot call with the same arguments as the original cuthi().
    For many points, build FastCuthi once and reuse it."""
    return FastCuthi(stations, s, alpha).interpolate(x, y)


def _sample_example(path):
    """Example with sample_data/stations.csv (columns name,x,y,value): CUTHI against IDW."""
    stations = np.loadtxt(path, delimiter=",", skiprows=1, usecols=(1, 2, 3))
    cuthi = FastCuthi(stations, s=0.5, alpha=2)
    idw = FastCuthi(stations, s=0, alpha=2)  # s = 0 is plain IDW
    print("Temperature at x=700000, y=3500000:")
    print("  CUTHI %.2f  IDW %.2f" % (cuthi(700000, 3500000), idw(700000, 3500000)))
    print("Leave-one-out cross-validation:")
    for name, model in (("CUTHI", cuthi), ("IDW", idw)):
        sc = model.cross_validation_scores()
        print("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f" % (name, sc["r2"], sc["rmse"], sc["mae"]))


if __name__ == "__main__" and len(sys.argv) > 1:
    _sample_example(sys.argv[1])  # python fast_cuthi.py stations.csv
elif __name__ == "__main__":
    # Same test stations in every language version, so the outputs can be compared.
    n = 60
    stations = []
    for i in range(n):
        x = 200 * ((0.7548776662 * (i + 1)) % 1) - 50
        y = 200 * ((0.5698402910 * (i + 1)) % 1) - 50
        stations.append([x, y, y * y - x * x])

    for s, alpha in [(0.5, 2), (1, 0)]:
        model = FastCuthi(stations, s=s, alpha=alpha)
        print(f"s={s:g} alpha={alpha:g}")
        for qx, qy in [(0, 0), (37.5, -12.25), (120, 80)]:
            print(f"  cuthi({qx:g}, {qy:g}) = {model(qx, qy):.10f}")
        print(f"  cv R2 = {model.cross_validation():.10f}")
