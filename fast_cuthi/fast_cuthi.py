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
    model.set_values(new_z)                       # same stations, new measurements

    value = fast_cuthi(x, y, stations, s=0.5, alpha=2)   # one-shot, same call as cuthi()
"""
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

    def interpolate_many(self, points):
        points = np.asarray(points, dtype=np.float64)
        return np.array([self.interpolate(px, py) for px, py in points])

    def cross_validation(self):
        """Leave-one-out coefficient of determination (R^2)."""
        pred = np.empty(self.n)
        for i in range(self.n):
            w, idx = self._weights(self.xs[i], self.ys[i], exclude=i)
            pred[i] = self.zs[idx] if idx >= 0 else np.dot(self.zs, w) / w.sum()
        ss_res = np.sum((self.zs - pred) ** 2)
        ss_tot = np.sum((self.zs - self.zs.mean()) ** 2)
        return 1.0 - ss_res / ss_tot


def fast_cuthi(x, y, stations, s=0.5, alpha=2):
    """One-shot call with the same arguments as the original cuthi().
    For many points, build FastCuthi once and reuse it."""
    return FastCuthi(stations, s, alpha).interpolate(x, y)


if __name__ == "__main__":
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
