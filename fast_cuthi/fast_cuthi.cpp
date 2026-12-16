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
//   FastCuthi model(stations, 0.5, 2);
//   double v  = model.interpolate(x, y);
//   double r2 = model.crossValidation();
//   std::vector<double> pred = model.crossValidationPredictions();
//   model.setValues(newZ);   // same stations, new measurements
//
//   double v = fastCuthi(x, y, stations, 0.5, 2);   // one-shot, same call as cuthi()
//
// A model keeps scratch buffers: use one model per thread.
// Compile: g++ -O2 -std=c++17 fast_cuthi.cpp -o fast_cuthi
// Run the built-in check: ./fast_cuthi
// Run the sample-data example: ./fast_cuthi stations.csv
#include <cmath>
#include <cstdio>
#include <fstream>
#include <sstream>
#include <string>
#include <stdexcept>
#include <vector>

struct Station {
    double x, y, z;
};

class FastCuthi {
public:
    FastCuthi(const std::vector<Station>& stations, double s = 0.5, double alpha = 2)
        : n_(stations.size()), s_(s), alpha_(alpha),
          xs_(n_), ys_(n_), zs_(n_), d2_(n_ * n_), h_(n_ * n_), skipScale_(n_),
          r2_(n_), isr_(n_) {
        for (size_t i = 0; i < n_; i++) {
            xs_[i] = stations[i].x;
            ys_[i] = stations[i].y;
            zs_[i] = stations[i].z;
        }
        for (size_t k = 0; k < n_; k++) {
            double scale = 1.0;
            for (size_t j = 0; j < n_; j++) {
                double dx = xs_[k] - xs_[j], dy = ys_[k] - ys_[j];
                double d2 = dx * dx + dy * dy;
                d2_[k * n_ + j] = d2;
                if (d2 > 0) {
                    h_[k * n_ + j] = 0.25 / std::sqrt(d2);
                } else {
                    h_[k * n_ + j] = 0.0;  // factor becomes exactly 0.5; undone by skipScale
                    scale *= 2.0;
                }
            }
            skipScale_[k] = scale;
        }
    }

    void setValues(const std::vector<double>& zs) {
        if (zs.size() != n_) throw std::invalid_argument("wrong number of values");
        zs_ = zs;
    }

    double interpolate(double x, double y) { return eval(x, y, -1); }

    // Leave-one-out predictions: element i is the value at station i
    // estimated from all the other stations.
    std::vector<double> crossValidationPredictions() {
        std::vector<double> out(n_);
        for (size_t i = 0; i < n_; i++) out[i] = eval(xs_[i], ys_[i], (long)i);
        return out;
    }

    // Leave-one-out coefficient of determination (R^2).
    double crossValidation() {
        double mean = 0.0, ssRes = 0.0, ssTot = 0.0;
        for (double z : zs_) mean += z;
        mean /= n_;
        for (size_t i = 0; i < n_; i++) {
            double pred = eval(xs_[i], ys_[i], (long)i);
            ssRes += (zs_[i] - pred) * (zs_[i] - pred);
            ssTot += (zs_[i] - mean) * (zs_[i] - mean);
        }
        return 1.0 - ssRes / ssTot;
    }

private:
    static constexpr double kTiny = 1e-250;  // below this, fold the product into logs

    size_t n_;
    double s_, alpha_;
    std::vector<double> xs_, ys_, zs_;
    std::vector<double> d2_;         // n*n station-to-station distance^2
    std::vector<double> h_;          // n*n 1/(4*distance), 0 for itself and duplicates
    std::vector<double> skipScale_;  // 2^(number of skipped pairs in the row)
    std::vector<double> r2_, isr_;   // scratch

    // If exclude >= 0, that station is left out (cross-validation).
    double eval(double x, double y, long exclude) {
        for (size_t i = 0; i < n_; i++) {
            double dx = xs_[i] - x, dy = ys_[i] - y;
            r2_[i] = dx * dx + dy * dy;
        }
        if (exclude >= 0) r2_[exclude] = 1.0;  // placeholder; this station is skipped
        for (size_t i = 0; i < n_; i++) {
            if (r2_[i] == 0 && (long)i != exclude) return zs_[i];
        }
        for (size_t i = 0; i < n_; i++) isr_[i] = 1.0 / std::sqrt(r2_[i]);
        double extra = 1.0;
        if (exclude >= 0) {
            isr_[exclude] = 0.0;  // its factor becomes exactly 0.5 ...
            extra = 2.0;          // ... and is undone here
        }

        double num = 0.0, den = 0.0;
        for (size_t k = 0; k < n_; k++) {
            if ((long)k == exclude) continue;
            double w = alpha_ == 2.0 ? 1.0 / r2_[k]
                     : alpha_ == 0.0 ? 1.0
                     : std::pow(r2_[k], -alpha_ / 2.0);
            if (s_ != 0) {
                const double* d2k = &d2_[k * n_];
                const double* hk = &h_[k * n_];
                const double rk = r2_[k];
                double p = 1.0, logp = 0.0;
                for (size_t j = 0; j < n_; j++) {
                    // (1 + cos(angle at station j between station k and the point)) / 2
                    double f = (d2k[j] + r2_[j] - rk) * hk[j] * isr_[j] + 0.5;
                    if (f < 0.0) f = 0.0;
                    else if (f > 1.0) f = 1.0;
                    p *= f;
                    if (p < kTiny) {
                        if (p == 0.0) break;  // fully hidden
                        logp += std::log(p);
                        p = 1.0;
                    }
                }
                if (p == 0.0) w = 0.0;
                else if (logp == 0.0) w *= std::pow(p * skipScale_[k] * extra, s_);
                else w *= std::exp(s_ * (logp + std::log(p * skipScale_[k] * extra)));
            }
            num += w * zs_[k];
            den += w;
        }
        return num / den;
    }
};

// One-shot call with the same arguments as the original cuthi().
// For many points, build FastCuthi once and reuse it.
double fastCuthi(double x, double y, const std::vector<Station>& stations,
                 double s = 0.5, double alpha = 2) {
    return FastCuthi(stations, s, alpha).interpolate(x, y);
}

// Reads a CSV with a header line and columns name,x,y,value (like sample_data/stations.csv).
std::vector<Station> readCsv(const std::string& path) {
    std::ifstream file(path);
    if (!file) throw std::runtime_error("cannot open " + path);
    std::vector<Station> stations;
    std::string line;
    std::getline(file, line);  // header
    while (std::getline(file, line)) {
        std::stringstream row(line);
        std::string name, x, y, z;
        if (std::getline(row, name, ',') && std::getline(row, x, ',') &&
            std::getline(row, y, ',') && std::getline(row, z, ','))
            stations.push_back({std::stod(x), std::stod(y), std::stod(z)});
    }
    return stations;
}

// Prints R2, RMSE and MAE of the leave-one-out predictions.
void printScores(const char* name, FastCuthi& model, const std::vector<Station>& st) {
    std::vector<double> pred = model.crossValidationPredictions();
    size_t n = st.size();
    double mean = 0, ssRes = 0, ssTot = 0, absSum = 0;
    for (auto& s : st) mean += s.z;
    mean /= n;
    for (size_t i = 0; i < n; i++) {
        double e = st[i].z - pred[i];
        ssRes += e * e;
        absSum += std::fabs(e);
        ssTot += (st[i].z - mean) * (st[i].z - mean);
    }
    std::printf("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f\n", name,
                1 - ssRes / ssTot, std::sqrt(ssRes / n), absSum / n);
}

// Example with sample_data/stations.csv: CUTHI against IDW (s = 0).
int sampleExample(const std::string& path) {
    std::vector<Station> stations = readCsv(path);
    FastCuthi cuthi(stations, 0.5, 2);
    FastCuthi idw(stations, 0, 2);  // s = 0 is plain IDW
    std::printf("Temperature at x=700000, y=3500000:\n");
    std::printf("  CUTHI %.2f  IDW %.2f\n", cuthi.interpolate(700000, 3500000),
                idw.interpolate(700000, 3500000));
    std::printf("Leave-one-out cross-validation:\n");
    printScores("CUTHI", cuthi, stations);
    printScores("IDW", idw, stations);
    return 0;
}

int main(int argc, char** argv) {
    if (argc > 1) return sampleExample(argv[1]);  // ./fast_cuthi stations.csv

    // Same test stations in every language version, so the outputs can be compared.
    const int n = 60;
    std::vector<Station> stations;
    for (int i = 0; i < n; i++) {
        double x = 200 * std::fmod(0.7548776662 * (i + 1), 1.0) - 50;
        double y = 200 * std::fmod(0.5698402910 * (i + 1), 1.0) - 50;
        stations.push_back({x, y, y * y - x * x});
    }

    const double params[2][2] = {{0.5, 2}, {1, 0}};
    const double queries[3][2] = {{0, 0}, {37.5, -12.25}, {120, 80}};
    for (auto& p : params) {
        FastCuthi model(stations, p[0], p[1]);
        std::printf("s=%g alpha=%g\n", p[0], p[1]);
        for (auto& q : queries) {
            std::printf("  cuthi(%g, %g) = %.10f\n", q[0], q[1], model.interpolate(q[0], q[1]));
        }
        std::printf("  cv R2 = %.10f\n", model.crossValidation());
    }
    return 0;
}
