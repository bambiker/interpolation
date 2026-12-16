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
//
//	model := NewFastCuthi(stations, 0.5, 2)
//	v  := model.Interpolate(x, y)
//	r2 := model.CrossValidation()
//	pred := model.CrossValidationPredictions()
//	model.SetValues(newZ) // same stations, new measurements
//
//	v := FastCuthiOnce(x, y, stations, 0.5, 2) // one-shot, same call as cuthi()
//
// A model keeps scratch buffers: use one model per goroutine.
// Run the built-in check: go run fast_cuthi.go
// Run the sample-data example: go run fast_cuthi.go stations.csv
package main

import (
	"encoding/csv"
	"fmt"
	"math"
	"os"
	"strconv"
)

type Station struct {
	X, Y, Z float64
}

const tiny = 1e-250 // below this, fold the product into logs to avoid underflow

type FastCuthi struct {
	n         int
	s, alpha  float64
	xs, ys    []float64
	zs        []float64
	d2        []float64 // n*n station-to-station distance^2
	h         []float64 // n*n 1/(4*distance), 0 for itself and duplicates
	skipScale []float64 // 2^(number of skipped pairs in the row)
	r2, isr   []float64 // scratch
}

func NewFastCuthi(stations []Station, s, alpha float64) *FastCuthi {
	n := len(stations)
	m := &FastCuthi{
		n: n, s: s, alpha: alpha,
		xs: make([]float64, n), ys: make([]float64, n), zs: make([]float64, n),
		d2: make([]float64, n*n), h: make([]float64, n*n), skipScale: make([]float64, n),
		r2: make([]float64, n), isr: make([]float64, n),
	}
	for i, st := range stations {
		m.xs[i], m.ys[i], m.zs[i] = st.X, st.Y, st.Z
	}
	for k := 0; k < n; k++ {
		scale := 1.0
		for j := 0; j < n; j++ {
			dx, dy := m.xs[k]-m.xs[j], m.ys[k]-m.ys[j]
			dd := dx*dx + dy*dy
			m.d2[k*n+j] = dd
			if dd > 0 {
				m.h[k*n+j] = 0.25 / math.Sqrt(dd)
			} else {
				m.h[k*n+j] = 0 // factor becomes exactly 0.5; undone by skipScale
				scale *= 2
			}
		}
		m.skipScale[k] = scale
	}
	return m
}

func (m *FastCuthi) SetValues(values []float64) {
	if len(values) != m.n {
		panic("wrong number of values")
	}
	copy(m.zs, values)
}

func (m *FastCuthi) Interpolate(x, y float64) float64 {
	return m.eval(x, y, -1)
}

// CrossValidationPredictions returns the leave-one-out predictions: element i
// is the value at station i estimated from all the other stations.
func (m *FastCuthi) CrossValidationPredictions() []float64 {
	out := make([]float64, m.n)
	for i := 0; i < m.n; i++ {
		out[i] = m.eval(m.xs[i], m.ys[i], i)
	}
	return out
}

// CrossValidation returns the leave-one-out coefficient of determination (R^2).
func (m *FastCuthi) CrossValidation() float64 {
	mean := 0.0
	for _, z := range m.zs {
		mean += z
	}
	mean /= float64(m.n)
	ssRes, ssTot := 0.0, 0.0
	for i := 0; i < m.n; i++ {
		pred := m.eval(m.xs[i], m.ys[i], i)
		ssRes += (m.zs[i] - pred) * (m.zs[i] - pred)
		ssTot += (m.zs[i] - mean) * (m.zs[i] - mean)
	}
	return 1 - ssRes/ssTot
}

// If exclude >= 0, that station is left out (cross-validation).
func (m *FastCuthi) eval(x, y float64, exclude int) float64 {
	n, r2, isr := m.n, m.r2, m.isr
	for i := 0; i < n; i++ {
		dx, dy := m.xs[i]-x, m.ys[i]-y
		r2[i] = dx*dx + dy*dy
	}
	if exclude >= 0 {
		r2[exclude] = 1 // placeholder; this station is skipped
	}
	for i := 0; i < n; i++ {
		if r2[i] == 0 && i != exclude {
			return m.zs[i]
		}
	}
	for i := 0; i < n; i++ {
		isr[i] = 1 / math.Sqrt(r2[i])
	}
	extra := 1.0
	if exclude >= 0 {
		isr[exclude] = 0 // its factor becomes exactly 0.5 ...
		extra = 2        // ... and is undone here
	}

	num, den := 0.0, 0.0
	for k := 0; k < n; k++ {
		if k == exclude {
			continue
		}
		var w float64
		switch m.alpha {
		case 2:
			w = 1 / r2[k]
		case 0:
			w = 1
		default:
			w = math.Pow(r2[k], -m.alpha/2)
		}
		if m.s != 0 {
			d2k := m.d2[k*n : (k+1)*n]
			hk := m.h[k*n : (k+1)*n]
			rk := r2[k]
			p, logp := 1.0, 0.0
			for j := 0; j < n; j++ {
				// (1 + cos(angle at station j between station k and the point)) / 2
				f := (d2k[j]+r2[j]-rk)*hk[j]*isr[j] + 0.5
				if f < 0 {
					f = 0
				} else if f > 1 {
					f = 1
				}
				p *= f
				if p < tiny {
					if p == 0 {
						break // fully hidden
					}
					logp += math.Log(p)
					p = 1
				}
			}
			if p == 0 {
				w = 0
			} else if logp == 0 {
				w *= math.Pow(p*m.skipScale[k]*extra, m.s)
			} else {
				w *= math.Exp(m.s * (logp + math.Log(p*m.skipScale[k]*extra)))
			}
		}
		num += w * m.zs[k]
		den += w
	}
	return num / den
}

// FastCuthiOnce is a one-shot call with the same arguments as the original cuthi().
// For many points, build the model once with NewFastCuthi and reuse it.
func FastCuthiOnce(x, y float64, stations []Station, s, alpha float64) float64 {
	return NewFastCuthi(stations, s, alpha).Interpolate(x, y)
}

// readCSV reads a CSV with a header line and columns name,x,y,value
// (like sample_data/stations.csv).
func readCSV(path string) ([]Station, error) {
	f, err := os.Open(path)
	if err != nil {
		return nil, err
	}
	defer f.Close()
	rows, err := csv.NewReader(f).ReadAll()
	if err != nil {
		return nil, err
	}
	var stations []Station
	for _, row := range rows[1:] {
		var v [3]float64
		for c := 0; c < 3; c++ {
			if v[c], err = strconv.ParseFloat(row[c+1], 64); err != nil {
				return nil, err
			}
		}
		stations = append(stations, Station{v[0], v[1], v[2]})
	}
	return stations, nil
}

// printScores prints R2, RMSE and MAE of the leave-one-out predictions.
func printScores(name string, model *FastCuthi, stations []Station) {
	pred := model.CrossValidationPredictions()
	n := float64(len(stations))
	mean, ssRes, ssTot, absSum := 0.0, 0.0, 0.0, 0.0
	for _, st := range stations {
		mean += st.Z
	}
	mean /= n
	for i, st := range stations {
		e := st.Z - pred[i]
		ssRes += e * e
		absSum += math.Abs(e)
		ssTot += (st.Z - mean) * (st.Z - mean)
	}
	fmt.Printf("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f\n", name,
		1-ssRes/ssTot, math.Sqrt(ssRes/n), absSum/n)
}

// sampleExample uses sample_data/stations.csv: CUTHI against IDW (s = 0).
func sampleExample(path string) {
	stations, err := readCSV(path)
	if err != nil {
		fmt.Fprintln(os.Stderr, err)
		os.Exit(1)
	}
	cuthi := NewFastCuthi(stations, 0.5, 2)
	idw := NewFastCuthi(stations, 0, 2) // s = 0 is plain IDW
	fmt.Println("Temperature at x=700000, y=3500000:")
	fmt.Printf("  CUTHI %.2f  IDW %.2f\n", cuthi.Interpolate(700000, 3500000),
		idw.Interpolate(700000, 3500000))
	fmt.Println("Leave-one-out cross-validation:")
	printScores("CUTHI", cuthi, stations)
	printScores("IDW", idw, stations)
}

func main() {
	if len(os.Args) > 1 { // go run fast_cuthi.go stations.csv
		sampleExample(os.Args[1])
		return
	}
	// Same test stations in every language version, so the outputs can be compared.
	n := 60
	stations := make([]Station, n)
	for i := 0; i < n; i++ {
		x := 200*math.Mod(0.7548776662*float64(i+1), 1) - 50
		y := 200*math.Mod(0.5698402910*float64(i+1), 1) - 50
		stations[i] = Station{x, y, y*y - x*x}
	}
	params := [][2]float64{{0.5, 2}, {1, 0}}
	queries := [][2]float64{{0, 0}, {37.5, -12.25}, {120, 80}}
	for _, p := range params {
		model := NewFastCuthi(stations, p[0], p[1])
		fmt.Printf("s=%g alpha=%g\n", p[0], p[1])
		for _, q := range queries {
			fmt.Printf("  cuthi(%g, %g) = %.10f\n", q[0], q[1], model.Interpolate(q[0], q[1]))
		}
		fmt.Printf("  cv R2 = %.10f\n", model.CrossValidation())
	}
}
