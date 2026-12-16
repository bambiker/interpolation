# CUTHI
“Clusters Unifying Through Hiding” Interpolation  (CUTHI)

An addition to IDW interpolation that improves accuracy and eliminates the bull's-eye effect.

# ⚡ Fast CUTHI (start here)
[fast_cuthi/](fast_cuthi) has an optimized CUTHI in 11 languages. It gives the same results as the original code (to floating-point rounding) and runs 8–490× faster:
* The distances between stations are computed once, not again for every point.
* There is no square root or division in the inner loop.
* The hiding factors are multiplied first and raised to the power s once (idea by Adi Ross).
* A station is dropped as soon as it is fully hidden.
* Leave-one-out cross-validation reuses the same precomputed geometry.

| Language | File |
|---|---|
| Python (NumPy) | [fast_cuthi.py](fast_cuthi/fast_cuthi.py), also the first cell of [cuthi.ipynb](cuthi.ipynb) |
| R | [fast_cuthi.R](fast_cuthi/fast_cuthi.R) |
| MATLAB / GNU Octave | [fast_cuthi/matlab/](fast_cuthi/matlab) |
| Julia | [fast_cuthi.jl](fast_cuthi/fast_cuthi.jl) |
| C | [fast_cuthi.c](fast_cuthi/fast_cuthi.c) |
| C++ | [fast_cuthi.cpp](fast_cuthi/fast_cuthi.cpp) |
| Java | [FastCuthi.java](fast_cuthi/FastCuthi.java) |
| C# | [FastCuthi.cs](fast_cuthi/FastCuthi.cs) |
| JavaScript (Node.js and browser) | [fast_cuthi.js](fast_cuthi/fast_cuthi.js) |
| Go | [fast_cuthi.go](fast_cuthi/fast_cuthi.go) |
| Rust | [fast_cuthi.rs](fast_cuthi/fast_cuthi.rs) |

Every version works the same way. Build a model once from the stations (x, y, z), then:
* interpolate as many points as you need;
* get the leave-one-out cross-validation R², or the prediction at every station to compute other errors such as RMSE;
* replace the measured values for the same stations (for example, every hour) without recomputing the geometry.

Each version also has a one-shot `fast_cuthi(x, y, stations, s, alpha)` call with the same arguments as `cuthi()`. Each file ends with the same example, so you can check that every language prints the same numbers.

**Try it in Python.** Copy this into a file and run it. It downloads `fast_cuthi.py` and the [sample stations](sample_data) from this repository:
```python
import io
import os
import urllib.request

import numpy as np

base = "https://raw.githubusercontent.com/bambiker/interpolation/main/"
if not os.path.exists("fast_cuthi.py"):                 # download Fast CUTHI once
    urllib.request.urlretrieve(base + "fast_cuthi/fast_cuthi.py", "fast_cuthi.py")
from fast_cuthi import FastCuthi

# 60 temperature stations (x, y in metres, UTM zone 36N); 20 of them are clustered
csv = urllib.request.urlopen(base + "sample_data/stations.csv").read().decode()
stations = np.loadtxt(io.StringIO(csv), delimiter=",", skiprows=1, usecols=(1, 2, 3))

cuthi = FastCuthi(stations, s=0.5, alpha=2)
idw = FastCuthi(stations, s=0, alpha=2)                 # s = 0 is plain IDW
print("Temperature at x=700000, y=3500000:")
print("  CUTHI %.2f  IDW %.2f" % (cuthi(700000, 3500000), idw(700000, 3500000)))

print("Leave-one-out cross-validation:")
for name, model in (("CUTHI", cuthi), ("IDW", idw)):
    sc = model.cross_validation_scores()
    print("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f" % (name, sc["r2"], sc["rmse"], sc["mae"]))

# A 100 x 100 grid (1 km cells) for a map
xs = np.arange(650500, 750000, 1000)
ys = np.arange(3450500, 3550000, 1000)
gx, gy = np.meshgrid(xs, ys)
grid = cuthi.interpolate_many(np.column_stack([gx.ravel(), gy.ravel()])).reshape(gy.shape)
print("Grid:", grid.shape, "min %.1f max %.1f" % (grid.min(), grid.max()))
```
Output:
```
Temperature at x=700000, y=3500000:
  CUTHI 22.02  IDW 21.32
Leave-one-out cross-validation:
  CUTHI R2 0.948  RMSE 0.671  MAE 0.441
  IDW   R2 0.620  RMSE 1.815  MAE 1.298
Grid: (100, 100) min 15.2 max 28.3
```
The true temperature at that point is 22.17 °C. The sample data comes from a known formula; see [sample_data/](sample_data).

**Try it in other languages.** Every version runs the same example on the sample stations and prints exactly the output above, without the grid line. Open a terminal in an empty folder, download the sample stations once:
```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv
```
then pick your language:

<details><summary>R</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.R
Rscript fast_cuthi.R stations.csv
```

</details>

<details><summary>MATLAB / GNU Octave</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_model.m -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_interp.m -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_cv.m -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_sample_example.m
octave --no-gui --eval fast_cuthi_sample_example
```
In MATLAB, run `fast_cuthi_sample_example` in the folder with the downloaded files.

</details>

<details><summary>Julia</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.jl
julia fast_cuthi.jl stations.csv
```

</details>

<details><summary>C</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.c
gcc -O2 fast_cuthi.c -o fast_cuthi -lm && ./fast_cuthi stations.csv
```

</details>

<details><summary>C++</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.cpp
g++ -O2 -std=c++17 fast_cuthi.cpp -o fast_cuthi && ./fast_cuthi stations.csv
```

</details>

<details><summary>Java</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/FastCuthi.java
java FastCuthi.java stations.csv
```
Needs Java 11 or newer. With older Java: `javac FastCuthi.java && java FastCuthi stations.csv`.

</details>

<details><summary>C#</summary>

```bash
dotnet new console -o FastCuthiDemo
cd FastCuthiDemo
rm Program.cs
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/FastCuthi.cs
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv
dotnet run -- stations.csv
```
Needs the .NET SDK. On Windows, use `del Program.cs` instead of `rm Program.cs`.

</details>

<details><summary>JavaScript (Node.js)</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.js
node fast_cuthi.js stations.csv
```

</details>

<details><summary>Go</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.go
go run fast_cuthi.go stations.csv
```

</details>

<details><summary>Rust</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.rs
rustc -O fast_cuthi.rs && ./fast_cuthi stations.csv
```

</details>

<details><summary>Python (command line)</summary>

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.py
python fast_cuthi.py stations.csv
```

</details>

On Windows, run `fast_cuthi.exe stations.csv` instead of `./fast_cuthi stations.csv`, and type `curl.exe` instead of `curl` in Windows PowerShell 5.

Time per interpolated point, with random stations (s=0.5, alpha=2):

| Stations | Python original | Python fast | C original | C fast |
|---|---|---|---|---|
| 20 | 1.1 ms | 0.023 ms | 0.0072 ms | 0.0009 ms |
| 100 | 27 ms | 0.056 ms | 0.17 ms | 0.013 ms |
| 1000 | 2,800 ms | 8.5 ms | 19 ms | 1.3 ms |

# 📦 R package
[r_package/](r_package) is an R package with a fast C core. It interpolates points, compares CUTHI with IDW by cross-validation (`cuthi_compare()`), and creates `terra` rasters from `terra` or `sf` point layers. Install it with `remotes::install_github("bambiker/interpolation", subdir = "r_package")`. See [r_package/README.md](r_package/README.md).

# 🗺️ QGIS plugin
[qgis_plugin/](qgis_plugin) adds a **CUTHI interpolation (compare with IDW)** tool to the QGIS Processing Toolbox. It creates a CUTHI raster from a point layer and runs leave-one-out cross-validation for CUTHI and IDW. It shows R², RMSE and MAE side by side, and can create a point layer with the error at every station. See [qgis_plugin/README.md](qgis_plugin/README.md) for installation.

# 🌐 ArcGIS Pro toolbox
[arcgis_toolbox/](arcgis_toolbox) adds a **CUTHI Interpolation (compare with IDW)** tool to ArcGIS Pro. Like the QGIS plugin, it creates a CUTHI raster and compares CUTHI with IDW by cross-validation (R², RMSE, MAE), with optional error points and an HTML report. It needs no extension licence. See [arcgis_toolbox/README.md](arcgis_toolbox/README.md) for installation.

# Using CUTHI in your work
Need interpolation for your research/project? You can freely use the code here. If you need assistance, you can email me: nir.benmoshe@mail.huji.ac.il

You can easily add additional weights to the interpolation, for example, land use. If you can't do it on your own, you can add an issue, and I will add this option.

*Don't forget to cite :*\
Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030

**An update**: Sensitivity tests indicate that adjusting the IDW weight power to zero (alpha=0) will improve the accuracy of CUTHI. More graphs to support this will be posted later.

# Compare
CUTHI's accuracy is higher when there are a large number of stations (over twenty) thanks to the new weight that handles inhomogeneous spatial distribution of stations. This method also handles the bull's-eye effect created in IDW.

<img src="cuthimapidw.png" width="40%"><img src="cuthimapcuthi.png" width="40%">

CUTHI and IDW accuracy (coefficient of determination) as a function of amount of stations
<img src="cuthi-r2-rain.png">

# License
[MIT](LICENSE): anyone may use, change and share the code, including commercially. Copies of the code must keep the copyright and license notice. If you use CUTHI or its results in published work, please cite the article; GitHub's **Cite this repository** button gives the citation in APA and BibTeX.
