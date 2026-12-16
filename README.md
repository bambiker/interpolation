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
* get the leave-one-out cross-validation R²;
* replace the measured values for the same stations (for example, every hour) without recomputing the geometry.

Each version also has a one-shot `fast_cuthi(x, y, stations, s, alpha)` call with the same arguments as `cuthi()`. Each file ends with the same example, so you can check that every language prints the same numbers.

Python example:
```python
from fast_cuthi import FastCuthi

model = FastCuthi(stations, s=0.5, alpha=2)   # stations: N x 3 array of x, y, z
value = model(x, y)
r2 = model.cross_validation()
```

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
