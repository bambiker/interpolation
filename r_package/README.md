# cuthi: CUTHI interpolation for R

An R package for CUTHI ("Clusters Unifying Through Hiding" Interpolation), an improvement of inverse distance weighting (IDW). It includes cross-validation that compares CUTHI with IDW, and rasters through `terra`. The core is written in C, so a 200 × 200 raster from 50 stations takes well under a second.

## Install
```r
# install.packages("remotes")
remotes::install_github("bambiker/interpolation", subdir = "r_package")
```
This builds the package from source, which needs a C compiler. On Windows, install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) first; on macOS, the Xcode command line tools.

## Use
```r
library(cuthi)

# Interpolate at new points
cuthi_interpolate(x, y, z, xout, yout, s = 0.5, alpha = 2)

# Compare CUTHI with IDW by leave-one-out cross-validation
cmp <- cuthi_compare(x, y, z)
cmp
#> Leave-one-out cross-validation, 50 stations (CUTHI s = 0.5, alpha = 2; IDW alpha = 2)
#>
#>  method     r2  rmse    mae
#>   CUTHI 0.8985 1.400 0.7628
#>     IDW 0.5868 2.826 1.5524
#>
#> CUTHI fits these stations better than IDW: RMSE 50.4% lower.
cmp$stations   # each station's observed value, both predictions and errors

# A raster from a terra SpatVector or sf point layer (use a projected CRS)
r <- cuthi_raster(points, "temperature", res = 1000)
terra::plot(r)
```

| Function | What it does |
|---|---|
| `cuthi_interpolate()` | CUTHI at new points |
| `idw_interpolate()` | Plain IDW (CUTHI with `s = 0`) |
| `cuthi_cv()` | Leave-one-out predictions and scores for CUTHI |
| `cuthi_compare()` | CUTHI and IDW cross-validation side by side |
| `cv_scores()` | R², RMSE and MAE from observed and predicted values |
| `cuthi_raster()` | A `terra` raster from a point layer |

`s` sets the strength of the hiding effect (0 gives plain IDW) and `alpha` the distance power. The author's sensitivity tests suggest `alpha = 0` can improve CUTHI; `cuthi_compare()` shows which works better for your data.

## Citation
`citation("cuthi")` gives the reference:

Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030
