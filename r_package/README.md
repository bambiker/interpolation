# cuthi: CUTHI interpolation for R

An R package for CUTHI ("Clusters Unifying Through Hiding" Interpolation), an improvement of inverse distance weighting (IDW). It includes cross-validation that compares CUTHI with IDW, and rasters through `terra`. The core is written in C, so a 200 × 200 raster from 50 stations takes well under a second.

## Install
```r
# install.packages("remotes")
remotes::install_github("bambiker/interpolation", subdir = "r_package")
```
This builds the package from source, which needs a C compiler. On Windows, install [Rtools](https://cran.r-project.org/bin/windows/Rtools/) first; on macOS, the Xcode command line tools.

## Try it
Copy and paste this into R. It reads the [sample stations](../sample_data) from this repository:
```r
library(cuthi)

# 60 temperature stations (x, y in metres, UTM zone 36N); 20 of them are clustered
url <- "https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv"
st <- read.csv(url)

# Temperature at one point
cuthi_interpolate(st$x, st$y, st$temperature, xout = 700000, yout = 3500000)

# Compare CUTHI with IDW by leave-one-out cross-validation
cmp <- cuthi_compare(st$x, st$y, st$temperature)
cmp
head(cmp$stations)

# A map (needs the terra package)
library(terra)
v <- vect(st, geom = c("x", "y"), crs = "EPSG:32636")
r <- cuthi_raster(v, "temperature", res = 1000)
plot(r, main = "CUTHI temperature")
points(v)
```
Output:
```
[1] 22.01581
Leave-one-out cross-validation, 60 stations (CUTHI s = 0.5, alpha = 2; IDW alpha = 2)

 method     r2   rmse   mae
  CUTHI 0.9480 0.6711 0.441
    IDW 0.6195 1.8148 1.298

CUTHI fits these stations better than IDW: RMSE 63.0% lower.
       x       y observed cuthi_pred  cuthi_err idw_pred     idw_err better
1 725488 3506984     16.6   16.77532  0.1753159 19.35036  2.75035532  CUTHI
2 700976 3463968     25.8   25.56334 -0.2366643 22.37305 -3.42694900  CUTHI
3 676463 3520952     23.1   22.60372 -0.4962771 22.04679 -1.05321169  CUTHI
4 651951 3477936     23.7   25.49166  1.7916641 23.76789  0.06789247    IDW
5 727439 3534920     15.4   16.19514  0.7951391 18.48672  3.08672150  CUTHI
6 702927 3491904     22.5   22.26281 -0.2371892 21.12879 -1.37120507  CUTHI
```
The true temperature at (700000, 3500000) is 22.17 °C; the sample data comes from a known formula. The map:

<img src="example_map.png" width="60%">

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
