# cuthi: CUTHI interpolation for R

An R package for CUTHI ("Clusters Unifying Through Hiding" Interpolation), an improvement of inverse distance weighting (IDW). It includes cross-validation that compares CUTHI with IDW, and rasters through `terra`. The core is written in C, so a 200 × 200 raster from 50 stations takes well under a second.

## Install
**Step 1: install R**, if you don't have it yet.
* Windows and macOS: download it from https://cran.r-project.org and install it.
* Linux: on Ubuntu or Debian, open a terminal (usually Ctrl+Alt+T) and run `sudo apt install r-base`. For other systems, see https://cran.r-project.org.

[RStudio](https://posit.co/download/rstudio-desktop/) is an easier program for working with R; it is optional and free.

**Step 2: install the tools that build packages.** The package contains C code, so R has to compile it once, while installing.
* Windows: download and install [Rtools](https://cran.r-project.org/bin/windows/Rtools/). Choose the version that matches your R version (for example Rtools44 for R 4.4). R shows its version when it starts.
* macOS: open the **Terminal** app, type `xcode-select --install`, press Enter and follow the instructions.
* Linux: on Ubuntu or Debian, run `sudo apt install r-base-dev r-cran-remotes r-cran-terra`. This also installs `remotes` and `terra` ready-made, so in Step 3 you can skip the first line. On Fedora, run `sudo dnf install R-devel`.

**Step 3: install the package.** Open R or RStudio. Copy these lines, paste them into the **Console** (the window where R shows `>`), and press Enter:
```r
install.packages(c("remotes", "terra"))
remotes::install_github("bambiker/interpolation", subdir = "r_package")
```
R downloads and installs everything, which takes a minute or two. If R asks you to choose a download mirror, pick any one near you. If it asks whether to update other packages, you can type `3` (None) and press Enter. `terra` is only needed for maps.

To check that it worked, type `library(cuthi)` and press Enter. No message means it's installed.

## Try it with sample data
Copy all of this, paste it into the R console, and press Enter. You need an internet connection: it reads 60 [sample temperature stations](../sample_data) from this page.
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
R prints:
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
What this means:
* `22.01581` is CUTHI's estimate at the point (700000, 3500000). The true value is 22.17 °C: the sample data comes from a known formula.
* The table compares CUTHI and IDW by cross-validation (explained below). Here CUTHI is much better: its R² is closer to 1 and its RMSE (typical error, in °C) is much smaller.
* The second table shows every station: its real value (`observed`), the CUTHI and IDW estimates without that station, the errors, and which method came closer (`better`).

The map appears in the **Plots** window of RStudio, or in a new window in plain R:

<img src="example_map.png" width="60%">

## Use it on your own data
Save your data as a CSV file with one row per station and columns for x, y and the value, for example from Excel with **File → Save As → CSV**, or from LibreOffice Calc (common on Linux) with **File → Save As → Text CSV**. Use coordinates in metres, such as UTM, not latitude and longitude. Then:
```r
library(cuthi)
st <- read.csv(file.choose())   # a window opens: choose your CSV file
x <- st$x; y <- st$y; z <- st$temperature   # change to your column names

# Estimate the value at points of your choice (here two points)
cuthi_interpolate(x, y, z, xout = c(700000, 710000), yout = c(3500000, 3510000))

# Compare CUTHI with IDW by leave-one-out cross-validation
cmp <- cuthi_compare(x, y, z)
cmp            # the scores
cmp$stations   # each station's observed value, both estimates and errors
write.csv(cmp$stations, "cuthi_errors.csv", row.names = FALSE)   # save them for Excel or LibreOffice

# A map. Change 32636 to the EPSG code of your coordinate system.
pts <- terra::vect(st, geom = c("x", "y"), crs = "EPSG:32636")
r <- cuthi_raster(pts, "temperature", res = 1000)   # res: cell size in metres
terra::plot(r)
terra::writeRaster(r, "cuthi_map.tif")   # save it as a GeoTIFF for any GIS
```
`write.csv` and `writeRaster` save the files in R's working folder; type `getwd()` to see where it is.

| Function | What it does |
|---|---|
| `cuthi_interpolate()` | CUTHI at new points |
| `idw_interpolate()` | Plain IDW (CUTHI with `s = 0`) |
| `cuthi_cv()` | Leave-one-out predictions and scores for CUTHI |
| `cuthi_compare()` | CUTHI and IDW cross-validation side by side |
| `cv_scores()` | R², RMSE and MAE from observed and predicted values |
| `cuthi_raster()` | A `terra` raster from a point layer |

`s` sets the strength of the hiding effect (0 gives plain IDW) and `alpha` the distance power. The author's sensitivity tests suggest `alpha = 0` may improve CUTHI in some scenarios; `cuthi_compare()` shows which gives better estimates between stations.

> ⚠️ **Warning about `alpha = 0`:** the map does not pass through the measured values: close to a station it can jump to a different value. Cross-validation doesn't detect this. To keep the measured values on the map, use `alpha` above 0, such as the default 2.

Each function has a help page: type `?cuthi_compare` (or any other name) in the console.

**How to read the scores.** Cross-validation hides one station at a time, estimates its value from all the other stations, and compares the estimate with the real value.
* **r2** (R²): 1 is perfect, 0 is no better than using the average of all stations. A negative value means interpolation is worse than just using the average.
* **rmse** and **mae**: the typical error, in the units of your data (for example °C). Smaller is better. RMSE gives more weight to large errors.

## Citation
`citation("cuthi")` gives the reference:

Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030
