# Same test stations as every Fast CUTHI language version; the expected
# values come from the original Python cuthi() in the repository.
test_stations <- function() {
  i <- 1:60
  x <- 200 * ((0.7548776662 * i) %% 1) - 50
  y <- 200 * ((0.5698402910 * i) %% 1) - 50
  list(x = x, y = y, z = y * y - x * x)
}

test_that("matches the original cuthi()", {
  st <- test_stations()
  qx <- c(0, 37.5, 120)
  qy <- c(0, -12.25, 80)
  expect_equal(cuthi_interpolate(st$x, st$y, st$z, qx, qy, s = 0.5, alpha = 2),
               c(-40.5193668655, -1395.0910439319, -6729.6617609550), tolerance = 1e-12)
  expect_equal(cuthi_interpolate(st$x, st$y, st$z, qx, qy, s = 1, alpha = 0),
               c(-32.7098002521, -1259.0706944710, -8615.5480847264), tolerance = 1e-12)
  expect_equal(unname(attr(cuthi_cv(st$x, st$y, st$z, 0.5, 2), "scores")["r2"]),
               0.9532225898, tolerance = 1e-9)
  expect_equal(unname(attr(cuthi_cv(st$x, st$y, st$z, 1, 0), "scores")["r2"]),
               0.9603312893, tolerance = 1e-9)
})

test_that("IDW is CUTHI with s = 0 and matches a direct IDW", {
  st <- test_stations()
  w <- 1 / ((st$x - 10)^2 + (st$y - 20)^2)
  expect_equal(idw_interpolate(st$x, st$y, st$z, 10, 20), sum(w * st$z) / sum(w))
})

test_that("cross-validation leaves each station out", {
  st <- test_stations()
  cv <- cuthi_cv(st$x, st$y, st$z)
  direct <- vapply(seq_along(st$x), function(i)
    cuthi_interpolate(st$x[-i], st$y[-i], st$z[-i], st$x[i], st$y[i]), numeric(1))
  expect_equal(cv$predicted, direct, tolerance = 1e-12)
  expect_equal(cv$error, cv$predicted - cv$observed)
})

test_that("exact station hits, duplicates and collinear stations", {
  x <- c(0, 0, 10, 20, 30, 5, 15, 25, 10)
  y <- c(0, 0, 0, 0, 0, 8, -6, 7, 0)
  z <- c(1, 3, 5, 7, 9, 2, 4, 6, 8)
  expect_equal(cuthi_interpolate(x, y, z, 10, 0), 5)
  v <- cuthi_interpolate(x, y, z, c(12, 35, -5, 17), c(0, 0, 0, 3))
  expect_true(all(is.finite(v)))
  expect_equal(v, c(6.425473315602352, 8.815357464529493, 2.000228761848893,
                    6.544500070605342), tolerance = 1e-12)
  expect_equal(unname(attr(cuthi_cv(x, y, z), "scores")["r2"]),
               0.17696066758617357, tolerance = 1e-10)
})

test_that("cuthi_compare reports both methods", {
  set.seed(7)
  x <- c(runif(25, 0, 100), rnorm(25, 70, 4))
  y <- c(runif(25, 0, 100), rnorm(25, 30, 4))
  z <- 20 + 8 * sin(x / 25) + 5 * cos(y / 30)
  cmp <- cuthi_compare(x, y, z)
  expect_s3_class(cmp, "cuthi_comparison")
  expect_equal(cmp$scores$method, c("CUTHI", "IDW"))
  expect_equal(nrow(cmp$stations), 50)
  expect_equal(cmp$scores$r2[2], unname(attr(cuthi_cv(x, y, z, s = 0), "scores")["r2"]))
  expect_output(print(cmp), "fits these stations better")
})

test_that("bad input is reported", {
  expect_error(cuthi_interpolate(1:3, 1:2, 1:3, 0, 0), "same length")
  expect_error(cuthi_interpolate(1:3, 1:3, 1:3, 0, 0, s = -1), "non-negative")
  expect_error(cuthi_cv(1:2, 1:2, 1:2), "at least 3")
  expect_warning(v <- cuthi_interpolate(c(0, 10, 5), c(0, 0, 5), c(1, NA, 3), 1, 1),
                 "dropped 1")
  expect_true(is.finite(v))
  expect_true(is.na(cuthi_interpolate(c(0, 10), c(0, 0), c(1, 2), NA, 1)))
})

test_that("cuthi_raster builds a terra raster", {
  skip_if_not_installed("terra")
  st <- test_stations()
  v <- terra::vect(data.frame(x = st$x, y = st$y, val = st$z), geom = c("x", "y"),
                   crs = "EPSG:32636")
  r <- cuthi_raster(v, "val", res = 10)
  expect_s4_class(r, "SpatRaster")
  expect_equal(names(r), "val")
  cell <- terra::xyFromCell(r, 123)
  expect_equal(unname(terra::values(r)[123, 1]),
               cuthi_interpolate(st$x, st$y, st$z, cell[1], cell[2]))
  expect_warning(cuthi_raster(terra::project(v, "EPSG:4326"), "val"), "longitude/latitude")
})

test_that("cuthi_raster accepts sf points", {
  skip_if_not_installed("terra")
  skip_if_not_installed("sf")
  st <- test_stations()
  p <- sf::st_as_sf(data.frame(x = st$x, y = st$y, val = st$z), coords = c("x", "y"),
                    crs = 32636)
  r <- cuthi_raster(p, "val", res = 20)
  expect_s4_class(r, "SpatRaster")
})
