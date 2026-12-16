# Fast CUTHI - "Clusters Unifying Through Hiding" Interpolation, optimized.
#
# Gives the same results as the original cuthi() (to floating-point rounding),
# but much faster:
#   - station-to-station geometry is computed once, not on every query;
#   - the double loop over stations is a single matrix operation;
#   - hiding factors are combined as a sum of logs (no underflow);
#   - leave-one-out cross-validation reuses the same geometry.
#
# Cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting
# Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
# https://doi.org/10.3390/sci7010030
#
# Usage (stations: matrix or data frame with columns x, y, z):
#   model <- fast_cuthi_model(stations, s = 0.5, alpha = 2)
#   v  <- fast_cuthi_interpolate(model, x, y)       # x, y may be vectors
#   r2 <- fast_cuthi_cross_validation(model)
#   pred <- fast_cuthi_cross_validation_predictions(model)
#   model$zs <- new_z                               # same stations, new measurements
#
#   v <- fast_cuthi(x, y, stations, s = 0.5, alpha = 2)   # one-shot
#
# Run the built-in check: Rscript fast_cuthi.R
# Run the sample-data example: Rscript fast_cuthi.R stations.csv

fast_cuthi_model <- function(stations, s = 0.5, alpha = 2) {
  stations <- as.matrix(stations)
  xs <- as.numeric(stations[, 1])
  ys <- as.numeric(stations[, 2])
  d2 <- outer(xs, xs, "-")^2 + outer(ys, ys, "-")^2  # station-to-station distance^2
  same <- d2 == 0                                    # the station itself and duplicates
  h <- matrix(0, nrow(d2), ncol(d2))                 # 1 / (4 * distance)
  h[!same] <- 0.25 / sqrt(d2[!same])
  list(xs = xs, ys = ys, zs = as.numeric(stations[, 3]), s = s, alpha = alpha,
       d2 = d2, h = h,
       log_skip = rowSums(same) * log(2))  # undoes the 0.5 factor of skipped pairs
}

# Interpolate at one point. If exclude > 0, that station is left out.
.fast_cuthi_point <- function(m, x, y, exclude = 0L) {
  n <- length(m$xs)
  r2 <- (m$xs - x)^2 + (m$ys - y)^2
  if (exclude > 0) r2[exclude] <- 1  # placeholder; this station gets weight 0
  exact <- which(r2 == 0)
  if (length(exact) > 0) return(m$zs[exact[1]])

  w <- r2^(-m$alpha / 2)
  if (m$s != 0) {
    # f[k, j] = (1 + cos(angle at station j between station k and the point)) / 2
    f <- (m$d2 + rep(r2, each = n) - r2) * m$h * rep(1 / sqrt(r2), each = n) + 0.5
    f[f < 0] <- 0
    f[f > 1] <- 1
    if (exclude > 0) f[, exclude] <- 1
    w <- w * exp(m$s * (rowSums(log(f)) + m$log_skip))
  }
  if (exclude > 0) w[exclude] <- 0
  sum(w * m$zs) / sum(w)
}

fast_cuthi_interpolate <- function(model, x, y) {
  mapply(function(px, py) .fast_cuthi_point(model, px, py), x, y)
}

# Leave-one-out predictions: element i is the value at station i
# estimated from all the other stations.
fast_cuthi_cross_validation_predictions <- function(model) {
  vapply(seq_along(model$xs), function(i)
    .fast_cuthi_point(model, model$xs[i], model$ys[i], i), numeric(1))
}

# Leave-one-out coefficient of determination (R^2).
fast_cuthi_cross_validation <- function(model) {
  pred <- fast_cuthi_cross_validation_predictions(model)
  1 - sum((model$zs - pred)^2) / sum((model$zs - mean(model$zs))^2)
}

# One-shot call with the same arguments as the original cuthi().
# For many points, build the model once and reuse it.
fast_cuthi <- function(x, y, stations, s = 0.5, alpha = 2) {
  fast_cuthi_interpolate(fast_cuthi_model(stations, s, alpha), x, y)
}

# Example - runs with Rscript fast_cuthi.R, not when the file is source()d.
# Example with sample_data/stations.csv (columns name,x,y,value): CUTHI against IDW (s = 0).
fast_cuthi_sample_example <- function(path) {
  stations <- read.csv(path)[, 2:4]
  cuthi <- fast_cuthi_model(stations, s = 0.5, alpha = 2)
  idw <- fast_cuthi_model(stations, s = 0, alpha = 2)  # s = 0 is plain IDW
  cat("Temperature at x=700000, y=3500000:\n")
  cat(sprintf("  CUTHI %.2f  IDW %.2f\n", fast_cuthi_interpolate(cuthi, 700000, 3500000),
              fast_cuthi_interpolate(idw, 700000, 3500000)))
  cat("Leave-one-out cross-validation:\n")
  z <- stations[[3]]
  for (name in c("CUTHI", "IDW")) {
    e <- z - fast_cuthi_cross_validation_predictions(if (name == "IDW") idw else cuthi)
    cat(sprintf("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f\n", name,
                1 - sum(e^2) / sum((z - mean(z))^2), sqrt(mean(e^2)), mean(abs(e))))
  }
}

if (sys.nframe() == 0L && length(commandArgs(trailingOnly = TRUE)) > 0) {
  fast_cuthi_sample_example(commandArgs(trailingOnly = TRUE)[1])  # Rscript fast_cuthi.R stations.csv
} else if (sys.nframe() == 0L) {
  # Same test stations in every language version, so the outputs can be compared.
  i <- 1:60
  x <- 200 * ((0.7548776662 * i) %% 1) - 50
  y <- 200 * ((0.5698402910 * i) %% 1) - 50
  stations <- cbind(x, y, y * y - x * x)
  for (p in list(c(0.5, 2), c(1, 0))) {
    model <- fast_cuthi_model(stations, s = p[1], alpha = p[2])
    cat(sprintf("s=%g alpha=%g\n", p[1], p[2]))
    for (q in list(c(0, 0), c(37.5, -12.25), c(120, 80))) {
      cat(sprintf("  cuthi(%g, %g) = %.10f\n", q[1], q[2],
                  fast_cuthi_interpolate(model, q[1], q[2])))
    }
    cat(sprintf("  cv R2 = %.10f\n", fast_cuthi_cross_validation(model)))
  }
}
