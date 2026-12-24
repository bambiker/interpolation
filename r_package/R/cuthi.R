#' @useDynLib cuthi, .registration = TRUE
#' @keywords internal
"_PACKAGE"

# ---------------------------------------------------------------- helpers

.check_param <- function(value, name) {
  if (!is.numeric(value) || length(value) != 1L || !is.finite(value) || value < 0) {
    stop(sprintf("'%s' must be a single non-negative number", name), call. = FALSE)
  }
  as.double(value)
}

.stations <- function(x, y, z, min_n = 1L) {
  if (length(x) != length(y) || length(x) != length(z)) {
    stop("'x', 'y' and 'z' must have the same length", call. = FALSE)
  }
  x <- as.double(x)
  y <- as.double(y)
  z <- as.double(z)
  ok <- is.finite(x) & is.finite(y) & is.finite(z)
  if (!all(ok)) {
    warning(sprintf("dropped %d station(s) with a missing or non-finite x, y or z",
                    sum(!ok)), call. = FALSE)
  }
  if (sum(ok) < min_n) {
    stop(sprintf("at least %d station(s) with values are needed", min_n), call. = FALSE)
  }
  list(x = x[ok], y = y[ok], z = z[ok], kept = ok)
}

# ---------------------------------------------------------------- interpolation

#' CUTHI interpolation
#'
#' Interpolates values at new locations with CUTHI ("Clusters Unifying
#' Through Hiding" Interpolation). CUTHI improves inverse distance weighting
#' (IDW): a station that is hidden behind other stations, seen from the point
#' being estimated, gets less weight. This removes IDW's bias towards clusters
#' of stations and its bull's-eye artifacts.
#'
#' Use projected coordinates (for example UTM). With longitude and latitude,
#' distances and angles are distorted.
#'
#' @param x,y Station coordinates.
#' @param z Station values. Stations with a missing value are dropped with a warning.
#' @param xout,yout Coordinates of the points to interpolate.
#' @param s Strength of the hiding effect. 0 gives plain IDW.
#' @param alpha Distance power. The author's sensitivity tests suggest that
#'   `alpha = 0` may improve CUTHI in some scenarios; use [cuthi_compare()] to
#'   choose. Warning: with `alpha = 0` the surface does not pass through the
#'   measured values, so close to a station it can jump to a different value.
#'   Cross-validation does not detect this.
#' @return A numeric vector of interpolated values, one per point. A point
#'   that coincides with a station gets that station's value.
#' @references Benmoshe, N. (2025). A Simple Solution for the Inverse Distance
#'   Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
#'   \doi{10.3390/sci7010030}
#' @seealso [idw_interpolate()], [cuthi_cv()], [cuthi_compare()], [cuthi_raster()]
#' @examples
#' set.seed(1)
#' x <- runif(40, 0, 100)
#' y <- runif(40, 0, 100)
#' z <- sin(x / 20) + cos(y / 30)
#' cuthi_interpolate(x, y, z, xout = c(10, 50), yout = c(20, 50))
#' @export
cuthi_interpolate <- function(x, y, z, xout, yout, s = 0.5, alpha = 2) {
  st <- .stations(x, y, z)
  if (length(xout) != length(yout)) {
    stop("'xout' and 'yout' must have the same length", call. = FALSE)
  }
  .Call(C_cuthi_predict, st$x, st$y, st$z, as.double(xout), as.double(yout),
        .check_param(s, "s"), .check_param(alpha, "alpha"))
}

#' Inverse distance weighting (IDW) interpolation
#'
#' Plain IDW, the same as [cuthi_interpolate()] with `s = 0`. Provided for
#' comparison with CUTHI.
#'
#' @inheritParams cuthi_interpolate
#' @return A numeric vector of interpolated values, one per point.
#' @examples
#' idw_interpolate(c(0, 10, 0), c(0, 0, 10), c(1, 2, 3), xout = 3, yout = 3)
#' @export
idw_interpolate <- function(x, y, z, xout, yout, alpha = 2) {
  cuthi_interpolate(x, y, z, xout, yout, s = 0, alpha = alpha)
}

# ---------------------------------------------------------------- cross-validation

#' Leave-one-out cross-validation scores
#'
#' @param observed,predicted Numeric vectors of the same length.
#' @return A named numeric vector: `r2` (coefficient of determination),
#'   `rmse` (root mean square error) and `mae` (mean absolute error). RMSE and
#'   MAE are in the units of the data. A negative `r2` means that the mean of
#'   the observations predicts them better than the interpolation does.
#' @examples
#' cv_scores(c(1, 2, 3), c(1.1, 1.9, 3.2))
#' @export
cv_scores <- function(observed, predicted) {
  err <- predicted - observed
  ss_tot <- sum((observed - mean(observed))^2)
  c(r2 = if (ss_tot > 0) 1 - sum(err^2) / ss_tot else NA_real_,
    rmse = sqrt(mean(err^2)),
    mae = mean(abs(err)))
}

#' CUTHI leave-one-out cross-validation
#'
#' Leaves each station out in turn and predicts its value from the other
#' stations. The station-to-station geometry is computed once for all of them.
#'
#' @inheritParams cuthi_interpolate
#' @return A data frame with one row per station: `x`, `y`, `observed`,
#'   `predicted` and `error` (`predicted - observed`). Its `"scores"`
#'   attribute holds [cv_scores()].
#' @examples
#' set.seed(1)
#' x <- runif(40, 0, 100)
#' y <- runif(40, 0, 100)
#' cv <- cuthi_cv(x, y, sin(x / 20) + cos(y / 30))
#' attr(cv, "scores")
#' @export
cuthi_cv <- function(x, y, z, s = 0.5, alpha = 2) {
  st <- .stations(x, y, z, min_n = 3L)
  pred <- .Call(C_cuthi_loo, st$x, st$y, st$z,
                .check_param(s, "s"), .check_param(alpha, "alpha"))
  out <- data.frame(x = st$x, y = st$y, observed = st$z, predicted = pred,
                    error = pred - st$z)
  attr(out, "scores") <- cv_scores(st$z, pred)
  out
}

#' Compare CUTHI with IDW by cross-validation
#'
#' Runs leave-one-out cross-validation for CUTHI and for IDW on the same
#' stations and reports \eqn{R^2}, RMSE and MAE side by side, so you can see which
#' method fits your data better.
#'
#' CUTHI's advantage over IDW usually appears with more than about 20
#' stations. The scores measure the error at the stations, not everywhere on
#' the map.
#'
#' @inheritParams cuthi_interpolate
#' @param idw_alpha Distance power for IDW.
#' @return An object of class `"cuthi_comparison"`: a list with
#'   \describe{
#'     \item{scores}{a data frame with columns `method`, `r2`, `rmse`, `mae`;}
#'     \item{stations}{a data frame with each station's `observed` value, the
#'       CUTHI and IDW predictions and errors, and `better`, the method whose
#'       prediction was closer;}
#'     \item{settings}{the parameters used.}
#'   }
#'   Printing it shows the scores and a one-line verdict.
#' @examples
#' set.seed(1)
#' x <- c(runif(25, 0, 100), rnorm(25, 70, 4))
#' y <- c(runif(25, 0, 100), rnorm(25, 30, 4))
#' z <- 20 + 8 * sin(x / 25) + 5 * cos(y / 30)
#' cuthi_compare(x, y, z)
#' @export
cuthi_compare <- function(x, y, z, s = 0.5, alpha = 2, idw_alpha = 2) {
  st <- .stations(x, y, z, min_n = 3L)
  s <- .check_param(s, "s")
  alpha <- .check_param(alpha, "alpha")
  idw_alpha <- .check_param(idw_alpha, "idw_alpha")
  cp <- .Call(C_cuthi_loo, st$x, st$y, st$z, s, alpha)
  ip <- .Call(C_cuthi_loo, st$x, st$y, st$z, 0, idw_alpha)
  sc <- rbind(cv_scores(st$z, cp), cv_scores(st$z, ip))
  scores <- data.frame(method = c("CUTHI", "IDW"), sc, row.names = NULL)
  ce <- abs(cp - st$z)
  ie <- abs(ip - st$z)
  stations <- data.frame(
    x = st$x, y = st$y, observed = st$z,
    cuthi_pred = cp, cuthi_err = cp - st$z,
    idw_pred = ip, idw_err = ip - st$z,
    better = ifelse(ce < ie, "CUTHI", ifelse(ie < ce, "IDW", "tie"))
  )
  structure(list(scores = scores, stations = stations,
                 settings = list(s = s, alpha = alpha, idw_alpha = idw_alpha,
                                 n = length(st$z))),
            class = "cuthi_comparison")
}

.verdict <- function(scores) {
  c_rmse <- scores$rmse[scores$method == "CUTHI"]
  i_rmse <- scores$rmse[scores$method == "IDW"]
  if (c_rmse < i_rmse) {
    sprintf("CUTHI fits these stations better than IDW: RMSE %.1f%% lower.",
            100 * (i_rmse - c_rmse) / i_rmse)
  } else if (i_rmse < c_rmse) {
    sprintf("IDW fits these stations better than CUTHI: RMSE %.1f%% lower.",
            100 * (c_rmse - i_rmse) / c_rmse)
  } else {
    "CUTHI and IDW fit these stations equally well."
  }
}

#' @export
print.cuthi_comparison <- function(x, digits = 4, ...) {
  st <- x$settings
  cat(sprintf("Leave-one-out cross-validation, %d stations (CUTHI s = %g, alpha = %g; IDW alpha = %g)\n\n",
              st$n, st$s, st$alpha, st$idw_alpha))
  print(x$scores, digits = digits, row.names = FALSE)
  cat("\n", .verdict(x$scores), "\n", sep = "")
  if (st$n < 20) {
    cat("Note: with fewer than about 20 stations, CUTHI's advantage over IDW may not show.\n")
  }
  if (isTRUE(x$scores$r2[1] < 0)) {
    cat("Note: CUTHI's R\u00b2 is negative; the mean of the stations predicts them better than interpolation.\n")
  }
  invisible(x)
}

# ---------------------------------------------------------------- rasters

#' CUTHI raster from spatial points
#'
#' Creates a [terra::SpatRaster] of CUTHI values from a point layer. Needs the
#' 'terra' package; 'sf' objects are accepted too.
#'
#' @param points A [terra::SpatVector] of points, or an 'sf' object with point
#'   geometries. Use a projected coordinate reference system (for example UTM).
#' @param field Name of the numeric attribute to interpolate.
#' @param template Optional [terra::SpatRaster] that defines the output grid.
#' @param res Cell size, used when `template` is not given. By default the
#'   grid covers the extent of the points with 200 cells along the longer side.
#' @inheritParams cuthi_interpolate
#' @return A single-layer [terra::SpatRaster] named after `field`.
#' @examples
#' if (requireNamespace("terra", quietly = TRUE)) {
#'   set.seed(1)
#'   pts <- data.frame(x = runif(30, 0, 1000), y = runif(30, 0, 1000))
#'   pts$value <- sin(pts$x / 200) + cos(pts$y / 300)
#'   v <- terra::vect(pts, geom = c("x", "y"), crs = "EPSG:32636")
#'   r <- cuthi_raster(v, "value", res = 50)
#'   r
#' }
#' @export
cuthi_raster <- function(points, field, template = NULL, res = NULL,
                         s = 0.5, alpha = 2) {
  if (!requireNamespace("terra", quietly = TRUE)) {
    stop("cuthi_raster() needs the 'terra' package: install.packages(\"terra\")",
         call. = FALSE)
  }
  if (inherits(points, "sf")) points <- terra::vect(points)
  if (!inherits(points, "SpatVector") || terra::geomtype(points) != "points") {
    stop("'points' must be a point SpatVector or an sf object with points", call. = FALSE)
  }
  if (!field %in% names(points)) {
    stop(sprintf("field '%s' not found", field), call. = FALSE)
  }
  if (isTRUE(terra::is.lonlat(points))) {
    warning("the points use longitude/latitude; distances and angles are distorted. ",
            "Project them first, for example with terra::project().", call. = FALSE)
  }
  xy <- terra::crds(points, df = TRUE)
  z <- as.numeric(terra::values(points)[[field]])
  if (nrow(xy) != length(z)) {
    stop("multipoint geometries are not supported; use single points", call. = FALSE)
  }
  if (is.null(template)) {
    e <- terra::ext(points)
    size <- max(e$xmax - e$xmin, e$ymax - e$ymin)
    if (size <= 0) stop("the points have no extent", call. = FALSE)
    if (is.null(res)) res <- size / 200
    template <- terra::rast(e, resolution = res, crs = terra::crs(points))
  }
  cells <- terra::xyFromCell(template, seq_len(terra::ncell(template)))
  values <- cuthi_interpolate(xy[[1]], xy[[2]], z, cells[, 1], cells[, 2],
                              s = s, alpha = alpha)
  out <- terra::rast(template, nlyrs = 1)
  terra::values(out) <- values
  names(out) <- field
  out
}
