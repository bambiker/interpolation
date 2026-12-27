# -*- coding: utf-8 -*-
"""CUTHI interpolation toolbox for ArcGIS Pro.

Creates a CUTHI raster from a point layer and compares CUTHI with IDW by
leave-one-out cross-validation (R², RMSE and MAE).

Keep fast_cuthi.py in the same folder as this file.

Please cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance
Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30.
https://doi.org/10.3390/sci7010030
"""
import html
import math
import os
import sys

import arcpy
import numpy as np

sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
from fast_cuthi import FastCuthi  # noqa: E402

CITATION = (
    "Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting "
    "Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. "
    "https://doi.org/10.3390/sci7010030"
)
AUTO_CELLS = 200          # automatic cell size: this many cells along the longer side
MANY_CELLS = 25_000_000   # warn above this many raster cells
NODATA = -3.4e38


class Toolbox(object):
    def __init__(self):
        self.label = "CUTHI"
        self.alias = "cuthi"
        self.tools = [CuthiInterpolation]


class CuthiInterpolation(object):
    def __init__(self):
        self.label = "CUTHI Interpolation (compare with IDW)"
        self.description = (
            "Creates a raster surface from points with CUTHI (\"Clusters Unifying "
            "Through Hiding\" Interpolation), an improvement of Inverse Distance "
            "Weighting (IDW). A station hidden behind other stations, seen from the "
            "point being estimated, gets less weight, which removes IDW's bias "
            "towards clusters of stations and its bull's-eye artifacts. "
            "Leave-one-out cross-validation reports R², RMSE and MAE for CUTHI and "
            "IDW side by side. Use a projected coordinate system (for example UTM). "
            "Please cite: " + CITATION
        )
        self.canRunInBackground = True

    # ------------------------------------------------------------ parameters
    def getParameterInfo(self):
        def param(name, label, datatype, ptype="Required", direction="Input"):
            return arcpy.Parameter(name=name, displayName=label, datatype=datatype,
                                   parameterType=ptype, direction=direction)

        in_features = param("in_features", "Input point features", "GPFeatureLayer")
        in_features.filter.list = ["Point", "Multipoint"]

        z_field = param("z_field", "Value field", "Field")
        z_field.parameterDependencies = [in_features.name]
        z_field.filter.list = ["Short", "Long", "Float", "Double"]

        out_raster = param("out_raster", "Output CUTHI raster", "DERasterDataset",
                           direction="Output")

        s = param("s", "CUTHI hiding power s", "GPDouble")
        s.value = 0.5
        alpha = param("alpha", "CUTHI distance power alpha", "GPDouble")
        alpha.value = 2.0
        compare = param("compare_idw", "Compare with IDW (cross-validation)", "GPBoolean",
                        ptype="Optional")
        compare.value = True
        idw_alpha = param("idw_alpha", "IDW distance power (for the comparison)", "GPDouble",
                          ptype="Optional")
        idw_alpha.value = 2.0

        cell_size = param("cell_size", "Output cell size (empty = 200 cells along the longer side)",
                          "GPDouble", ptype="Optional")
        extent = param("extent", "Output extent (empty = extent of the points)", "GPExtent",
                       ptype="Optional")

        out_errors = param("out_errors", "Output cross-validation errors at stations",
                           "DEFeatureClass", ptype="Optional", direction="Output")
        out_report = param("out_report", "Output comparison report (HTML)", "DEFile",
                           ptype="Optional", direction="Output")
        out_report.filter.list = ["html", "htm"]

        derived = []
        for prefix in ("cuthi", "idw"):
            for key, label in (("r2", "R²"), ("rmse", "RMSE"), ("mae", "MAE")):
                p = param("%s_%s" % (prefix, key),
                          "%s cross-validation %s" % (prefix.upper(), label),
                          "GPDouble", ptype="Derived", direction="Output")
                derived.append(p)

        return [in_features, z_field, out_raster, s, alpha, compare, idw_alpha,
                cell_size, extent, out_errors, out_report] + derived

    def isLicensed(self):  # noqa: N802 (ArcGIS API name)
        return True

    def updateParameters(self, parameters):  # noqa: N802
        p = {x.name: x for x in parameters}
        p["idw_alpha"].enabled = bool(p["compare_idw"].value)

    def updateMessages(self, parameters):  # noqa: N802
        p = {x.name: x for x in parameters}
        for name in ("s", "alpha", "idw_alpha"):
            if p[name].value is not None and p[name].value < 0:
                p[name].setErrorMessage("Must be 0 or more.")
        if p["cell_size"].value is not None and p["cell_size"].value <= 0:
            p["cell_size"].setErrorMessage("Must be greater than 0.")
        if p["in_features"].value:
            try:
                sr = arcpy.Describe(p["in_features"].value).spatialReference
                if sr is not None and sr.type == "Geographic":
                    p["in_features"].setWarningMessage(
                        "This layer uses latitude/longitude. Distances and angles are "
                        "distorted; project it first (for example to UTM).")
            except Exception:  # noqa: BLE001 - validation must never fail
                pass

    # ------------------------------------------------------------ execution
    def execute(self, parameters, messages):
        p = {x.name: x for x in parameters}
        features = p["in_features"].valueAsText
        field = p["z_field"].valueAsText
        out_raster = p["out_raster"].valueAsText
        s = float(p["s"].value)
        alpha = float(p["alpha"].value)
        compare = bool(p["compare_idw"].value) if p["compare_idw"].value is not None else True
        idw_alpha = float(p["idw_alpha"].value) if p["idw_alpha"].value is not None else 2.0
        sr = arcpy.Describe(features).spatialReference
        warnings = []

        # Stations; explode_to_points gives every part of a multipoint.
        rows, skipped = [], 0
        with arcpy.da.SearchCursor(features, ["SHAPE@XY", field, "OID@"],
                                   explode_to_points=True) as cursor:
            for (xy, value, oid) in cursor:
                if xy is None or value is None or xy[0] is None or xy[1] is None:
                    skipped += 1
                    continue
                value = float(value)
                if not math.isfinite(value):
                    skipped += 1
                    continue
                rows.append((xy[0], xy[1], value, oid))
        if skipped:
            warnings.append("Skipped %d point(s) without a value or location." % skipped)
        if len(rows) < 3:
            _fail(messages, "At least 3 points with values are needed.")
        data = np.array([r[:3] for r in rows], dtype=np.float64)
        oids = [r[3] for r in rows]
        n = len(data)
        messages.addMessage("%d stations" % n)

        if sr is not None and sr.type == "Geographic":
            warnings.append(
                "The layer uses latitude/longitude (%s). Distances and angles are "
                "distorted; project the layer (for example to UTM) for correct "
                "results." % sr.name)
        if alpha == 0:
            warnings.append(
                "With alpha = 0 the surface does not pass through the measured values: "
                "close to a station it can jump to a different value. Cross-validation "
                "does not detect this. Use alpha above 0 to keep the measured values.")
        for column, axis in ((0, "X"), (1, "Y")):
            if np.ptp(data[:, 2]) > 0 and np.allclose(data[:, 2], data[:, column], rtol=1e-6):
                warnings.append(
                    "The value field \"%s\" holds the stations' %s coordinates, so the map only "
                    "shows position. Choose the field with the measured values." % (field, axis))
        if n < 20:
            warnings.append(
                "Only %d stations. CUTHI's advantage over IDW usually appears with "
                "more than about 20 stations." % n)
        for w in warnings:
            messages.addWarningMessage(w)

        # Grid.
        ext = p["extent"].value
        if ext is not None and ext.width > 0 and ext.height > 0:
            xmin, ymin, xmax, ymax = ext.XMin, ext.YMin, ext.XMax, ext.YMax
        else:
            xmin, ymin = data[:, 0].min(), data[:, 1].min()
            xmax, ymax = data[:, 0].max(), data[:, 1].max()
        width, height = xmax - xmin, ymax - ymin
        if width <= 0 and height <= 0:
            _fail(messages, "The output extent has no area.")
        pixel = float(p["cell_size"].value) if p["cell_size"].value else max(width, height) / AUTO_CELLS
        cols = max(1, int(math.ceil(width / pixel - 1e-9)))
        nrows = max(1, int(math.ceil(height / pixel - 1e-9)))
        if cols * nrows > MANY_CELLS:
            messages.addWarningMessage(
                "The raster has %d x %d cells; this can take a long time. "
                "Consider a larger cell size." % (cols, nrows))
        messages.addMessage("Raster: %d columns x %d rows, cell size %g" % (cols, nrows, pixel))

        # Cross-validation.
        arcpy.SetProgressorLabel("Cross-validation...")
        cuthi = FastCuthi(data, s=s, alpha=alpha)
        cuthi_pred = cuthi.cross_validation_predictions()
        cuthi_scores = _scores(data[:, 2], cuthi_pred)
        idw_pred, idw_scores = None, None
        if compare:
            idw_pred = FastCuthi(data, s=0.0, alpha=idw_alpha).cross_validation_predictions()
            idw_scores = _scores(data[:, 2], idw_pred)
        for line in _score_lines(cuthi_scores, idw_scores):
            messages.addMessage(line)
        if cuthi_scores["r2"] < 0:
            messages.addWarningMessage(
                "CUTHI's R² is negative: the average of the stations predicts them "
                "better than interpolation does.")

        # Surface.
        arcpy.SetProgressor("step", "Interpolating the raster...", 0, nrows, 1)
        grid = np.empty((nrows, cols), dtype=np.float32)
        xs = xmin + (np.arange(cols) + 0.5) * pixel
        block = max(1, min(nrows, 1_000_000 // cols))
        for r0 in range(0, nrows, block):
            if getattr(arcpy.env, "isCancelled", False):
                _fail(messages, "Cancelled.")
            r1 = min(nrows, r0 + block)
            ys = ymax - (np.arange(r0, r1) + 0.5) * pixel
            gx, gy = np.meshgrid(xs, ys)
            grid[r0:r1] = cuthi.interpolate_many(
                np.column_stack([gx.ravel(), gy.ravel()])).reshape(r1 - r0, cols)
            arcpy.SetProgressorPosition(r1)
        arcpy.ResetProgressor()
        lower_left = arcpy.Point(xmin, ymax - nrows * pixel)
        raster = arcpy.NumPyArrayToRaster(grid, lower_left, pixel, pixel, NODATA)
        raster.save(out_raster)
        if sr is not None:
            arcpy.management.DefineProjection(out_raster, sr)

        # Errors at stations.
        if p["out_errors"].valueAsText:
            _write_errors(p["out_errors"].valueAsText, sr, data, oids, cuthi_pred, idw_pred)

        # Report.
        if p["out_report"].valueAsText:
            settings = {
                "Input features": features,
                "Value field": field,
                "Stations": n,
                "Coordinate system": sr.name if sr is not None else "unknown",
                "CUTHI s": "%g" % s,
                "CUTHI alpha": "%g" % alpha,
                "IDW alpha": ("%g" % idw_alpha) if compare else "not compared",
                "Raster": "%d x %d cells, cell size %g" % (cols, nrows, pixel),
            }
            _write_report(p["out_report"].valueAsText, settings, cuthi_scores, idw_scores, warnings)

        for prefix, sc in (("cuthi", cuthi_scores), ("idw", idw_scores)):
            if sc:
                for key in ("r2", "rmse", "mae"):
                    p["%s_%s" % (prefix, key)].value = sc[key]

    def postExecute(self, parameters):  # noqa: N802
        return


# ---------------------------------------------------------------- helpers

def _fail(messages, text):
    messages.addErrorMessage(text)
    raise arcpy.ExecuteError(text)


def _scores(observed, predicted):
    err = predicted - observed
    ss_tot = float(np.sum((observed - observed.mean()) ** 2))
    return {
        "r2": 1.0 - float(np.sum(err ** 2)) / ss_tot if ss_tot > 0 else float("nan"),
        "rmse": float(np.sqrt(np.mean(err ** 2))),
        "mae": float(np.mean(np.abs(err))),
    }


def _verdict(cuthi_scores, idw_scores):
    c, i = cuthi_scores["rmse"], idw_scores["rmse"]
    if c < i:
        return "CUTHI fits these stations better than IDW: RMSE %.1f%% lower." % (100.0 * (i - c) / i)
    if i < c:
        return "IDW fits these stations better than CUTHI: RMSE %.1f%% lower." % (100.0 * (c - i) / c)
    return "CUTHI and IDW fit these stations equally well."


def _score_lines(cuthi_scores, idw_scores):
    lines = ["Leave-one-out cross-validation (higher R², lower RMSE and MAE are better):",
             "           R²        RMSE        MAE",
             "  CUTHI  %8.4f  %10.4g  %10.4g" % (
                 cuthi_scores["r2"], cuthi_scores["rmse"], cuthi_scores["mae"])]
    if idw_scores:
        lines.append("  IDW    %8.4f  %10.4g  %10.4g" % (
            idw_scores["r2"], idw_scores["rmse"], idw_scores["mae"]))
        lines.append(_verdict(cuthi_scores, idw_scores))
    return lines


def _write_errors(path, sr, data, oids, cuthi_pred, idw_pred):
    folder, name = os.path.split(path)
    arcpy.management.CreateFeatureclass(folder, name, "POINT", spatial_reference=sr)
    fields = [("in_fid", "LONG"), ("observed", "DOUBLE"), ("cuthi_pred", "DOUBLE"),
              ("cuthi_err", "DOUBLE")]
    if idw_pred is not None:
        fields += [("idw_pred", "DOUBLE"), ("idw_err", "DOUBLE"), ("better", "TEXT")]
    for fname, ftype in fields:
        if ftype == "TEXT":
            arcpy.management.AddField(path, fname, ftype, field_length=5)
        else:
            arcpy.management.AddField(path, fname, ftype)
    with arcpy.da.InsertCursor(path, ["SHAPE@XY"] + [f[0] for f in fields]) as cursor:
        for i, (x, y, obs) in enumerate(data):
            row = [(float(x), float(y)), int(oids[i]), float(obs), float(cuthi_pred[i]),
                   float(cuthi_pred[i] - obs)]
            if idw_pred is not None:
                ce, ie = abs(cuthi_pred[i] - obs), abs(idw_pred[i] - obs)
                better = "CUTHI" if ce < ie else "IDW" if ie < ce else "tie"
                row += [float(idw_pred[i]), float(idw_pred[i] - obs), better]
            cursor.insertRow(row)


def _fmt(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "–"
    return "%.4f" % v if abs(v) < 1e4 else "%.4g" % v


def _write_report(path, settings, cuthi_scores, idw_scores, warnings):
    def row(name, sc, best):
        cells = "".join(
            "<td%s>%s</td>" % (' class="best"' if best.get(k) == name else "", _fmt(sc[k]))
            for k in ("r2", "rmse", "mae"))
        return "<tr><th>%s</th>%s</tr>" % (name, cells)

    best = {}
    if idw_scores:
        for k, higher in (("r2", True), ("rmse", False), ("mae", False)):
            a, b = cuthi_scores[k], idw_scores[k]
            if a != b:
                best[k] = "CUTHI" if (a > b) == higher else "IDW"
    table = row("CUTHI", cuthi_scores, best)
    if idw_scores:
        table += row("IDW", idw_scores, best)
    verdict = "<p><b>%s</b></p>" % html.escape(_verdict(cuthi_scores, idw_scores)) if idw_scores else ""
    notes = "".join("<li>%s</li>" % html.escape(w) for w in warnings)
    if cuthi_scores["r2"] < 0:
        notes += ("<li>CUTHI's R² is negative: the average of the stations predicts "
                  "them better than interpolation does.</li>")
    settings_rows = "".join("<tr><th>%s</th><td>%s</td></tr>" % (html.escape(k), html.escape(str(v)))
                            for k, v in settings.items())
    doc = """<!DOCTYPE html>
<html><head><meta charset="utf-8"><title>CUTHI cross-validation</title>
<style>
body {{ font-family: sans-serif; margin: 1.5em; color: #222; }}
table {{ border-collapse: collapse; margin: 0.5em 0 1.2em; }}
th, td {{ border: 1px solid #ccc; padding: 4px 10px; text-align: right; }}
th {{ background: #f2f2f2; text-align: left; }}
table.settings td {{ text-align: left; }}
td.best {{ background: #dff0d8; font-weight: bold; }}
.warn {{ color: #8a5a00; }}
</style></head><body>
<h2>CUTHI cross-validation</h2>
<p>Each station is left out in turn and predicted from the other stations.
Higher R² and lower RMSE and MAE are better; RMSE and MAE are in the units of the value field.
These scores measure the error at the stations, not everywhere on the map.</p>
<table><tr><th></th><th>R²</th><th>RMSE</th><th>MAE</th></tr>{table}</table>
{verdict}
{notes}
<h3>Settings</h3>
<table class="settings">{settings}</table>
<p>Please cite: {citation}</p>
</body></html>
""".format(table=table, verdict=verdict,
           notes=('<ul class="warn">%s</ul>' % notes) if notes else "",
           settings=settings_rows, citation=html.escape(CITATION))
    with open(path, "w", encoding="utf-8") as fh:
        fh.write(doc)
