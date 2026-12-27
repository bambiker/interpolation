"""Processing algorithm: CUTHI interpolation with a cross-validation comparison against IDW."""
import html
import math
import os
import warnings as py_warnings

import numpy as np
from osgeo import gdal
from qgis.core import (
    QgsColorRampShader,
    QgsCoordinateReferenceSystem,
    QgsFeature,
    QgsFeatureRequest,
    QgsFeatureSink,
    QgsField,
    QgsFields,
    QgsGeometry,
    QgsPointXY,
    QgsProcessing,
    QgsProcessingAlgorithm,
    QgsProcessingException,
    QgsProcessingLayerPostProcessorInterface,
    QgsProcessingOutputNumber,
    QgsProcessingParameterBoolean,
    QgsProcessingParameterExtent,
    QgsProcessingParameterFeatureSink,
    QgsProcessingParameterFeatureSource,
    QgsProcessingParameterField,
    QgsProcessingParameterFileDestination,
    QgsProcessingParameterNumber,
    QgsProcessingParameterRasterDestination,
    QgsRasterFileWriter,
    QgsRasterShader,
    QgsSingleBandPseudoColorRenderer,
    QgsStyle,
    QgsWkbTypes,
)
from qgis.PyQt.QtCore import QCoreApplication, QVariant
from qgis.PyQt.QtGui import QIcon

from .fast_cuthi import FastCuthi

CITATION = (
    "Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting "
    "Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. "
    "https://doi.org/10.3390/sci7010030"
)
AUTO_CELLS = 200          # automatic cell size: this many cells along the longer side
MANY_CELLS = 25_000_000   # warn above this many raster cells
COLOUR_STEPS = 20         # colour stops of the surface, linear in between


class CuthiInterpolationAlgorithm(QgsProcessingAlgorithm):
    INPUT = "INPUT"
    FIELD = "FIELD"
    S = "S"
    ALPHA = "ALPHA"
    COMPARE = "COMPARE_IDW"
    IDW_ALPHA = "IDW_ALPHA"
    EXTENT = "EXTENT"
    PIXEL_SIZE = "PIXEL_SIZE"
    OUTPUT = "OUTPUT"
    ERRORS = "ERRORS"
    REPORT = "REPORT"

    # ------------------------------------------------------------------ metadata
    def tr(self, text):
        return QCoreApplication.translate("CuthiInterpolation", text)

    def createInstance(self):  # noqa: N802 (QGIS API name)
        return CuthiInterpolationAlgorithm()

    def name(self):
        return "cuthiinterpolation"

    def displayName(self):  # noqa: N802
        return self.tr("CUTHI interpolation (compare with IDW)")

    def group(self):
        return self.tr("Interpolation")

    def groupId(self):  # noqa: N802
        return "interpolation"

    def icon(self):
        return QIcon(os.path.join(os.path.dirname(__file__), "icon.svg"))

    def shortHelpString(self):  # noqa: N802
        return self.tr(
            "<p>Creates a raster surface from a point layer with CUTHI "
            "(\"Clusters Unifying Through Hiding\" Interpolation), an improvement of "
            "Inverse Distance Weighting (IDW). A station that is hidden behind other "
            "stations, seen from the point being estimated, gets less weight. This "
            "removes IDW's bias towards clusters of stations and its bull's-eye "
            "artifacts.</p>"
            "<p><b>Cross-validation:</b> each station is left out in turn and "
            "predicted from the others. The tool reports R², RMSE and MAE for "
            "CUTHI and, if selected, for IDW, so you can see which method fits your "
            "data better. RMSE and MAE are in the units of the value field. A "
            "negative R² means that using the average value would be better than "
            "interpolating.</p>"
            "<p><b>s</b>: strength of the hiding effect (0 gives plain IDW). "
            "<b>alpha</b>: distance power. The author's sensitivity tests suggest "
            "that alpha = 0 may improve CUTHI in some scenarios. With alpha = 0 the "
            "surface does not pass through the measured values.</p>"
            "<p><b>Use a projected layer</b> (for example UTM). With latitude and "
            "longitude, distances and angles are distorted.</p>"
            "<p>Computation time grows with the square of the number of stations "
            "for every raster cell.</p>"
            "<p>Please cite: " + CITATION + "</p>"
        )

    # ---------------------------------------------------------------- parameters
    def initAlgorithm(self, config=None):  # noqa: N802
        self.addParameter(QgsProcessingParameterFeatureSource(
            self.INPUT, self.tr("Point layer (stations)"), [QgsProcessing.TypeVectorPoint]))
        self.addParameter(QgsProcessingParameterField(
            self.FIELD, self.tr("Value field"), parentLayerParameterName=self.INPUT,
            type=QgsProcessingParameterField.Numeric))
        self.addParameter(QgsProcessingParameterNumber(
            self.S, self.tr("CUTHI hiding power s"),
            QgsProcessingParameterNumber.Double, 0.5, minValue=0.0))
        self.addParameter(QgsProcessingParameterNumber(
            self.ALPHA, self.tr("CUTHI distance power alpha"),
            QgsProcessingParameterNumber.Double, 2.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterBoolean(
            self.COMPARE, self.tr("Compare with IDW (cross-validation)"), True))
        self.addParameter(QgsProcessingParameterNumber(
            self.IDW_ALPHA, self.tr("IDW distance power (for the comparison)"),
            QgsProcessingParameterNumber.Double, 2.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterExtent(
            self.EXTENT, self.tr("Output extent (default: extent of the stations)"),
            optional=True))
        self.addParameter(QgsProcessingParameterNumber(
            self.PIXEL_SIZE,
            self.tr("Cell size (0 = automatic, %d cells along the longer side)") % AUTO_CELLS,
            QgsProcessingParameterNumber.Double, 0.0, minValue=0.0))
        self.addParameter(QgsProcessingParameterRasterDestination(
            self.OUTPUT, self.tr("CUTHI surface")))
        self.addParameter(QgsProcessingParameterFeatureSink(
            self.ERRORS, self.tr("Cross-validation errors at stations"),
            QgsProcessing.TypeVectorPoint, optional=True, createByDefault=True))
        self.addParameter(QgsProcessingParameterFileDestination(
            self.REPORT, self.tr("Comparison report"), self.tr("HTML files (*.html)"),
            optional=True, createByDefault=True))
        for prefix, label in (("CUTHI", "CUTHI"), ("IDW", "IDW")):
            self.addOutput(QgsProcessingOutputNumber(prefix + "_R2", self.tr(label + " cross-validation R²")))
            self.addOutput(QgsProcessingOutputNumber(prefix + "_RMSE", self.tr(label + " cross-validation RMSE")))
            self.addOutput(QgsProcessingOutputNumber(prefix + "_MAE", self.tr(label + " cross-validation MAE")))

    # ---------------------------------------------------------------- processing
    def processAlgorithm(self, parameters, context, feedback):  # noqa: N802
        source = self.parameterAsSource(parameters, self.INPUT, context)
        if source is None:
            raise QgsProcessingException(self.invalidSourceError(parameters, self.INPUT))
        field = self.parameterAsString(parameters, self.FIELD, context)
        s = self.parameterAsDouble(parameters, self.S, context)
        alpha = self.parameterAsDouble(parameters, self.ALPHA, context)
        compare = self.parameterAsBool(parameters, self.COMPARE, context)
        idw_alpha = self.parameterAsDouble(parameters, self.IDW_ALPHA, context)
        crs = source.sourceCrs()
        warnings = []

        # Stations: one row per point (each part of a multipoint counts).
        field_index = source.fields().lookupField(field)
        if field_index < 0:
            raise QgsProcessingException(self.tr("Field not found: %s") % field)
        request = QgsFeatureRequest().setSubsetOfAttributes([field_index])
        rows, skipped = [], 0
        for feature in source.getFeatures(request):
            value = feature[field_index]
            geom = feature.geometry()
            if value is None or geom is None or geom.isEmpty() or \
                    (isinstance(value, QVariant) and value.isNull()):
                skipped += 1
                continue
            try:
                value = float(value)
            except (TypeError, ValueError):
                skipped += 1
                continue
            if not math.isfinite(value):
                skipped += 1
                continue
            for vertex in geom.vertices():
                rows.append((vertex.x(), vertex.y(), value, feature.id()))
        if skipped:
            warnings.append(self.tr("Skipped %d feature(s) without a value or geometry.") % skipped)
        if len(rows) < 3:
            raise QgsProcessingException(self.tr("At least 3 stations with values are needed."))
        data = np.array([r[:3] for r in rows], dtype=np.float64)
        feature_ids = [r[3] for r in rows]
        n = len(data)
        feedback.pushInfo(self.tr("%d stations") % n)

        if crs.isGeographic():
            warnings.append(self.tr(
                "The layer uses latitude/longitude (%s). Distances and angles are "
                "distorted; reproject the layer to a projected CRS (for example UTM) "
                "for correct results.") % crs.authid())
        if alpha == 0:
            warnings.append(self.tr(
                "With alpha = 0 the surface does not pass through the measured values: "
                "close to a station it can jump to a different value. Cross-validation "
                "does not detect this. Use alpha above 0 to keep the measured values."))
        for column, axis in ((0, "X"), (1, "Y")):
            if np.ptp(data[:, 2]) > 0 and np.allclose(data[:, 2], data[:, column], rtol=1e-6):
                warnings.append(self.tr(
                    "The value field \"%s\" holds the stations' %s coordinates, so the map only "
                    "shows position. Choose the field with the measured values.") % (field, axis))
        if n < 20:
            warnings.append(self.tr(
                "Only %d stations. CUTHI's advantage over IDW usually appears with "
                "more than about 20 stations.") % n)
        for w in warnings:
            _warn(feedback, w)

        # Raster grid.
        extent = self.parameterAsExtent(parameters, self.EXTENT, context, crs)
        if extent is None or extent.isNull() or extent.isEmpty():
            xmin, ymin = data[:, 0].min(), data[:, 1].min()
            xmax, ymax = data[:, 0].max(), data[:, 1].max()
        else:
            xmin, xmax = extent.xMinimum(), extent.xMaximum()
            ymin, ymax = extent.yMinimum(), extent.yMaximum()
        width, height = xmax - xmin, ymax - ymin
        if width <= 0 and height <= 0:
            raise QgsProcessingException(self.tr("The output extent has no area."))
        pixel = self.parameterAsDouble(parameters, self.PIXEL_SIZE, context)
        if pixel <= 0:
            pixel = max(width, height) / AUTO_CELLS
        cols = max(1, int(math.ceil(width / pixel - 1e-9)))
        nrows = max(1, int(math.ceil(height / pixel - 1e-9)))
        if cols * nrows > MANY_CELLS:
            _warn(feedback, self.tr(
                "The raster has %d x %d cells; this can take a long time. "
                "Consider a larger cell size.") % (cols, nrows))
        feedback.pushInfo(self.tr("Raster: %d columns x %d rows, cell size %g") % (cols, nrows, pixel))

        # Cross-validation first: it is quick and tells the user how good the surface is.
        feedback.setProgressText(self.tr("Cross-validation"))
        cuthi = FastCuthi(data, s=s, alpha=alpha)
        cuthi_pred = cuthi.cross_validation_predictions()
        cuthi_scores = _scores(data[:, 2], cuthi_pred)
        idw_pred, idw_scores = None, None
        if compare:
            idw = FastCuthi(data, s=0.0, alpha=idw_alpha)   # s = 0 is exactly IDW
            idw_pred = idw.cross_validation_predictions()
            idw_scores = _scores(data[:, 2], idw_pred)
        if feedback.isCanceled():
            return {}
        self._log_scores(feedback, cuthi_scores, idw_scores)

        # Surface.
        feedback.setProgressText(self.tr("Interpolating the raster"))
        output = self.parameterAsOutputLayer(parameters, self.OUTPUT, context)
        with py_warnings.catch_warnings():
            py_warnings.simplefilter("ignore", FutureWarning)  # GDAL's exceptions notice
            low, high = self._write_raster(
                output, cuthi, xmin, ymax, pixel, cols, nrows, crs, feedback)
        if feedback.isCanceled():
            return {}
        if context.willLoadLayerOnCompletion(output):
            # QGIS does not take ownership of the post-processor, so keep a reference.
            self._colours = _SurfaceColours(low, high)
            _KEEP_ALIVE[:] = _KEEP_ALIVE[-9:] + [self._colours]
            context.layerToLoadOnCompletionDetails(output).setPostProcessor(self._colours)

        results = {self.OUTPUT: output}
        for prefix, sc in (("CUTHI", cuthi_scores), ("IDW", idw_scores)):
            if sc:
                for key in ("r2", "rmse", "mae"):
                    results["%s_%s" % (prefix, key.upper())] = sc[key]

        # Errors at stations.
        errors_id = self._write_errors(parameters, context, crs, data, feature_ids,
                                       cuthi_pred, idw_pred)
        if errors_id is not None:
            results[self.ERRORS] = errors_id

        # HTML report.
        report = self.parameterAsFileOutput(parameters, self.REPORT, context)
        if report:
            settings = {
                "Point layer": source.sourceName(),
                "Value field": field,
                "Stations": n,
                "CRS": crs.authid() or crs.description(),
                "CUTHI s": "%g" % s,
                "CUTHI alpha": "%g" % alpha,
                "IDW alpha": ("%g" % idw_alpha) if compare else "not compared",
                "Raster": "%d x %d cells, cell size %g" % (cols, nrows, pixel),
            }
            _write_report(report, settings, cuthi_scores, idw_scores, warnings)
            results[self.REPORT] = report
        return results

    def _log_scores(self, feedback, cuthi_scores, idw_scores):
        feedback.pushInfo(self.tr("Leave-one-out cross-validation (lower RMSE/MAE and higher R² are better):"))
        feedback.pushInfo("           R²        RMSE        MAE")
        feedback.pushInfo("  CUTHI  %8.4f  %10.4g  %10.4g" % (
            cuthi_scores["r2"], cuthi_scores["rmse"], cuthi_scores["mae"]))
        if idw_scores:
            feedback.pushInfo("  IDW    %8.4f  %10.4g  %10.4g" % (
                idw_scores["r2"], idw_scores["rmse"], idw_scores["mae"]))
            feedback.pushInfo(_verdict(cuthi_scores, idw_scores))
        if cuthi_scores["r2"] < 0:
            _warn(feedback, self.tr(
                "CUTHI's R² is negative: the average of the stations predicts them "
                "better than interpolation does."))

    def _write_raster(self, path, model, xmin, ymax, pixel, cols, nrows, crs, feedback):
        driver_name = QgsRasterFileWriter.driverForExtension(os.path.splitext(path)[1]) or "GTiff"
        driver = gdal.GetDriverByName(driver_name)
        if driver is None:
            raise QgsProcessingException(self.tr("No GDAL driver for %s") % path)
        options = ["COMPRESS=DEFLATE", "TILED=YES"] if driver_name == "GTiff" else []
        ds = driver.Create(path, cols, nrows, 1, gdal.GDT_Float32, options)
        if ds is None:
            raise QgsProcessingException(self.tr("Could not create %s") % path)
        ds.SetGeoTransform((xmin, pixel, 0.0, ymax, 0.0, -pixel))
        if crs.isValid():
            ds.SetProjection(crs.toWkt(QgsCoordinateReferenceSystem.WKT_PREFERRED_GDAL))
        band = ds.GetRasterBand(1)
        band.SetNoDataValue(-3.4e38)
        xs = xmin + (np.arange(cols) + 0.5) * pixel
        low, high = math.inf, -math.inf
        block = max(1, min(nrows, 1_000_000 // cols))
        for r0 in range(0, nrows, block):
            if feedback.isCanceled():
                break
            r1 = min(nrows, r0 + block)
            ys = ymax - (np.arange(r0, r1) + 0.5) * pixel
            gx, gy = np.meshgrid(xs, ys)
            values = model.interpolate_many(np.column_stack([gx.ravel(), gy.ravel()]))
            low, high = min(low, float(values.min())), max(high, float(values.max()))
            band.WriteArray(values.reshape(r1 - r0, cols).astype(np.float32), 0, r0)
            feedback.setProgress(100.0 * r1 / nrows)
        band.FlushCache()
        ds = None  # closes the file
        return low, high

    def _write_errors(self, parameters, context, crs, data, feature_ids, cuthi_pred, idw_pred):
        fields = QgsFields()
        fields.append(QgsField("feature_id", QVariant.LongLong))
        fields.append(QgsField("observed", QVariant.Double))
        fields.append(QgsField("cuthi_pred", QVariant.Double))
        fields.append(QgsField("cuthi_err", QVariant.Double))
        if idw_pred is not None:
            fields.append(QgsField("idw_pred", QVariant.Double))
            fields.append(QgsField("idw_err", QVariant.Double))
            fields.append(QgsField("better", QVariant.String, len=5))
        sink, dest_id = self.parameterAsSink(parameters, self.ERRORS, context, fields,
                                             QgsWkbTypes.Point, crs)
        if sink is None:
            return None
        for i, (x, y, obs) in enumerate(data):
            f = QgsFeature(fields)
            f.setGeometry(QgsGeometry.fromPointXY(QgsPointXY(x, y)))
            attrs = [int(feature_ids[i]), float(obs), float(cuthi_pred[i]), float(cuthi_pred[i] - obs)]
            if idw_pred is not None:
                ce, ie = abs(cuthi_pred[i] - obs), abs(idw_pred[i] - obs)
                better = "CUTHI" if ce < ie else "IDW" if ie < ce else "tie"
                attrs += [float(idw_pred[i]), float(idw_pred[i] - obs), better]
            f.setAttributes(attrs)
            sink.addFeature(f, QgsFeatureSink.FastInsert)
        return dest_id


_KEEP_ALIVE = []


class _SurfaceColours(QgsProcessingLayerPostProcessorInterface):
    """Shows the loaded surface in Viridis colours instead of QGIS's default grey."""

    def __init__(self, low, high):
        super().__init__()
        self.low, self.high = low, high

    def postProcessLayer(self, layer, context, feedback):  # noqa: N802
        ramp = QgsStyle.defaultStyle().colorRamp("Viridis")
        if ramp is None or not self.high > self.low:
            return                                  # keep QGIS's default style
        function = QgsColorRampShader(self.low, self.high, ramp)
        function.setColorRampType(QgsColorRampShader.Interpolated)
        items = []
        for i in range(COLOUR_STEPS + 1):
            value = self.low + (self.high - self.low) * i / COLOUR_STEPS
            items.append(QgsColorRampShader.ColorRampItem(
                value, ramp.color(i / COLOUR_STEPS), "%.4g" % value))
        function.setColorRampItemList(items)
        shader = QgsRasterShader()
        shader.setRasterShaderFunction(function)
        renderer = QgsSingleBandPseudoColorRenderer(layer.dataProvider(), 1, shader)
        renderer.setClassificationMin(self.low)
        renderer.setClassificationMax(self.high)
        layer.setRenderer(renderer)
        layer.triggerRepaint()


def _warn(feedback, message):
    # pushWarning exists from QGIS 3.16; reportError(…, False) is the older equivalent.
    if hasattr(feedback, "pushWarning"):
        feedback.pushWarning(message)
    else:
        feedback.reportError(message, False)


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
        notes += "<li>CUTHI's R² is negative: the average of the stations predicts them better than interpolation does.</li>"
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


def _fmt(v):
    if v is None or (isinstance(v, float) and math.isnan(v)):
        return "–"
    return "%.4f" % v if abs(v) < 1e4 else "%.4g" % v
