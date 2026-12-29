# CUTHI against IDW in QGIS, in colour. Paste into Plugins > Python Console > Show Editor and press Run Script.
# Needs the CUTHI Interpolation plugin and an internet connection.
import os
import tempfile
import urllib.request

import processing
from qgis.core import (QgsColorRampShader, QgsLineSymbol, QgsMarkerSymbol, QgsProject, QgsProperty,
                       QgsRasterContourRenderer, QgsRasterLayer, QgsRasterShader, QgsRectangle,
                       QgsSingleBandPseudoColorRenderer, QgsSingleSymbolRenderer, QgsStyle,
                       QgsSymbolLayer, QgsVectorLayer)
from qgis.PyQt.QtCore import QUrl
from qgis.utils import iface

SAMPLE = "stations_gap.csv"   # no stations in the north-east; "stations.csv" has all 60 stations
VMIN, VMAX, STEP = 15, 29, 2  # colour range and contour interval (deg C)

# Stations
url = "https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/" + SAMPLE
path = os.path.join(tempfile.gettempdir(), SAMPLE)
urllib.request.urlretrieve(url, path)
uri = QUrl.fromLocalFile(path).toString() + "?delimiter=,&xField=x&yField=y&crs=EPSG:32636"
stations = QgsVectorLayer(uri, "Stations (measured)", "delimitedtext")
print("Stations:", stations.featureCount())

ramp = QgsStyle.defaultStyle().colorRamp("Viridis")


def surface_layers(name, s):
    """Run the tool on the full 100 x 100 km area; return (contours, coloured map)."""
    result = processing.run("cuthi:cuthiinterpolation", {
        "INPUT": stations, "FIELD": "temperature", "S": s,
        "EXTENT": "650000,750000,3450000,3550000 [EPSG:32636]",
        "PIXEL_SIZE": 1000, "OUTPUT": "TEMPORARY_OUTPUT"})
    print("%-5s R2 %.3f  RMSE %.3f" % (name, result["CUTHI_R2"], result["CUTHI_RMSE"]))
    surface = QgsRasterLayer(result["OUTPUT"], name + " temperature (deg C)")
    function = QgsColorRampShader(VMIN, VMAX, ramp)
    function.setColorRampType(QgsColorRampShader.Interpolated)
    function.setColorRampItemList([
        QgsColorRampShader.ColorRampItem(v, ramp.color((v - VMIN) / (VMAX - VMIN)), str(v))
        for v in range(VMIN, VMAX + 1)])
    shader = QgsRasterShader()
    shader.setRasterShaderFunction(function)
    surface.setRenderer(QgsSingleBandPseudoColorRenderer(surface.dataProvider(), 1, shader))
    contours = QgsRasterLayer(result["OUTPUT"], name + " contours")
    lines = QgsRasterContourRenderer(contours.dataProvider())
    lines.setInputBand(1)
    lines.setContourInterval(STEP)
    lines.setContourIndexInterval(0)
    lines.setContourSymbol(QgsLineSymbol.createSimple({"color": "white", "width": "0.3"}))
    contours.setRenderer(lines)
    return contours, surface


# Stations, filled with the measured value on the same colours
symbol = QgsMarkerSymbol.createSimple({"name": "circle", "size": "2.2", "outline_color": "black"})
symbol.symbolLayer(0).setDataDefinedProperty(
    QgsSymbolLayer.PropertyFillColor,
    QgsProperty.fromExpression("ramp_color('Viridis', scale_linear(\"temperature\", %g, %g, 0, 1))" % (VMIN, VMAX)))
stations.setRenderer(QgsSingleSymbolRenderer(symbol))

# Stations on top, then a CUTHI group and an IDW group. Untick CUTHI to see IDW.
project = QgsProject.instance()
root = project.layerTreeRoot()
project.addMapLayer(stations, False)
root.insertLayer(0, stations)
for i, (name, s) in enumerate((("CUTHI", 0.5), ("IDW", 0)), start=1):   # s = 0 is plain IDW
    group = root.insertGroup(i, name)
    for layer in surface_layers(name, s):
        project.addMapLayer(layer, False)
        group.addLayer(layer)
project.setCrs(stations.crs())
iface.mapCanvas().setExtent(QgsRectangle(648000, 3448000, 752000, 3552000))
iface.mapCanvas().refresh()
