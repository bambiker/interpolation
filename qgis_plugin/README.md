# CUTHI Interpolation for QGIS

A QGIS Processing tool that creates a CUTHI raster from a point layer and compares CUTHI with IDW by leave-one-out cross-validation.

## Install
1. Build `cuthi_interpolation.zip`: run `python build_zip.py` in this folder.
2. In QGIS: **Plugins → Manage and Install Plugins → Install from ZIP**, choose the zip, then **Install Plugin**.
3. Open the **Processing Toolbox** and find **CUTHI → Interpolation → CUTHI interpolation (compare with IDW)**.

Works with QGIS 3.16 or later. It uses NumPy and GDAL, which come with QGIS.

## Try it
After installing the plugin, open **Plugins → Python Console**, click **Show Editor**, paste this, and click **Run Script**. It downloads the [sample stations](../sample_data) and runs the tool:
```python
import os
import tempfile
import urllib.request

import processing
from qgis.PyQt.QtCore import QUrl

# 60 temperature stations (x, y in metres, UTM zone 36N); 20 of them are clustered
url = "https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv"
path = os.path.join(tempfile.gettempdir(), "cuthi_stations.csv")
urllib.request.urlretrieve(url, path)
uri = QUrl.fromLocalFile(path).toString() + "?delimiter=,&xField=x&yField=y&crs=EPSG:32636"
layer = QgsVectorLayer(uri, "stations", "delimitedtext")
QgsProject.instance().addMapLayer(layer)

result = processing.runAndLoadResults("cuthi:cuthiinterpolation", {
    "INPUT": layer,
    "FIELD": "temperature",
    "PIXEL_SIZE": 1000,
    "OUTPUT": "TEMPORARY_OUTPUT",
    "ERRORS": "TEMPORARY_OUTPUT",
    "REPORT": "TEMPORARY_OUTPUT",
})
print("CUTHI: R2 %.3f  RMSE %.3f" % (result["CUTHI_R2"], result["CUTHI_RMSE"]))
print("IDW:   R2 %.3f  RMSE %.3f" % (result["IDW_R2"], result["IDW_RMSE"]))
print("Report:", result["REPORT"])
```
Output in the console:
```
CUTHI: R2 0.948  RMSE 0.671
IDW:   R2 0.620  RMSE 1.815
```
The map gets three new layers: the stations, the CUTHI surface and the cross-validation errors. Open the report file to see the comparison table.

Without Python: download [stations.csv](https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv), add it with **Layer → Add Layer → Add Delimited Text Layer** (X field `x`, Y field `y`, CRS EPSG:32636), and run the tool from the Processing Toolbox with the value field `temperature`.

## Inputs
| Input | Meaning |
|---|---|
| Point layer (stations) | Use a projected CRS, such as UTM. Latitude/longitude distorts distances and angles; the tool warns about it. |
| Value field | The numeric field to interpolate. Features without a value are skipped. |
| CUTHI hiding power s | Strength of the hiding effect (default 0.5; 0 gives plain IDW). |
| CUTHI distance power alpha | Default 2. The author's sensitivity tests suggest alpha = 0 can improve CUTHI; cross-validation shows which is better for your data. |
| Compare with IDW | Also cross-validates IDW (on by default). |
| IDW distance power | The IDW power used in the comparison (default 2). |
| Output extent | Default: the extent of the stations. |
| Cell size | 0 means automatic: 200 cells along the longer side. |

## Outputs
* **CUTHI surface**: a GeoTIFF raster.
* **Cross-validation errors at stations**: a point layer with the observed value, the CUTHI and IDW leave-one-out predictions, their errors, and which method was closer (`better`). Colour it by `cuthi_err` or `better` to see where each method struggles.
* **Comparison report**: an HTML page with R², RMSE and MAE for CUTHI and IDW side by side, the better value highlighted, and the settings used. The same numbers appear in the Processing log.

Cross-validation leaves each station out in turn and predicts it from the others. Higher R² and lower RMSE and MAE are better; RMSE and MAE are in the units of the value field. A negative R² means the average of the stations predicts them better than interpolation does.

## Speed
The raster is computed with [Fast CUTHI](../fast_cuthi). Time per raster cell grows with the square of the number of stations: about 1 µs with 10 stations, 35 µs with 100 and 6 ms with 1000. A 200 × 200 raster from 50 stations takes about a second.

## For developers
* `cuthi_interpolation/fast_cuthi.py` is a copy of [`fast_cuthi/fast_cuthi.py`](../fast_cuthi/fast_cuthi.py). `build_zip.py` refreshes the copy before zipping, so edit the original.
* Command-line run (the plugin folder must be on `QGIS_PLUGINPATH` and enabled with `qgis_process plugins enable cuthi_interpolation`):
  `qgis_process run cuthi:cuthiinterpolation -- INPUT=stations.gpkg FIELD=temp OUTPUT=surface.tif ERRORS=errors.gpkg REPORT=report.html`

Please cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030
