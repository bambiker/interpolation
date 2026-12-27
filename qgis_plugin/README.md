# CUTHI Interpolation for QGIS

A QGIS Processing tool that creates a CUTHI raster from a point layer and compares CUTHI with IDW by leave-one-out cross-validation.

## Install (no programming needed)
You need [QGIS](https://qgis.org/download/) 3.16 or later. The plugin also uses NumPy and GDAL for Python:
* Windows and macOS: they come with QGIS, so there is nothing else to install.
* Linux: some systems install them separately. On Ubuntu or Debian, open a terminal (usually Ctrl+Alt+T) and run this. It installs QGIS too if you don't have it:
  ```bash
  sudo apt install qgis python3-numpy python3-gdal
  ```

**Step 1: download the plugin.** Click this link: [**cuthi_interpolation.zip**](https://github.com/bambiker/interpolation/releases/latest/download/cuthi_interpolation.zip). Your browser saves the file, usually in your **Downloads** folder. Don't unzip it: QGIS needs the zip file itself.

On a Mac, Safari may unzip the file by itself, leaving a folder called `cuthi_interpolation` instead of a zip. If so, right-click the folder and choose **Compress "cuthi_interpolation"** to get the zip back.

**Step 2: install it in QGIS.**
1. Open QGIS.
2. In the menu, choose **Plugins → Manage and Install Plugins…**.
3. On the left, click **Install from ZIP**.
4. Click the **…** button, choose the `cuthi_interpolation.zip` file you just downloaded, and click **Install Plugin**. If QGIS warns that the plugin is not from the official repository, click **Yes**.
5. Close the plugins window.

**Step 3: find the tool.**
1. In the menu, choose **Processing → Toolbox**. A panel opens on the right.
2. In its search box, type `CUTHI`.
3. Double-click **CUTHI interpolation (compare with IDW)** to open it.

To remove the plugin later: **Plugins → Manage and Install Plugins… → Installed**, choose **CUTHI Interpolation**, and click **Uninstall Plugin**.

## Try it with sample data
First install the plugin (above). Then you can try it on 60 [sample temperature stations](../sample_data) in two ways.

### The easy way: copy and paste one script
1. In QGIS, choose **Plugins → Python Console**. A panel opens at the bottom.
2. In that panel, click the **Show Editor** button (the icon with a notepad and pencil). An empty editor opens.
3. Copy all of the code below and paste it into the editor.
4. Click **Run Script** (the green triangle above the editor). You need an internet connection: the script downloads the sample stations from this page.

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
After a few seconds, the console shows:
```
CUTHI: R2 0.948  RMSE 0.671
IDW:   R2 0.620  RMSE 1.815
```
The map gets three new layers:
* **stations**: the 60 sample stations.
* **CUTHI surface**: the interpolated temperature map, from dark purple (cold) to yellow (warm).
* **Cross-validation errors at stations**: how far off CUTHI and IDW were at each station.

R² closer to 1 and RMSE closer to 0 are better, so here CUTHI is much better than IDW. To see the full comparison table, copy the file path printed after `Report:` into your web browser's address bar.

### Without code: click through the tool
1. Download the sample stations: open [stations.csv](https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv), right-click the page, choose **Save As…** (or **Save Page As…**), and save it as `stations.csv`.
2. In QGIS, choose **Layer → Add Layer → Add Delimited Text Layer…**.
3. Next to **File name**, click **…** and choose `stations.csv`.
4. Under **Geometry Definition**, choose **Point coordinates**, set **X field** to `x` and **Y field** to `y`.
5. Next to **Geometry CRS**, choose **EPSG:32636 - WGS 84 / UTM zone 36N**. If it isn't in the list, click the globe button next to it and search for `32636`.
6. Click **Add**, then **Close**. The stations appear on the map.
7. Open the tool (Step 3 above). Set **Point layer (stations)** to `stations`, **Value field** to `temperature` and **Cell size** to `1000`. Leave everything else as it is.

   > ⚠️ **Check the value field.** QGIS may select `x`, the first number column, by itself. The map then shows only the stations' position: it changes evenly from west to east. The tool warns about this in the **Log** tab.
8. Click **Run**. The results appear as new layers, and the **Log** tab shows the CUTHI and IDW scores. The values of **CUTHI surface** should run from about 15.2 to 28.3 °C.

### See CUTHI and IDW side by side
[compare_cuthi_idw.py](compare_cuthi_idw.py) makes a CUTHI map and an IDW map in the same colours, with contour lines. It uses [stations_gap.csv](../sample_data#an-area-without-stations), which has no stations in the north-east, so you can see what each method does far from any measurement. Run it like the script above: open the file, copy all of it into the Python Console editor and click **Run Script**. Then untick the **CUTHI** group in the **Layers** panel to see the IDW map under it.

## Use it on your own data
1. Load your stations as a point layer (for example from a CSV file as above, a shapefile or a GeoPackage). Each station needs a number to interpolate, such as temperature or rainfall.
2. Make sure the layer uses a projected coordinate system measured in metres, such as UTM. If your coordinates are latitude and longitude (degrees), reproject the layer first: **Vector → Data Management Tools → Reproject Layer**, and choose the UTM zone of your area.
3. Open the tool, choose your layer and the value field, and click **Run**.
4. Look at the **Log** tab: if CUTHI's R² is higher than IDW's, CUTHI fits your stations better.

## All the settings
You can leave every setting at its default. This is what each one does:

| Input | Meaning |
|---|---|
| Point layer (stations) | Use a projected CRS, such as UTM. Latitude/longitude distorts distances and angles; the tool warns about it. |
| Value field | The numeric field to interpolate, such as temperature. Features without a value are skipped. The tool warns if the field holds the stations' x or y coordinates. |
| CUTHI hiding power s | Strength of the hiding effect (default 0.5; 0 gives plain IDW). |
| CUTHI distance power alpha | Default 2. The author's sensitivity tests suggest alpha = 0 may improve CUTHI in some scenarios; cross-validation shows which gives better estimates between stations. **Warning:** with alpha = 0 the map does not pass through the measured values: close to a station it can jump to a different value. Cross-validation doesn't detect this. To keep the measured values on the map, use alpha above 0, such as the default 2. |
| Compare with IDW | Also cross-validates IDW (on by default). |
| IDW distance power | The IDW power used in the comparison (default 2). |
| Output extent | Default: the extent of the stations. |
| Cell size | 0 means automatic: 200 cells along the longer side. |

## Outputs
* **CUTHI surface**: a GeoTIFF raster, shown in Viridis colours from its lowest to its highest value. To change the colours, double-click the layer and choose **Symbology**.
* **Cross-validation errors at stations**: a point layer with the observed value, the CUTHI and IDW leave-one-out predictions, their errors, and which method was closer (`better`). Colour it by `cuthi_err` or `better` to see where each method struggles.
* **Comparison report**: an HTML page with R², RMSE and MAE for CUTHI and IDW side by side, the better value highlighted, and the settings used. The same numbers appear in the Processing log.

**How to read the scores.** Cross-validation hides one station at a time, estimates its value from all the other stations, and compares the estimate with the real value.
* **R²** (R squared): 1 is perfect, 0 is no better than using the average of all stations. A negative R² means interpolation is worse than just using the average.
* **RMSE** and **MAE**: the typical error, in the units of your data (for example °C). Smaller is better. RMSE gives more weight to large errors.

## Speed
The raster is computed with [Fast CUTHI](../fast_cuthi). Time per raster cell grows with the square of the number of stations: about 1 µs with 10 stations, 35 µs with 100 and 6 ms with 1000. A 200 × 200 raster from 50 stations takes about a second.

## For developers
* To build the zip from the repository, run `python build_zip.py` in this folder. Attach the new zip to each GitHub release under the same name, `cuthi_interpolation.zip`, because the download link above always points to the latest release.
* `cuthi_interpolation/fast_cuthi.py` is a copy of [`fast_cuthi/fast_cuthi.py`](../fast_cuthi/fast_cuthi.py). `build_zip.py` refreshes the copy before zipping, so edit the original.
* Command-line run (the plugin folder must be on `QGIS_PLUGINPATH` and enabled with `qgis_process plugins enable cuthi_interpolation`):
  `qgis_process run cuthi:cuthiinterpolation -- INPUT=stations.gpkg FIELD=temp OUTPUT=surface.tif ERRORS=errors.gpkg REPORT=report.html`

Please cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030
