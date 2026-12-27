# CUTHI Interpolation for ArcGIS Pro

A Python toolbox that creates a CUTHI raster from a point layer and compares CUTHI with IDW by leave-one-out cross-validation.

## Install (no programming needed)
You need ArcGIS Pro, which runs only on Windows. On Linux or macOS, use the free [QGIS plugin](../qgis_plugin/README.md), which does the same. The tool uses only what comes with it, and needs no extension licence such as Spatial Analyst.

**Step 1: download the files.**
1. Go to https://github.com/bambiker/interpolation.
2. Click the green **Code** button, then **Download ZIP**. Your browser saves a file called `interpolation-main.zip`, usually in your **Downloads** folder.
3. Right-click the file, choose **Extract All…**, then **Extract**. You now have a folder called `interpolation-main`. ArcGIS can't read files that are still inside the zip, so don't skip this step.
4. Inside it, open the folder `arcgis_toolbox`. It has two files the tool needs, `CUTHI.pyt` and `fast_cuthi.py`. Keep them together in the same folder. You can move the whole `arcgis_toolbox` folder somewhere permanent, such as **Documents**, before the next step.

**Step 2: add the toolbox to ArcGIS Pro.**
1. Open your project in ArcGIS Pro.
2. Open the **Catalog** pane: on the **View** tab, click **Catalog Pane**.
3. In the Catalog pane, right-click **Toolboxes** and choose **Add Toolbox**.
4. Browse to the `arcgis_toolbox` folder, select `CUTHI.pyt` and click **OK**.

**Step 3: open the tool.** In the Catalog pane, expand **Toolboxes → CUTHI.pyt** and double-click **CUTHI Interpolation (compare with IDW)**. The tool opens in the Geoprocessing pane.

## Try it with sample data
You can try the tool on 60 [sample temperature stations](../sample_data) in two ways.

### The easy way: copy and paste one script
This script downloads the toolbox and the sample stations by itself, so it works even before Step 2. You need an internet connection.
1. In ArcGIS Pro, on the **Analysis** tab, click the arrow under **Python** and choose **Python Window**. A panel opens at the bottom.
2. Copy all of the code below and paste it into the bottom line of the Python window.
3. Press **Enter** (press it again if nothing happens). It takes a few seconds.
```python
import os
import urllib.request

import arcpy

base = "https://raw.githubusercontent.com/bambiker/interpolation/main/"
folder = arcpy.env.scratchFolder   # a temporary folder that ArcGIS Pro provides

# Download the toolbox
for name in ("CUTHI.pyt", "fast_cuthi.py"):
    urllib.request.urlretrieve(base + "arcgis_toolbox/" + name, os.path.join(folder, name))

# 60 temperature stations (x, y in metres, UTM zone 36N); 20 of them are clustered
csv = os.path.join(folder, "cuthi_stations.csv")
urllib.request.urlretrieve(base + "sample_data/stations.csv", csv)
stations = arcpy.management.XYTableToPoint(
    csv, os.path.join(arcpy.env.scratchGDB, "cuthi_stations"), "x", "y",
    coordinate_system=arcpy.SpatialReference(32636))[0]

arcpy.ImportToolbox(os.path.join(folder, "CUTHI.pyt"))
result = arcpy.cuthi.CuthiInterpolation(
    in_features=stations,
    z_field="temperature",
    out_raster=os.path.join(folder, "cuthi_temperature.tif"),
    cell_size=1000,
    out_report=os.path.join(folder, "cuthi_report.html"))
print(result.getMessages())
print("Files saved in:", folder)
```
The messages should include:
```
  CUTHI    0.9480      0.6711      0.441
  IDW      0.6195       1.815       1.298
CUTHI fits these stations better than IDW: RMSE 63.0% lower.
```
R² closer to 1 and RMSE closer to 0 are better, so here CUTHI is much better than IDW. The last line shows the folder with the CUTHI raster (`cuthi_temperature.tif`) and the report (`cuthi_report.html`, which opens in a web browser). To see the raster on the map, drag `cuthi_temperature.tif` from that folder into the map, or add it with **Map → Add Data**.

This example hasn't been run in ArcGIS Pro yet. If it fails, please [open an issue](https://github.com/bambiker/interpolation/issues) with the error message.

### Without code: click through the tool
1. Download the sample stations: open [stations.csv](https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv), right-click the page, choose **Save As…** and save it as `stations.csv`. It is also in the `sample_data` folder of the ZIP from Step 1.
2. On the **Analysis** tab, click **Tools**, search for **XY Table To Point** and open it.
3. Set **Input Table** to `stations.csv`, **X Field** to `x`, **Y Field** to `y`.
4. For **Coordinate System**, click the globe button, search for `32636`, choose **WGS 1984 UTM Zone 36N** and click **OK**. Click **Run**. The stations appear on the map.
5. Open the CUTHI tool (Step 3 above). Set **Input point features** to the new stations layer, **Value field** to `temperature` (not `x` or `y`, which are the stations' position), choose where to save the **Output CUTHI raster**, and set **Output cell size** to `1000`.
6. Click **Run**. When it finishes, click **View Details** at the bottom of the tool to see the CUTHI and IDW scores.

## Use it on your own data
1. Add your stations to the map as a point layer (for example with **XY Table To Point** as above, or from a shapefile or geodatabase). Each station needs a number to interpolate, such as temperature or rainfall.
2. Make sure the layer uses a projected coordinate system measured in metres, such as UTM. If your coordinates are latitude and longitude (degrees), use the **Project** tool first and choose the UTM zone of your area.
3. Open the tool, choose your layer and the value field, choose where to save the raster, and click **Run**.
4. Click **View Details**: if CUTHI's R² is higher than IDW's, CUTHI fits your stations better.

## All the settings
You can leave every setting at its default, except the output raster. This is what each one does:

| Input | Meaning |
|---|---|
| Input point features | Points or multipoints. Use a projected coordinate system, such as UTM; the tool warns about latitude/longitude. |
| Value field | The numeric field to interpolate, such as temperature. Points without a value are skipped. The tool warns if the field holds the stations' x or y coordinates. |
| Output CUTHI raster | For example a `.tif` file or a raster in a file geodatabase. |
| CUTHI hiding power s | Strength of the hiding effect (default 0.5; 0 gives plain IDW). |
| CUTHI distance power alpha | Default 2. The author's sensitivity tests suggest alpha = 0 may improve CUTHI in some scenarios; cross-validation shows which gives better estimates between stations. **Warning:** with alpha = 0 the map does not pass through the measured values: close to a station it can jump to a different value. Cross-validation doesn't detect this. To keep the measured values on the map, use alpha above 0, such as the default 2. |
| Compare with IDW | Also cross-validates IDW (on by default). |
| IDW distance power | The IDW power used in the comparison (default 2). |
| Output cell size | Empty means 200 cells along the longer side. |
| Output extent | Empty means the extent of the points. |
| Output cross-validation errors | Optional point feature class with each station's observed value, the CUTHI and IDW predictions, their errors, and `better`, the method that was closer. |
| Output comparison report | Optional HTML page with R², RMSE and MAE side by side. |

The cross-validation scores also appear in the tool's messages and as output values, which ModelBuilder and Python scripts can use.

**How to read the scores.** Cross-validation hides one station at a time, estimates its value from all the other stations, and compares the estimate with the real value.
* **R²** (R squared): 1 is perfect, 0 is no better than using the average of all stations. A negative R² means interpolation is worse than just using the average.
* **RMSE** and **MAE**: the typical error, in the units of your data (for example °C). Smaller is better. RMSE gives more weight to large errors.

## From Python
```python
arcpy.ImportToolbox(r"C:\path\to\CUTHI.pyt")
result = arcpy.cuthi.CuthiInterpolation("stations", "temp", r"C:\data\surface.tif")
print(result.getOutput(3))   # CUTHI cross-validation R²
```

## For developers
`fast_cuthi.py` here is a copy of [`fast_cuthi/fast_cuthi.py`](../fast_cuthi/fast_cuthi.py). Edit the original and copy it here.

Please cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030
