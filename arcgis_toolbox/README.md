# CUTHI Interpolation for ArcGIS Pro

A Python toolbox that creates a CUTHI raster from a point layer and compares CUTHI with IDW by leave-one-out cross-validation.

## Install
1. Download both files in this folder, `CUTHI.pyt` and `fast_cuthi.py`, and keep them in the same folder.
2. In ArcGIS Pro, open the **Catalog** pane, right-click **Toolboxes**, choose **Add Toolbox**, and select `CUTHI.pyt`.
3. Open **CUTHI → CUTHI Interpolation (compare with IDW)**.

It uses only `arcpy` and NumPy, which come with ArcGIS Pro, and needs no extension licence such as Spatial Analyst.

## Inputs
| Input | Meaning |
|---|---|
| Input point features | Points or multipoints. Use a projected coordinate system, such as UTM; the tool warns about latitude/longitude. |
| Value field | The numeric field to interpolate. Points without a value are skipped. |
| Output CUTHI raster | For example a `.tif` file or a raster in a file geodatabase. |
| CUTHI hiding power s | Strength of the hiding effect (default 0.5; 0 gives plain IDW). |
| CUTHI distance power alpha | Default 2. The author's sensitivity tests suggest alpha = 0 can improve CUTHI; cross-validation shows which is better for your data. |
| Compare with IDW | Also cross-validates IDW (on by default). |
| IDW distance power | The IDW power used in the comparison (default 2). |
| Output cell size | Empty means 200 cells along the longer side. |
| Output extent | Empty means the extent of the points. |
| Output cross-validation errors | Optional point feature class with each station's observed value, the CUTHI and IDW predictions, their errors, and `better`, the method that was closer. |
| Output comparison report | Optional HTML page with R², RMSE and MAE side by side. |

The cross-validation scores also appear in the tool's messages and as output values, which ModelBuilder and Python scripts can use.

Cross-validation leaves each station out in turn and predicts it from the others. Higher R² and lower RMSE and MAE are better; RMSE and MAE are in the units of the value field. A negative R² means the average of the stations predicts them better than interpolation does.

## From Python
```python
arcpy.ImportToolbox(r"C:\path\to\CUTHI.pyt")
result = arcpy.cuthi.CuthiInterpolation("stations", "temp", r"C:\data\surface.tif")
print(result.getOutput(3))   # CUTHI cross-validation R²
```

## For developers
`fast_cuthi.py` here is a copy of [`fast_cuthi/fast_cuthi.py`](../fast_cuthi/fast_cuthi.py). Edit the original and copy it here.

Please cite: Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030
