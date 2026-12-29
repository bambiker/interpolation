# CUTHI
“Clusters Unifying Through Hiding” Interpolation  (CUTHI)

An addition to IDW interpolation that improves accuracy and eliminates the bull's-eye effect.

## In plain words
You measured something, such as temperature or rainfall, at a few places (stations), and you want to estimate it everywhere in between, for example to draw a map. That is called **interpolation**.

The most common method, **IDW** (Inverse Distance Weighting), gives every station a weight: the closer the station, the bigger its weight. IDW has two well-known problems:
* When many stations are packed close together (a **cluster**), together they get too much weight and pull the whole map toward their values.
* Around each station, the map shows rings of the same value, the **bull's-eye effect**.

**CUTHI** fixes both. A station that is hidden behind another station, as seen from the place being estimated, gets less weight. So a cluster counts roughly like one station, and the rings disappear.

## Which one should I use?
| You use… | Go to | Programming needed? |
|---|---|---|
| QGIS | [QGIS plugin](#qgis-plugin) | No |
| ArcGIS Pro | [ArcGIS Pro toolbox](#arcgis-pro-toolbox) | No |
| R | [R package](#r-package) | Copy and paste |
| Python | [Python package](#python-package): `pip install fieldstats` | Copy and paste |
| MATLAB, Julia, C, C++, Java, C#, JavaScript, Go or Rust | [Fast CUTHI](#fast-cuthi) | Yes |
| Nothing yet, I just want to see it work | [Open the notebook in Google Colab](https://colab.research.google.com/github/bambiker/interpolation/blob/main/cuthi.ipynb): it runs in your web browser, with nothing to install. Sign in with a Google account, then choose **Runtime → Run all**. | No |

Every version can also compare CUTHI with IDW on your own data, so you can see which one is more accurate for you (see [How to read the scores](#how-to-read-the-scores)).

## How to read the scores
To check how accurate a method is, **cross-validation** hides one station at a time, estimates its value from all the other stations, and compares the estimate with the real, measured value. Every tool here reports three scores:
* **R²** (R squared): 1 is perfect, 0 is no better than using the average of all stations. A negative R² means interpolation is worse than just using the average.
* **RMSE** and **MAE**: the typical error, in the units of your data (for example °C). Smaller is better. RMSE gives more weight to large errors.

## Settings
* **s**: how strongly hidden stations lose weight. The default is 0.5; 0 gives plain IDW.
* **alpha**: how fast weight drops with distance. The default is 2. The author's sensitivity tests suggest alpha = 0 may improve CUTHI in some scenarios; cross-validation shows which gives better estimates between stations.

  > ⚠️ **Warning about alpha = 0:** the map does not pass through the measured values. Distance no longer counts, so right next to a station the estimate can jump to a different value. In the [sample data](sample_data), 1 cm from a station that measured 23.7 °C, alpha = 0 gives between 24.1 and 25.1 °C depending on the direction, while alpha = 2 gives 23.7 °C. Cross-validation doesn't detect this, because it hides the station it tests. To keep the measured values on the map, use alpha above 0.
* **Coordinates**: use x and y in metres, such as UTM. Latitude and longitude in degrees distort distances and angles. In Python, the [`fieldstats` package](#python-package) also works directly with latitude and longitude.

<a id="fast-cuthi"></a>

# ⚡ Fast CUTHI (start here)
[fast_cuthi/](fast_cuthi) has an optimized CUTHI in 11 languages. It gives the same results as the original code (to floating-point rounding) and runs 8–490× faster:
* The distances between stations are computed once, not again for every point.
* There is no square root or division in the inner loop.
* The hiding factors are multiplied first and raised to the power s once (idea by Adi Ross).
* A station is dropped as soon as it is fully hidden.
* Leave-one-out cross-validation reuses the same precomputed geometry.

| Language | File |
|---|---|
| Python (NumPy) | [fast_cuthi.py](fast_cuthi/fast_cuthi.py), also the first cell of [cuthi.ipynb](cuthi.ipynb) |
| R | [fast_cuthi.R](fast_cuthi/fast_cuthi.R) |
| MATLAB / GNU Octave | [fast_cuthi/matlab/](fast_cuthi/matlab) |
| Julia | [fast_cuthi.jl](fast_cuthi/fast_cuthi.jl) |
| C | [fast_cuthi.c](fast_cuthi/fast_cuthi.c) |
| C++ | [fast_cuthi.cpp](fast_cuthi/fast_cuthi.cpp) |
| Java | [FastCuthi.java](fast_cuthi/FastCuthi.java) |
| C# | [FastCuthi.cs](fast_cuthi/FastCuthi.cs) |
| JavaScript (Node.js and browser) | [fast_cuthi.js](fast_cuthi/fast_cuthi.js) |
| Go | [fast_cuthi.go](fast_cuthi/fast_cuthi.go) |
| Rust | [fast_cuthi.rs](fast_cuthi/fast_cuthi.rs) |

Every version works the same way. Build a model once from the stations (x, y, z), then:
* interpolate as many points as you need;
* get the leave-one-out cross-validation R², or the prediction at every station to compute other errors such as RMSE;
* replace the measured values for the same stations (for example, every hour) without recomputing the geometry.

Each version also has a one-shot `fast_cuthi(x, y, stations, s, alpha)` call with the same arguments as `cuthi()`. Each file ends with the same example, so you can check that every language prints the same numbers.

## Try it in Python
The easiest way to use CUTHI in Python is the [Python package](#python-package), which installs with `pip`. The example below uses the single file `fast_cuthi.py` instead. It needs only NumPy, and is handy if you want to copy the code into your own project.

This example estimates temperatures from 60 [sample stations](sample_data) and compares CUTHI with IDW.
1. Open a terminal (see [How to open a terminal](#how-to-open-a-terminal) below).
2. Install Python and NumPy:
   * Windows: install Python from https://www.python.org/downloads/, and tick **Add python.exe to PATH** in the first screen of the installer. Then open a new terminal and run `python -m pip install numpy`.
   * macOS: install Python from https://www.python.org/downloads/, then run `python3 -m pip install numpy`.
   * Linux: Python is usually already installed. On Ubuntu or Debian, run `sudo apt install python3 python3-numpy`. On Fedora, run `sudo dnf install python3 python3-numpy`.
3. Create a new folder, for example `cuthi_test` on your desktop.
4. Open a text editor (Notepad on Windows, TextEdit on macOS in **Format → Make Plain Text** mode, **Text Editor**, gedit or Kate on Linux, or any code editor), copy all of the code below, paste it, and save it in that folder as `cuthi_example.py`.
5. In the terminal, go to the folder (for example `cd Desktop/cuthi_test`) and type `python cuthi_example.py` on Windows, or `python3 cuthi_example.py` on macOS and Linux, then press Enter.

The script downloads `fast_cuthi.py` and the sample stations from this page, so you need an internet connection.
```python
import io
import os
import urllib.request

import numpy as np

base = "https://raw.githubusercontent.com/bambiker/interpolation/main/"
if not os.path.exists("fast_cuthi.py"):                 # download Fast CUTHI once
    urllib.request.urlretrieve(base + "fast_cuthi/fast_cuthi.py", "fast_cuthi.py")
from fast_cuthi import FastCuthi

# 60 temperature stations (x, y in metres, UTM zone 36N); 20 of them are clustered
csv = urllib.request.urlopen(base + "sample_data/stations.csv").read().decode()
stations = np.loadtxt(io.StringIO(csv), delimiter=",", skiprows=1, usecols=(1, 2, 3))

cuthi = FastCuthi(stations, s=0.5, alpha=2)
idw = FastCuthi(stations, s=0, alpha=2)                 # s = 0 is plain IDW
print("Temperature at x=700000, y=3500000:")
print("  CUTHI %.2f  IDW %.2f" % (cuthi(700000, 3500000), idw(700000, 3500000)))

print("Leave-one-out cross-validation:")
for name, model in (("CUTHI", cuthi), ("IDW", idw)):
    sc = model.cross_validation_scores()
    print("  %-5s R2 %.3f  RMSE %.3f  MAE %.3f" % (name, sc["r2"], sc["rmse"], sc["mae"]))

# A 100 x 100 grid (1 km cells) for a map
xs = np.arange(650500, 750000, 1000)
ys = np.arange(3450500, 3550000, 1000)
gx, gy = np.meshgrid(xs, ys)
grid = cuthi.interpolate_many(np.column_stack([gx.ravel(), gy.ravel()])).reshape(gy.shape)
print("Grid:", grid.shape, "min %.1f max %.1f" % (grid.min(), grid.max()))
```
It prints:
```
Temperature at x=700000, y=3500000:
  CUTHI 22.02  IDW 21.32
Leave-one-out cross-validation:
  CUTHI R2 0.948  RMSE 0.671  MAE 0.441
  IDW   R2 0.620  RMSE 1.815  MAE 1.298
Grid: (100, 100) min 15.2 max 28.3
```
The true temperature at that point is 22.17 °C (the sample data comes from a known formula; see [sample_data/](sample_data)), so CUTHI's estimate is closer. In the cross-validation, CUTHI's R² is closer to 1 and its errors are less than half of IDW's.

To use your own data, save it as a CSV file with the same columns as [stations.csv](sample_data/stations.csv) (a name, then x, y and the value), put it in the folder, and change `urllib.request.urlopen(base + "sample_data/stations.csv").read().decode()` to `open("your_file.csv").read()`. Also change the point (700000, 3500000) and the grid coordinates to places in your area.

## Try it in other languages
Every version runs the same example on the sample stations and prints exactly the output above, without the grid line.

### How to open a terminal
A terminal is a window where you type commands.
* **Windows**: press the Windows key, type `cmd` and press Enter. Commands below that start with `curl` work in this window (Windows 10 and later).
* **macOS**: press Cmd+Space, type `Terminal` and press Enter.
* **Linux**: press Ctrl+Alt+T, or find **Terminal** in your applications. If `curl` isn't installed, run `sudo apt install curl` (Ubuntu or Debian).

The `sudo apt install …` commands on this page are for Ubuntu, Debian and similar systems. They ask for your password, and nothing appears on the screen while you type it. On other Linux systems, use your own package manager, such as `dnf` on Fedora.

Type each command and press Enter. To move into a folder, type `cd` and the folder name, for example `cd Desktop`.

### Steps
1. Install the language you want to use (each section below says what you need and where to get it).
2. Open a terminal and make an empty folder for the test:
   ```bash
   mkdir cuthi_test
   cd cuthi_test
   ```
3. Download the sample stations into it:
   ```bash
   curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv
   ```
4. Open the section for your language, and copy and run its commands, one line at a time:

<details><summary>R</summary>

You need R. Windows and macOS: https://cran.r-project.org. Linux: `sudo apt install r-base`. For most R users, the [R package](#r-package) is easier.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.R
Rscript fast_cuthi.R stations.csv
```

</details>

<details><summary>MATLAB / GNU Octave</summary>

You need MATLAB, or the free GNU Octave. Windows and macOS: https://octave.org/download. Linux: `sudo apt install octave`.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_model.m -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_interp.m -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_cv.m -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/matlab/fast_cuthi_sample_example.m
octave --no-gui --eval fast_cuthi_sample_example
```
In MATLAB, run `fast_cuthi_sample_example` in the folder with the downloaded files.

</details>

<details><summary>Julia</summary>

You need Julia. Windows, macOS and Linux: follow the instructions for your system at https://julialang.org/downloads/.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.jl
julia fast_cuthi.jl stations.csv
```

</details>

<details><summary>C</summary>

You need a C compiler. Linux: `sudo apt install gcc`. macOS: `xcode-select --install`. Windows: install [MSYS2](https://www.msys2.org/) and its `mingw-w64-ucrt-x86_64-gcc` package, and use the **MSYS2 UCRT64** terminal.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.c
gcc -O2 fast_cuthi.c -o fast_cuthi -lm && ./fast_cuthi stations.csv
```

</details>

<details><summary>C++</summary>

You need a C++ compiler. Linux: `sudo apt install g++`. macOS: `xcode-select --install`. Windows: install [MSYS2](https://www.msys2.org/) and its `mingw-w64-ucrt-x86_64-gcc` package, and use the **MSYS2 UCRT64** terminal.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.cpp
g++ -O2 -std=c++17 fast_cuthi.cpp -o fast_cuthi && ./fast_cuthi stations.csv
```

</details>

<details><summary>Java</summary>

You need Java 11 or later. Windows and macOS: https://adoptium.net. Linux: `sudo apt install default-jdk`.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/FastCuthi.java
java FastCuthi.java stations.csv
```
Needs Java 11 or newer. With older Java: `javac FastCuthi.java && java FastCuthi stations.csv`.

</details>

<details><summary>C#</summary>

You need the .NET SDK. Windows and macOS: https://dotnet.microsoft.com/download. Linux: `sudo apt install dotnet-sdk-8.0` on Ubuntu 24.04; for other systems, see https://learn.microsoft.com/dotnet/core/install/linux.

```bash
dotnet new console -o FastCuthiDemo
cd FastCuthiDemo
rm Program.cs
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/FastCuthi.cs
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv
dotnet run -- stations.csv
```
On Windows, use `del Program.cs` instead of `rm Program.cs`.

</details>

<details><summary>JavaScript (Node.js)</summary>

You need Node.js. Windows and macOS: https://nodejs.org. Linux: `sudo apt install nodejs`.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.js
node fast_cuthi.js stations.csv
```

</details>

<details><summary>Go</summary>

You need Go. Windows and macOS: https://go.dev/dl/. Linux: `sudo apt install golang-go`.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.go
go run fast_cuthi.go stations.csv
```

</details>

<details><summary>Rust</summary>

You need Rust. Windows and macOS: https://rustup.rs. Linux: `sudo apt install rustc`, or https://rustup.rs.

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.rs
rustc -O fast_cuthi.rs && ./fast_cuthi stations.csv
```

</details>

<details><summary>Python (command line)</summary>

You need Python and NumPy (see [Try it in Python](#try-it-in-python)).

```bash
curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/fast_cuthi/fast_cuthi.py
python fast_cuthi.py stations.csv
```

</details>

On macOS and Linux, type `python3` instead of `python`. On Windows, run `fast_cuthi.exe stations.csv` instead of `./fast_cuthi stations.csv`. If you use PowerShell instead of `cmd`, type `curl.exe` instead of `curl`.

Each file also shows, in its first lines, how to use it in your own program.

## Speed

Time per estimated point, with random stations (s=0.5, alpha=2):

| Stations | Python original | Python fast | C original | C fast |
|---|---|---|---|---|
| 20 | 1.1 ms | 0.023 ms | 0.0072 ms | 0.0009 ms |
| 100 | 27 ms | 0.056 ms | 0.17 ms | 0.013 ms |
| 1000 | 2,800 ms | 8.5 ms | 19 ms | 1.3 ms |

<a id="python-package"></a>

# 🐍 Python package
[`fieldstats`](https://pypi.org/project/fieldstats/) is a Python package by the author of CUTHI. It interpolates with CUTHI, IDW or kriging, in planar coordinates or directly in latitude and longitude, and compares the methods by cross-validation. It needs Python 3.9 or later.

**Step 1: install it.** Open a terminal (see [How to open a terminal](#how-to-open-a-terminal)) and run:
* Windows: `python -m pip install fieldstats`
* macOS: `python3 -m pip install fieldstats`
* Linux: Ubuntu and Debian block `pip` outside a virtual environment, so make one first:
  ```bash
  sudo apt install python3-venv
  python3 -m venv cuthi_env
  source cuthi_env/bin/activate
  pip install fieldstats
  ```
  Each time you open a new terminal, run the `source` line again before using it.

If you don't have Python yet, see steps 1 and 2 of [Try it in Python](#try-it-in-python).

**Step 2: try it.** Save this as `fieldstats_example.py`, and run it with `python fieldstats_example.py` (`python3` on macOS). It reads the [sample stations](sample_data) from this page, so you need an internet connection:
```python
import io
import urllib.request

import fieldstats as fs
import numpy as np

# 60 temperature stations (x, y in metres, UTM zone 36N); 20 of them are clustered
url = "https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv"
csv = urllib.request.urlopen(url).read().decode()
stations = np.loadtxt(io.StringIO(csv), delimiter=",", skiprows=1, usecols=(1, 2, 3))
locations, values = stations[:, :2], stations[:, 2]

# Temperature at one point (CUTHI is the default method)
print("CUTHI: %.2f" % fs.interpolate(values, locations, [(700000, 3500000)])[0])

# Compare the methods by leave-one-out cross-validation
for method in ("cuthi", "idw"):
    score = fs.cross_validate(values, locations, method=method)
    print("%-5s R2 %.3f  RMSE %.3f  MAE %.3f" % (method, score["r2"], score["rmse"], score["mae"]))
```
It prints:
```
CUTHI: 22.02
cuthi R2 0.948  RMSE 0.671  MAE 0.441
idw   R2 0.620  RMSE 1.815  MAE 1.298
```
These are the same results as Fast CUTHI.

**If your stations are in latitude and longitude**, use `interpolate_latlon` and `cross_validate_latlon`. There is no need to convert to UTM:
```python
import fieldstats as fs

lat = [31.78, 32.08, 32.79, 31.25, 29.56]
lon = [35.21, 34.78, 34.99, 34.79, 34.95]
temperature = [18.2, 21.5, 20.9, 22.4, 27.1]
print(fs.interpolate_latlon(temperature, lat, lon, 31.9, 35.0))   # the value at 31.9 N, 35.0 E
```

To change CUTHI's [settings](#settings), add them to the call: `fs.interpolate(..., alpha=2, s=0.5)`. For other methods, use `method="idw"` or `method="kriging"`. The [package page](https://pypi.org/project/fieldstats/) explains everything else it can do, such as estimating the mean of an area from a few stations.

## CUTHI or kriging?
Sometimes one is better and sometimes the other. It depends mostly on what you measure:

| Your field… | Examples | Usually better |
|---|---|---|
| changes gradually | temperature over flat land, air pressure | Kriging |
| has sharp borders between fairly even areas | a weather front, soil types, land use | CUTHI over most of the map (lower MAE). The largest errors, right at the border, are similar or slightly smaller with kriging (RMSE). |

CUTHI also never gives a value above the highest or below the lowest measurement. Kriging can, for example negative rainfall.

This example shows both cases, with the same 40 stations. The true map is known, so the errors are for the whole map and not only at the stations:
```python
import fieldstats as fs
import numpy as np


def smooth(x, y):    # temperature changes gradually
    return 22 + 4 * np.sin(x / 18) + 3 * np.cos(y / 25)


def front(x, y):     # cold air (18) next to warm air (26), with a sharp border
    return np.where(x + 10 * np.sin(y / 15) < 50, 18.0, 26.0)


rng = np.random.default_rng(0)
stations = rng.uniform(0, 100, (40, 2))                       # 40 random stations, in km
x, y = np.meshgrid(np.arange(0.5, 100), np.arange(0.5, 100))  # a 100 x 100 km map
grid = np.dstack([x, y])

for name, field in (("smooth", smooth), ("front", front)):
    values = field(stations[:, 0], stations[:, 1])
    for method in ("cuthi", "kriging", "idw"):
        error = fs.interpolate(values, stations, grid, method=method) - field(x, y)
        print("%-7s %-8s MAE %.2f  RMSE %.2f" % (
            name, method, np.abs(error).mean(), np.sqrt((error ** 2).mean())))
```
It prints:
```
smooth  cuthi    MAE 0.49  RMSE 0.63
smooth  kriging  MAE 0.31  RMSE 0.45
smooth  idw      MAE 1.14  RMSE 1.44
front   cuthi    MAE 0.62  RMSE 1.66
front   kriging  MAE 0.74  RMSE 1.57
front   idw      MAE 1.47  RMSE 2.00
```
The result doesn't depend on a lucky choice of stations. With 300 random sets of 40 stations, CUTHI had a lower error than kriging in this share of the maps:

| Field | By MAE | By RMSE |
|---|---|---|
| Smooth | 0% | 1% |
| Front | 99% | 35% |

These are synthetic fields, and kriging here uses the default settings of `fieldstats`. For your own stations, compare with `fs.cross_validate(values, locations, method="kriging")`, and look at both MAE and RMSE.

<a id="r-package"></a>

# 📦 R package
[r_package/](r_package) is an R package with a fast C core. It interpolates points, compares CUTHI with IDW by cross-validation (`cuthi_compare()`), and creates `terra` rasters from `terra` or `sf` point layers. [r_package/README.md](r_package/README.md) explains, step by step, how to install R and the package, try it on sample data and use it on your own data.

<a id="qgis-plugin"></a>

# 🗺️ QGIS plugin
[qgis_plugin/](qgis_plugin) adds a **CUTHI interpolation (compare with IDW)** tool to the QGIS Processing Toolbox. It creates a CUTHI raster from a point layer and runs leave-one-out cross-validation for CUTHI and IDW. It shows R², RMSE and MAE side by side, and can create a point layer with the error at every station. No programming is needed: [qgis_plugin/README.md](qgis_plugin/README.md) explains, step by step, how to install it, try it on sample data and use it on your own data.

<a id="arcgis-pro-toolbox"></a>

# 🌐 ArcGIS Pro toolbox
[arcgis_toolbox/](arcgis_toolbox) adds a **CUTHI Interpolation (compare with IDW)** tool to ArcGIS Pro. Like the QGIS plugin, it creates a CUTHI raster and compares CUTHI with IDW by cross-validation (R², RMSE, MAE), with optional error points and an HTML report. It needs no extension licence. No programming is needed: [arcgis_toolbox/README.md](arcgis_toolbox/README.md) explains, step by step, how to install it, try it on sample data and use it on your own data.

# Using CUTHI in your work
Need interpolation for your research/project? You can freely use the code here. If you need assistance, you can email me: nir.benmoshe@mail.huji.ac.il

You can easily add additional weights to the interpolation, for example, land use. If you can't do it on your own, you can add an issue, and I will add this option.

*Don't forget to cite :*\
Benmoshe, N. (2025). A Simple Solution for the Inverse Distance Weighting Interpolation (IDW) Clustering Problem. Sci, 7(1), 30. https://doi.org/10.3390/sci7010030

**An update**: Sensitivity tests indicate that adjusting the IDW weight power to zero (alpha=0) may improve the accuracy of CUTHI in some scenarios. More graphs to support this will be posted later. Before using alpha=0 for a map, read the warning in [Settings](#settings).

# Compare
CUTHI's accuracy is higher when there are a large number of stations (over twenty) thanks to the new weight that handles inhomogeneous spatial distribution of stations. This method also handles the bull's-eye effect created in IDW.

<img src="cuthimapidw.png" width="40%"><img src="cuthimapcuthi.png" width="40%">

CUTHI and IDW accuracy (coefficient of determination) as a function of amount of stations
<img src="cuthi-r2-rain.png">

# License
[MIT](LICENSE): anyone may use, change and share the code, including commercially. Copies of the code must keep the copyright and license notice. If you use CUTHI or its results in published work, please cite the article; GitHub's **Cite this repository** button gives the citation in APA and BibTeX.
