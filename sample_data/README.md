# Sample data

`stations.csv` has 60 made-up temperature stations for trying CUTHI:

| Column | Meaning |
|---|---|
| `station` | Station name |
| `x`, `y` | Location in metres, WGS 84 / UTM zone 36N (EPSG:32636) |
| `temperature` | Temperature in °C, rounded to 0.1 |

Forty stations are spread over a 100 × 100 km area, and twenty more are packed into an 8 × 8 km cluster around (720000, 3480000). Clusters like this are where IDW goes wrong and CUTHI helps: in leave-one-out cross-validation, CUTHI's R² is 0.948 and IDW's is 0.620.

The temperatures come from a known formula, so you can check any interpolated value against the truth:

```
temperature = 22 + 4·sin((x − 650000) / 18000) + 3·cos((y − 3450000) / 25000)
```

For example, at (700000, 3500000) the true temperature is 22.17 °C. CUTHI gives 22.02 and IDW gives 21.32.

## An area without stations
`stations_gap.csv` is the same table without the 7 stations in the north-east (x above 715000 and y above 3500000), so 53 stations are left. It shows what each method does far from any measurement: IDW drifts towards the average of all the stations, while CUTHI usually stays between that average and the nearest station.

For example, at (730000, 3530000), 17 km from the nearest station:

| | Temperature (°C) |
|---|---|
| Average of the 53 stations | 21.87 |
| IDW | 20.70 |
| CUTHI | 18.06 |
| Nearest station (S26) | 17.70 |
| True value | 15.15 |

In leave-one-out cross-validation on this file, CUTHI's R² is 0.885 and IDW's is 0.535. This area was chosen because it shows the difference clearly. It isn't a general rule: with a gap in the north-west of the same data instead, IDW can be the more accurate one inside the gap.

## Getting the file
Every example in this repository reads the file straight from GitHub, so usually you don't need to download it. To get a copy:
* Open [stations.csv](https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv), right-click the page, choose **Save As…** (or **Save Page As…**) and save it as `stations.csv`.
* Or, in a terminal: `curl -O https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv`

A CSV file is a plain table: you can open it in Excel, LibreOffice or Google Sheets to look at it.

## Using your own data
Make a table in the same format: one row per station, a header row, then the columns name, x, y and value. In Excel, save it with **File → Save As → CSV (Comma delimited)**. In LibreOffice Calc (common on Linux), use **File → Save As → Text CSV** with a comma as the separator. Use coordinates in metres (for example UTM), not latitude and longitude.
