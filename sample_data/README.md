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

Every example in this repository reads the file straight from GitHub:
`https://raw.githubusercontent.com/bambiker/interpolation/main/sample_data/stations.csv`
