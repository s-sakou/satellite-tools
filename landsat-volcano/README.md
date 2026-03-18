# landsat-volcano

Analyze volcanic thermal activity using Landsat 8/9 land surface temperature data (ST_B10).

Detects thermal anomalies and supports multi-year comparison to track changes in volcanic activity over time. Demonstrated on Mt. Aso, Kyushu, Japan — one of the most active volcanoes in the world.

---

## Tool

`landsat_aso_analyzer.py` — Fetch Landsat thermal data, detect anomalies, and generate temperature maps.

---

## Quickstart

```bash
# Latest available scene (default: Mt. Aso)
python landsat_aso_analyzer.py --cloud 30

# Compare before and after the 2016 Aso eruption
python landsat_aso_analyzer.py \
  --date 2016-08-01 \
  --date 2017-08-01 \
  --cloud 30
```

---

## Usage

```bash
python landsat_aso_analyzer.py [OPTIONS]
```

| Option | Description | Default |
|--------|-------------|---------|
| `--date YYYY-MM-DD` | Target date (repeat for multi-date comparison) | today |
| `--lon` | Longitude | 131.1043 (Mt. Aso crater) |
| `--lat` | Latitude | 32.8846 |
| `--cloud` | Max cloud cover (%) | 15.0 |
| `--anomaly-threshold` | Sigma multiplier for anomaly detection | 3.0 |
| `--no-rgb` | Skip RGB image (faster) | off |
| `-o` | Output filename prefix | `aso_thermal` |

---

## Output

| File | Description |
|------|-------------|
| `{prefix}_{date}.png` | Temperature map + true color RGB |
| `{prefix}_compare.png` | Side-by-side comparison (when multiple dates given) |

Each panel shows:
- **inferno colormap**: black (cold) → red → orange → white (hot), fixed scale 0–60°C
- **cyan contour**: thermal anomaly boundary (pixels exceeding mean + N·σ)
- **text annotation**: max temperature and anomaly pixel count

---

## How It Works

Landsat ST_B10 stores raw DN values that convert to surface temperature as:

```
Kelvin = DN × 0.00341802 + 149.0
Celsius = Kelvin - 273.15
```

Thermal anomaly detection uses a statistical threshold:

```python
anomaly = temp > (mean + threshold_sigma * std)
```

Pixels beyond this threshold (default: 3σ) are statistically unlikely to be normal terrain — they indicate localized heat sources such as crater activity, fumaroles, or lava.

---

## Case Study: Mt. Aso 2014–2025

Multi-year analysis (summer scenes, same season for fair comparison):

| Year | Max Temp | Anomaly Pixels | Notes |
|------|----------|----------------|-------|
| 2014 | 46.0°C | 0 | Quiet period |
| 2015 | 41.3°C | 2 | Quiet period |
| **2016** | **62.5°C** | **3,543** | **Peak activity — major eruption Oct 2016** |
| 2017 | 49.3°C | 1,025 | Post-eruption residual heat |
| 2018 | 24.4°C | 0 | Fully dormant (likely cloud-affected data) |
| 2019 | 52.8°C | 192 | Renewed activity |
| 2020 | 51.7°C | 1,863 | Active phase |
| 2021 | 42.0°C | 9 | Quieting down |
| 2022 | 38.9°C | 145 | Low activity |
| 2023 | 45.4°C | 0 | Quiet period |
| 2024 | 57.8°C | 1,005 | Re-activation |
| 2025 | 51.9°C | 0 | — |

The 2016 peak → 2018 dormancy → 2019–2020 reactivation cycle is clearly visible in the data.

![Thermal comparison 2014-2025](./results/aso_thermal_compare.png)

---

## Adapting to Other Volcanoes

Change coordinates to target any volcano with Landsat coverage (2013–present):

```bash
# Mt. Sakurajima, Kagoshima
python landsat_aso_analyzer.py --lon 130.6570 --lat 31.5810 --cloud 30

# Mt. Ontake, Nagano
python landsat_aso_analyzer.py --lon 137.4800 --lat 35.8930 --cloud 30
```

---

## Data Source

- **Satellite**: Landsat 8 / Landsat 9 (NASA/USGS)
- **Collection**: Landsat Collection 2 Level-2
- **Platform**: [Microsoft Planetary Computer](https://planetarycomputer.microsoft.com/)
- **Coverage**: 2013–present, 16-day revisit (8-day combined Landsat 8+9)
- **Thermal resolution**: 100m (ST_B10)
