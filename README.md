# Multi-Objective Optimization of Backcountry Ski-Touring Routes

**MECE 694: Applied Computational Intelligence for Engineers**  
**University of Alberta**  
**Group 11:** Adam Jaikaran, Khadi Valieva

---

## Research Question

How much extra travel time is worth spending to stay out of avalanche terrain on a backcountry ski tour?

---

## Project Overview

This project plans backcountry ski-touring ascent routes (skin tracks) at Rogers Pass, BC, trading off **travel time** against **avalanche exposure**. A 30 m digital elevation model becomes a graph of about 2.2 million possible moves. Each move gets a time cost and an exposure cost, and a weighted-sum A* search produces a Pareto front of routes, from fastest to least exposed.

Three exposure models are compared:

| Model | Description | Area with exposure > 0.5 |
|-------|-------------|--------------------------|
| v0 | Terrain only (slope trapezoid + D8 runout tracing) | 50.5% |
| v1 | v0 + Sentinel-2 forest suppression | 28.6% |
| v2 | Mamdani fuzzy inference system (slope, forest, overhead) | 23.8% |

**Key finding:** at the knee of each Pareto front (exposure model v0), 4.4–9.0% more travel time cuts modelled exposure by 59.5–89.8%.

---

## How to Reproduce Results

### Requirements
- MATLAB R2022b or later
- Mapping Toolbox
- Fuzzy Logic Toolbox

### Data
All input data is included in this repository. No downloads or extraction are needed:

- `data/RogersPass_dtm.tif`, `data/RogersPass_dsm.tif`: terrain and surface elevation, already clipped to the 480 × 570 study grid.
- `forest_data/forest_mask_30m.tif`: Sentinel-2 NDVI forest mask on the same grid.

[DATA_SETUP.md](DATA_SETUP.md) describes where these came from and how to rebuild them (optional).

### Run
1. Open MATLAB and set the current folder to the project root (the folder containing `run_all.m`).
2. Run:

   ```matlab
   run_all
   ```

`run_all.m` runs the eight scripts in `src/` in order (under a minute in total on a recent laptop). Each script saves its data to `data/` and its figures to `figures/` as 300 DPI PNGs, named `<FigureName>_<script>.png`. The original figures used in the report and presentation are kept in `figures_ours/`, so a new run never overwrites them and the two sets can be compared. Each script closes the previous script's figures when it starts, so look at the saved PNGs or run a script by itself to inspect its figures.

| Step | Script | Output | Report items |
|------|--------|--------|--------------|
| 1 | `load_terrain.m` | `data/terrain.mat` | Fig. 9 |
| 2 | `terrain_features.m` | `data/features.mat` | Fig. 10 |
| 3 | `time_effort_models.m` | `data/costs.mat` | Section 3.2 |
| 4 | `astar_routes.m` | `data/routes.mat` | Table 3, Fig. 5 |
| 5 | `search_comparison.m` | `data/search_comparison.mat` | Table 2, Figs. 4, 12 |
| 6 | `exposure_v0.m` | `data/exposure_v0.mat` | Table 4, Table 5 (v0), Figs. 13, 15a, 16a |
| 7 | `exposure_v1.m` | `data/exposure_v1.mat` | Table 5 (v1), Figs. 11, 14, 15b, 16b |
| 8 | `exposure_v2.m` | `data/exposure_v2.mat` | Table 5 (v2), Figs. 3, 6, 7, 8, 16c |

Tables 4 and 5 are read from the route tables each exposure script prints (one row per destination and weight w; Table 5 uses the w = 0 rows).

Scripts 2–8 need the outputs of the earlier steps, so run them in order. `exposure_v2.m` also needs `data/exposure_v1.mat`. In step 8, about 0.35% of cells (low slope, dense forest, medium overhead) match no fuzzy rule and get MATLAB's default output of 0.5 (see report Section 4.7). The per-cell "no rules fired" warnings are switched off so the output stays readable.

Helper files (not run directly):
- `src/astarGrid.m`: A* search on the grid.
- `src/saveFigures.m`: exports a script's open figures to `figures/`.

Extra scripts (not needed to reproduce the results):
- `src/title_figure.m`: title-slide background for the presentation.
- `export_fuzzy_rules.m`: writes the fuzzy rule table (report Table 6) to `fuzzy_rules.tex`.

---

## Study Area

Rogers Pass, British Columbia. All routes start at the Connaught Creek parking lot (51.30244, −117.52204).

| Destination | Lat | Lon | Character |
|-------------|-----|-----|-----------|
| Balu Pass | 51.28538 | −117.58180 | Long valley under overhead avalanche paths |
| Video Peak | 51.30260 | −117.58564 | Alpine and steep |
| 8812 Bowl | 51.29698 | −117.59059 | Alpine and steep |
| Ursus Trees | 51.30367 | −117.57220 | Short and treed (control case) |
| Little Sifton | 51.32751 | −117.55282 | Different drainage and aspect |

---

## Methods

- **Graph:** 8-connected grid, 480 × 570 cells at 30 m; cells steeper than 38° are impassable.
- **Time cost:** Munter method; moves steeper than 20° are zigzagged at 20° with a 20 s kick turn every 15 m of ascent.
- **Effort cost:** Minetti et al. (2002) metabolic polynomial. Fastest and least-effort routes differ by at most 0.9% in time and 1.0% in effort, so effort was dropped.
- **Search:** BFS, Dijkstra, A*, weighted A* (ε = 1.5, 3) and greedy best-first compared; A* with an admissible Munter heuristic matches Dijkstra and MATLAB `shortestpath` and was used for the optimization.
- **Exposure v0:** trapezoidal release potential on slope + D8 runout tracing with a 24° alpha angle.
- **Exposure v1:** v0 with a Sentinel-2 NDVI forest mask (NDVI ≥ 0.25, 39.7% cover) that reduces release potential by 80% and runout exposure by 50%.
- **Exposure v2:** Mamdani FIS with three inputs (slope, forest, overhead), five output classes, and 35 rules (33 specific rules + 2 weighted catch-all rules).
- **Optimization:** weighted-sum A* over w = {0, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64}.

---

## Key Results

### Trade-off at the knee of each Pareto front (v0, relative to the fastest route)

| Destination | w | Time [min] | Extra time | Exposure cut |
|-------------|---|------------|------------|--------------|
| Little Sifton | 1 | 294 | +6.3% | −89.8% |
| Video Peak | 1 | 279 | +6.4% | −75.3% |
| Ursus Trees | 1 | 231 | +9.0% | −75.0% |
| 8812 Bowl | 1 | 293 | +4.4% | −73.0% |
| Balu Pass | 2 | 197 | +5.6% | −59.5% |

### Exposure of the fastest route (w = 0) under each model [exposed minutes]

| Destination | Time [min] | v0 | v1 | v2 |
|-------------|------------|----|----|----|
| Balu Pass | 186.6 | 101.8 | 52.3 | 25.0 |
| Video Peak | 262.2 | 127.8 | 61.2 | 58.3 |
| 8812 Bowl | 280.7 | 125.6 | 66.2 | 63.4 |
| Ursus Trees | 211.9 | 119.8 | 46.4 | 40.2 |
| Little Sifton | 276.6 | 92.7 | 29.1 | 50.7 |

These are modelled exposure values, not avalanche probabilities or risk.

---

## Repository Structure

```
MECE694_final_project/
├── run_all.m               # runs the full pipeline
├── src/
│   ├── load_terrain.m      # 1: load DTM/DSM -> terrain.mat
│   ├── terrain_features.m  # 2: slope, aspect, curvature, hillshade -> features.mat
│   ├── time_effort_models.m# 3: Munter time + Minetti effort -> costs.mat
│   ├── astar_routes.m      # 4: fastest + least-effort routes -> routes.mat
│   ├── search_comparison.m # 5: BFS / Dijkstra / A* / weighted A* / greedy
│   ├── exposure_v0.m       # 6: terrain-only exposure + Pareto fronts
│   ├── exposure_v1.m       # 7: + Sentinel-2 forest suppression
│   ├── exposure_v2.m       # 8: Mamdani fuzzy exposure model
│   ├── astarGrid.m         # helper: A* search
│   ├── saveFigures.m       # helper: export figures to figures/
│   └── title_figure.m      # extra: presentation title background
├── export_fuzzy_rules.m    # extra: rule table for the report
├── data/                   # input rasters (provided) + generated .mat files
├── forest_data/            # forest_mask_30m.tif (provided)
├── figures/                # created by run_all: freshly generated figures
├── figures_ours/           # original report/presentation figures (not overwritten)
├── final.qgz               # QGIS project used to clip the rasters
└── results/                # (empty)
```

---

## References

1. W. Munter, *3×3 Lawinen: Entscheiden in kritischen Situationen*. Agentur Pohl & Schellhammer, 1997.
2. A. E. Minetti et al., "Energy cost of walking and running at extreme uphill and downhill slopes," *J. Appl. Physiol.*, 93(3), 1039–1046, 2002.
3. J. Sykes, H. Toft, P. Haegeli, G. Statham, "Automated Avalanche Terrain Exposure Scale (ATES) mapping – local validation and optimization in western Canada," *NHESS*, 24(3), 947–971, 2024.
4. H. B. Toft et al., "AutoATES v2.0: Automated Avalanche Terrain Exposure Scale mapping," *NHESS*, 24(5), 1779–1793, 2024.
5. C. J. L. D'Amboise et al., "Flow-Py v1.0," *Geosci. Model Dev.*, 15(6), 2423–2439, 2022.
6. Natural Resources Canada, MRDEM-30, distributed by OpenTopography, 2025, doi:10.5069/G9N8780J.
7. European Space Agency, Copernicus Sentinel-2 MSI Level-2A, tiles T11UMS and T11UMT, 21 Aug. 2026.
