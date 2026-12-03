# Multi-Objective Optimization of Backcountry Ski-Touring Routes

**MECE 694: Applied Computational Intelligence for Engineers**  
**University of Alberta**  
**Authors:** Adam Jaikaran, Khadi Valieva

---

## Research Question

How much extra travel time is worth staying out of avalanche terrain on a backcountry ski tour? Can an optimized route match the routes chosen by experienced locals?

---

## Project Overview

This project optimizes backcountry ski-touring skin tracks (ascent routes) at Rogers Pass, BC, balancing two objectives: **travel time** and **avalanche exposure**. Starting from a 30 m digital elevation model, we build a graph of ~2.2 million possible moves, compute time and exposure costs for each, and use weighted-sum A* search to generate a Pareto front of routes from safe-but-slow to fast-but-exposed.

We develop three exposure models of increasing sophistication:

| Model | Description | Exposure > 0.5 |
|-------|-------------|----------------|
| v0 | Terrain only (slope trapezoid + D8 runout) | 50.5% of area |
| v1 | v0 + Sentinel-2 forest suppression | 28.6% of area |
| v2 | Mamdani fuzzy inference system (slope × forest × overhead) | 23.8% of area |

**Key finding:** At w=1 (1 minute extra travel per 1 exposed minute avoided), you can cut avalanche exposure by 39–94% depending on destination, for only 1–9% extra travel time.

---

## Study Area

Rogers Pass, British Columbia, Canada. Five test destinations from the Connaught Creek parking lot:

| Destination | Lat | Lon | Character |
|-------------|-----|-----|-----------|
| Balu Pass | 51.2854 | -117.5818 | Long valley, overhead paths |
| Video Peak | 51.3026 | -117.5856 | Alpine, steep |
| 8812 Bowl | 51.2970 | -117.5906 | Alpine, steep |
| Ursus Trees | 51.3037 | -117.5722 | Short, treed — control case |
| Little Sifton | 51.3275 | -117.5528 | Different drainage and aspect |

---

## Methods

- **Graph construction:** 8-connected grid, 480×570 cells at 30 m resolution
- **Time cost:** Munter method with zigzag rule for slopes >20°, kick-turn penalty every 15 m
- **Effort cost:** Minetti et al. (2002) metabolic polynomial — found to collapse with time (<1% route difference)
- **Pathfinding:** A* with admissible Munter heuristic, verified against MATLAB `shortestpath`
- **Exposure v0:** Trapezoid release-area potential + D8 flow-tracing at 24° alpha angle (Sykes et al. 2024)
- **Exposure v1:** v0 with Sentinel-2 NDVI forest mask (NDVI ≥ 0.25 threshold, 39.7% cover), suppressing release by 80% and runout by 50%
- **Exposure v2:** Mamdani FIS with 3 inputs (slope, forest, overhead), 5 output classes, 36 rules
- **Optimization:** Weighted-sum A* sweep over w = {0, 0.25, 0.5, 1, 2, 4, 8, 16, 32, 64}

---

## Repository Structure

```
MECE694_final_project/
├── src/                    # MATLAB scripts (run in order)
│   ├── load_terrain.m      # Step 1: load DTM/DSM, save terrain.mat
│   ├── terrain_features.m  # Step 2: slope, aspect, curvature, hillshade
│   ├── time_effort_models.m# Step 3: Munter time + Minetti effort costs
│   ├── astar_routes.m      # Step 4: fastest + least-effort routes
│   ├── astarGrid.m         # A* implementation (called by other scripts)
│   ├── exposure_v0.m       # Step 5a: terrain-only exposure model
│   ├── exposure_v1.m       # Step 5b: + Sentinel-2 forest suppression
│   └── exposure_v2.m       # Step 5c: Mamdani fuzzy inference system
├── data/                   # Input terrain rasters (DTM + DSM; provided in repo)
├── forest_reprojected.zip  # Forest-mask rasters (archive filenames use "forrest")
├── forest_data/             # Extract archive here; rename forrest_mask_30m.tif
├── figures/                # All output figures (300 DPI PNG)
└── results/                # Progress reports and documentation
```

---

## How to Reproduce Results

### Requirements
- MATLAB R2022b or later
- Mapping Toolbox
- Fuzzy Logic Toolbox

### Data setup
The repository already contains `data/RogersPass_dtm.tif` and `data/RogersPass_dsm.tif`; no terrain download is needed. Extract `forest_reprojected.zip` into `forest_data/`. The archive calls the final mask `forrest_mask_30m.tif` (with a double “r”); rename it to `forest_mask_30m.tif` (one “r” in “forest”). The scripts expect `forest_data/forest_mask_30m.tif`. The archive also includes raw and reprojected intermediate rasters. See [DATA_SETUP.md](DATA_SETUP.md) for exact filenames and optional instructions to rebuild the mask from Sentinel-2 imagery.

### Run order
Open MATLAB, set the current folder to the project root, and run the driver:

```matlab
cd('path/to/MECE694_final_project')
run_all
```

`run_all.m` calls the scripts in the required order. They regenerate intermediate `.mat` files in `data/` and figures in `figures/`. The forest mask must be extracted before running the v1 and v2 exposure steps.

---

## Key Results

### Time vs effort
The fastest and least-effort routes differ by under 1% across all destinations → effort was dropped as a redundant objective.

### Exposure model progression

| Destination | v0 exposure (w=0) | v1 exposure (w=0) | v2 exposure (w=0) |
|-------------|-------------------|-------------------|-------------------|
| Balu Pass | ~100 min | 52.3 min | 25.0 min |
| Video Peak | ~128 min | 61.2 min | 58.3 min |
| 8812 Bowl | ~128 min | 66.2 min | 63.4 min |
| Ursus Trees | ~119 min | 46.4 min | 40.2 min |
| Little Sifton | ~92 min | 29.1 min | 50.7 min |

### Best trade-off at w=1

| Destination | Extra time | Exposure cut (v1) |
|-------------|------------|-------------------|
| Little Sifton | +1.7% | −80.1% |
| Video Peak | +4.1% | −78.5% |
| Ursus Trees | +3.4% | −71.5% |
| 8812 Bowl | +2.2% | −76.5% |
| Balu Pass | +3.2% | −70.5% |

---

## References

- Munter, W. (1999). *3×3 Lawinen*. Bergverlag Rother.
- Minetti, A.E. et al. (2002). Energy cost of walking and running at extreme uphill and downhill slopes. *Journal of Applied Physiology*, 93, 1039–1046.
- Sykes, J. et al. (2024). Flow-Py avalanche runout modelling at Rogers Pass. *(cite properly)*
- Bebi, P. et al. (2009). Snow avalanche disturbances in forest ecosystems. *Forest Ecology and Management*.
- AutoATES: Statham, G. et al. Avalanche terrain exposure scale.
