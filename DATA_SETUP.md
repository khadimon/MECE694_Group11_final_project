# Data setup

The input rasters needed to reproduce the project are provided in the GitHub repository. You do not need to download the terrain rasters or rebuild the forest mask for a normal run.

## Files already provided

- `data/RogersPass_dtm.tif` and `data/RogersPass_dsm.tif` — terrain and surface elevation rasters.
- `forest_reprojected.zip` — forest-mask rasters named `forrest_mask_30m.tif`, `forrest_mask_raw.tif`, `forrest_reprojected.tif`, and `forrest_reprojected.tif.aux.xml` (the archive uses the misspelling `forrest`).

After cloning or downloading the repository, extract `forest_reprojected.zip` into the project root's `forest_data/` folder. Rename the extracted final mask from `forrest_mask_30m.tif` to `forest_mask_30m.tif`, so the scripts can find it at:

```text
forest_data/forest_mask_30m.tif
```

Keep the raw and reprojected rasters in `forest_data/` if you want to retain the intermediate files; the workflow only reads `forest_mask_30m.tif`. The archive's `.aux.xml` belongs beside `forrest_reprojected.tif`; keep both names unchanged if retaining that intermediate. The MATLAB scripts also accept the legacy pair `forrest_data/forrest_mask_30m.tif`, but the recommended layout is `forest_data/forest_mask_30m.tif`.

## Optional: rebuild the forest mask from Sentinel-2 imagery

These steps are only needed if you want to recreate the forest mask rather than use the provided archive.

### Download Sentinel-2 imagery

1. Go to [Copernicus Data Space Browser](https://browser.dataspace.copernicus.eu) (free account required).
2. Search for Rogers Pass, BC, and select a summer Level-2A (`S2MSI2A`) image with low cloud cover.
3. Download the two tiles used by this project, from the same date and orbit R113:
   - `S2C_MSIL2A_20260821T184911_N0512_R113_T11UMT_20260822T000756.SAFE`
   - `S2C_MSIL2A_20260821T184911_N0512_R113_T11UMS_20260822T000756.SAFE`
4. In each `.SAFE` folder, open `GRANULE/.../IMG_DATA/R10m/` and extract the `*_B04_10m.jp2` and `*_B08_10m.jp2` files (four files total).

### Create and resample the mask

1. In QGIS, merge the two B08 tiles into `B08_merged.tif` and the two B04 tiles into `B04_merged.tif` (Raster → Miscellaneous → Merge).
2. Use Raster Calculator to compute NDVI:

   ```text
   ("B08_merged@1" - "B04_merged@1") / ("B08_merged@1" + "B04_merged@1")
   ```

   Save as `ndvi_rogers.tif`.
3. Threshold NDVI to a binary forest mask:

   ```text
   ("ndvi_rogers@1" >= 0.25) * 1
   ```

   Save as `forest_mask_raw.tif`.
4. Use the OSGeo4W Shell installed with QGIS to clip and resample the raw mask to the project grid:

   ```bat
   gdal_translate -projwin 453963.63 5690053.55 471063.63 5675653.55 -tr 30 30 -of GTiff ^
     "path\\to\\forest_mask_raw.tif" ^
     "path\\to\\MECE694_final_project\\forest_data\\forest_mask_30m.tif"
   ```

   Replace the example paths with your actual paths.
5. Confirm the result with `gdalinfo`. It should report size `570, 480` and pixel size `(30, -30)` metres.

## Expected input layout

```text
MECE694_final_project/
├── data/
│   ├── RogersPass_dtm.tif       # provided in the repository
│   └── RogersPass_dsm.tif       # provided in the repository
└── forest_data/
    ├── forest_mask_30m.tif     # renamed from forrest_mask_30m.tif in the archive
    ├── forrest_mask_raw.tif    # optional intermediate from the archive
    └── forrest_reprojected.tif # optional intermediate; keep its .aux.xml beside it
```

Once the rasters are in these locations, run `run_all.m` from MATLAB with the project root as the current folder. See the Run Order section in [README.md](README.md).
