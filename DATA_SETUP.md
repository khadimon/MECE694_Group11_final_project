# Data setup

All input data needed to reproduce the results is already in the repository. **For a normal run, nothing on this page is needed**: open MATLAB in the project root and run `run_all` (see [README.md](README.md)).

## Files provided

| File | What it is | Grid |
|------|-----------|------|
| `data/RogersPass_dtm.tif` | Ground elevation (DTM), NRCan MRDEM-30 | 480 × 570 cells, 30 m, WGS 84 / UTM zone 11N |
| `data/RogersPass_dsm.tif` | Surface elevation (DSM), NRCan MRDEM-30 | same as DTM |
| `forest_data/forest_mask_30m.tif` | Binary forest mask (1 = treed) from Sentinel-2 NDVI | same as DTM |

The rasters were clipped to the study area in QGIS; the QGIS project is `final.qgz`. The study-area extent (UTM 11N) is:

```text
xmin 453963.63   ymax 5690053.55   xmax 471063.63   ymin 5675653.55
```

## Optional: rebuild the terrain rasters

1. Download the MRDEM-30 DTM and DSM for the Rogers Pass area (about 51.3°N, 117.5°W) from OpenTopography (doi:10.5069/G9N8780J) or the NRCan open data portal.
2. Clip both to the extent above at 30 m resolution (for example with `gdal_translate -projwin` as in step 4 below) and save them as `data/RogersPass_dtm.tif` and `data/RogersPass_dsm.tif`.

The downloaded files cannot be used directly: they cover a much larger area, and the scripts expect the 480 × 570 study grid.

## Optional: rebuild the forest mask from Sentinel-2 imagery

### Download Sentinel-2 imagery

1. Go to the [Copernicus Data Space Browser](https://browser.dataspace.copernicus.eu) (free account required).
2. Download the two Level-2A (`S2MSI2A`) tiles used in this project, from the same date and orbit R113:
   - `S2C_MSIL2A_20260821T184911_N0512_R113_T11UMT_20260822T000756.SAFE`
   - `S2C_MSIL2A_20260821T184911_N0512_R113_T11UMS_20260822T000756.SAFE`
3. In each `.SAFE` folder, open `GRANULE/.../IMG_DATA/R10m/` and take the `*_B04_10m.jp2` and `*_B08_10m.jp2` files (four files in total).

### Create and resample the mask

1. In QGIS, merge the two B08 tiles into `B08_merged.tif` and the two B04 tiles into `B04_merged.tif` (Raster → Miscellaneous → Merge).
2. Compute NDVI with the Raster Calculator and save it as `ndvi_rogers.tif`:

   ```text
   ("B08_merged@1" - "B04_merged@1") / ("B08_merged@1" + "B04_merged@1")
   ```

3. Threshold NDVI to a binary mask and save it as `forest_mask_raw.tif`:

   ```text
   ("ndvi_rogers@1" >= 0.25) * 1
   ```

4. In the OSGeo4W Shell installed with QGIS, clip and resample the mask to the project grid:

   ```bat
   gdal_translate -projwin 453963.63 5690053.55 471063.63 5675653.55 -tr 30 30 -of GTiff ^
     "path\to\forest_mask_raw.tif" ^
     "path\to\MECE694_final_project\forest_data\forest_mask_30m.tif"
   ```

5. Check the result with `gdalinfo`: it should report size `570, 480` and pixel size `(30, -30)`.
