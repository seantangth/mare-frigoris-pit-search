# From raw NAC images to tiles

Turns LROC NAC raw images (EDR) into the tiles ESSA reads: 8-bit, one band, 1.5 m/px, 2048 x 2048
pixels, no overlap, with geographic coordinates.

The defaults repeat the commands of the ESSA authors' public scripts
(<https://github.com/dlecorre387/Planetary-Image-Processing>, commit 0b072f0):

| Step | Program | What it does |
|---|---|---|
| 1 | `lronac2isis`, `spiceinit` | import; position and pointing from the USGS web service |
| 2 | `lronaccal`, `lronacecho` | radiometric calibration to I/F, echo removal |
| 3 | `mosrange`, `cam2map` | equirectangular projection, one map file per image, at the image's own resolution |
| 4 | `gdal_translate -ot Byte -scale` | linear stretch of the image's minimum to maximum onto 0-255 |
| 5 | `gdal_translate -tr 1.5 1.5 -r cubicspline` | resampling to 1.5 m/px |
| 6 | `tile_geotiff.py` | cutting. Tiles with under 5% valid pixels are not written; edges are filled with 0 |

Known differences from the survey in Le Corre et al. (2025): the patch size they gave `cam2map` is not
published, so ISIS chooses it here; the paper clips images to its study regions first, and we did not,
which changes the minimum and maximum used in step 4.

## Running it

Linux x86-64 only. In a Miniforge container (`condaforge/miniforge3:26.9.4-2`), with this folder
copied in:

```sh
ISIS_ENV=/opt/isis ISISDATA=/data/isisdata NAC_WORKDIR=/work NAC_OUTDIR=/out \
    bash run_in_container.sh --list images_processed_54.csv
```

or, for one image, `bash run_in_container.sh M181545193RE`. The script builds the ISIS environment from
`environment.yml`, downloads the ISIS data and then runs `nac_preprocess.py` with the arguments given.
`python3 nac_preprocess.py --help` lists all options. The `Dockerfile` does the same as an image, but
we did not use it for the run and have not built it.

What one run needed (8 cores, 32 GB of memory, 14 images):

- **Disk:** 50 GB. The peak was 44 GB: 34 GB of ISIS data, 7 GB of programs, 3 GB of working files.
- **Time:** 3 to 19 minutes per image.

## Output

- `tiles/<image>/*.tif`: the tiles, and `tiles.csv` with the position and valid share of each
- `products/<image>.json`: time, memory and size of every step, the map file and the stretch
- `logs/`, `run_summary.csv`, `run_log.txt`

A failed image does not stop the others. Exit codes: 0 all done, 2 bad arguments, 3 setup problem, 4 some
images failed, 5 all failed.

## Test

`python3 test_nac_preprocess.py` runs without ISIS or a network. It needs numpy and rasterio.
