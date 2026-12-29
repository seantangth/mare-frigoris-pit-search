# Running ESSA on the tiles

`run_essa.py` reads a folder of GeoTIFF tiles, runs the published ESSA model on them and writes a table of
detections. The model is by Le Corre et al. (2025), not ours; see [NOTICE.md](NOTICE.md) for credits and
for what differs from the authors' own script.

## Running it

```sh
pip install -r requirements.txt      # Python 3.11 or 3.12

python run_essa.py --tiles out/tiles --weights ESSA_ResNet50FPN_best_version.pt \
    --out essa_out --expect-md5 zenodo
```

Download the weights (552 MB) from <https://doi.org/10.5281/zenodo.15438463>. `--expect-md5 zenodo` stops
the run if the file is not the one on that page. For the survey every option was left at its default:

| Option | Default | Meaning |
|---|---|---|
| `--threshold` | 0.5 | detections below this confidence are dropped. The ESSA survey used 0.8 |
| `--device` | auto | GPU if there is one, otherwise CPU. The survey ran on CPU |
| `--min-valid-frac` | 0.01 | tiles with fewer valid pixels are skipped |

`--resume` continues an interrupted run. `python run_essa.py --help` lists the rest.

Tiles must be 8-bit, one band, 2048 x 2048 pixels at 1.5 m/px, with 0 where there is no data. The network
rescales every tile to a fixed size, so other tile sizes change the scale it sees.

## Output

- `detections.csv`: one row per detection; the columns are explained in [../../data/README.md](../../data/README.md)
- `tiles.csv`, `footprints_scanned.csv`, `scanned_images.txt`: what was scanned
- `cutouts/`, `cutouts_marked/`: a small picture of each detection, plain and with its box
- `run_info.json`: settings, versions and checksum of the weights

## Other scripts

- `check_near.py`: is there a detection near a given point? Used for the South Marius Hills Pit
- `make_synthetic_tiles.py`: artificial tiles, to try everything without the weights:

```sh
python make_synthetic_tiles.py --out synth_tiles
python run_essa.py --tiles synth_tiles --out synth_out --stub-detector
```

## Tests

From the top folder: `python -m unittest discover -s skylight/infer/tests`. One test is always skipped: it
needs a scoring tool that is not part of this release.
